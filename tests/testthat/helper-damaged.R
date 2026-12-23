# Odd and damaged BAMs, for the regression tests in test-regression-fixes.R.
#
# Nothing here needs an external program. The odd-but-valid files are written
# from SAM text with Rsamtools::asBam(); the damaged ones are made by reading a
# valid BAM's uncompressed byte stream (BGZF is gzip, so a gzfile() connection
# reads it whole), patching one field, and recompressing with
# Rsamtools::bgzip().
#
# Each damaged file stands for a defect that returned a wrong answer, hung, or
# crashed the session before it was fixed; ?bam_read records the behaviour each
# one must now produce.


# --- reading and writing a BAM's bytes ----------------------------------------

# The uncompressed byte stream of a BAM: header and records together.
bs_bam_bytes <- function(bam) {
    con <- gzfile(bam, "rb")
    on.exit(close(con), add = TRUE)
    chunks <- list()
    repeat {
        b <- readBin(con, "raw", 1048576L)
        if (!length(b)) break
        chunks[[length(chunks) + 1L]] <- b
    }
    unlist(chunks, use.names = FALSE)
}

# Write bytes back as a BGZF file, with the end-of-file marker bgzip() appends.
bs_bytes_to_bam <- function(bytes, path) {
    plain <- paste0(path, ".plain")
    writeBin(bytes, plain)
    on.exit(unlink(plain), add = TRUE)
    Rsamtools::bgzip(plain, path, overwrite = TRUE)
}

# Little-endian uint32 at a 1-based offset. Written through numeric, so a value
# above the R integer range (which is the point of several of these files) is
# not silently turned into NA.
bs_get_u32 <- function(bytes, at) {
    sum(as.numeric(as.integer(bytes[at + 0:3])) * 256^(0:3))
}

bs_put_u32 <- function(bytes, at, value) {
    v <- as.numeric(value)
    for (i in 0:3) bytes[at + i] <- as.raw(floor(v / 256^i) %% 256)
    bytes
}

# Where the header's fields and the first record begin, in the uncompressed
# stream: offsets are 1-based, as R indexes a raw vector.
bs_bam_layout <- function(bytes) {
    l_text <- bs_get_u32(bytes, 5L)
    n_ref_at <- 9L + l_text
    n_ref <- bs_get_u32(bytes, n_ref_at)
    ref_at <- integer(n_ref)
    at <- n_ref_at + 4L
    for (i in seq_len(n_ref)) {
        ref_at[i] <- at
        at <- at + 4L + bs_get_u32(bytes, at) + 4L   # l_name, name, l_ref
    }
    list(l_text = l_text, text_at = 9L, n_ref_at = n_ref_at, n_ref = n_ref,
         ref_at = ref_at, records_at = at)
}


# --- the damaged files ---------------------------------------------------------

.bs_damaged_cache <- new.env(parent = emptyenv())

# A named list of paths. Built once per test session, from one small valid BAM.
bs_damaged <- function() {
    if (!is.null(.bs_damaged_cache$paths)) return(.bs_damaged_cache$paths)

    dir <- file.path(tempdir(), "bamscaler-damaged")
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    p <- list()

    # The file every damaged variant is cut from: three records on two
    # equal-length reference names, so a name can be overwritten in place.
    base <- bs_write_bam(dir, "base", c(
        bs_rec("r1", rname = "chrA", pos = 100L),
        bs_rec("r2", rname = "chrA", pos = 200L),
        bs_rec("r3", rname = "chrB", pos = 300L)
    ), sq = c(chrA = 10000L, chrB = 20000L), index = FALSE)
    p$base <- base
    bytes <- bs_bam_bytes(base)
    lay <- bs_bam_layout(bytes)

    # l_text beyond the file: the header text read ran off the end of the
    # buffer (SIGSEGV).
    p$l_text_past_eof <- bs_bytes_to_bam(
        bs_put_u32(bytes, 5L, 0xFFFFFFF0), file.path(dir, "l_text_past_eof.bam"))

    # n_ref beyond the file: the reference loop allocated one name per declared
    # sequence and ran until it exhausted memory (no end, 6.7 GB resident).
    p$n_ref_past_eof <- bs_bytes_to_bam(
        bs_put_u32(bytes, lay$n_ref_at, 0xFFFFFFFF),
        file.path(dir, "n_ref_past_eof.bam"))

    # A header that stops inside the reference list: n_ref says three, the file
    # holds two. The reader returned no records and invented the missing names.
    p$short_ref_list <- bs_bytes_to_bam(
        bs_put_u32(bytes[seq_len(lay$records_at - 1L)], lay$n_ref_at, 3L),
        file.path(dir, "short_ref_list.bam"))

    # Two @SQ lines with one name, which SAM forbids: every record of the
    # second reference was reported under the first.
    dup <- bytes
    name1 <- lay$ref_at[1] + 4L
    name2 <- lay$ref_at[2] + 4L
    n1 <- bs_get_u32(bytes, lay$ref_at[1])
    dup[name2 + seq_len(n1) - 1L] <- dup[name1 + seq_len(n1) - 1L]
    p$duplicate_sn <- bs_bytes_to_bam(dup, file.path(dir, "duplicate_sn.bam"))

    # A reference longer than an R integer: every position on it came back NA
    # or negative once the length reached the seqinfo.
    p$ref_too_long <- bs_bytes_to_bam(
        bs_put_u32(bytes, lay$ref_at[1] + 4L + n1, 0x80000000),
        file.path(dir, "ref_too_long.bam"))

    # A record naming a reference the header does not declare.
    p$record_bad_refid <- bs_bytes_to_bam(
        bs_put_u32(bytes, lay$records_at + 4L, lay$n_ref),
        file.path(dir, "record_bad_refid.bam"))

    # A record with no read name, which the format forbids (the name carries
    # its terminating NUL, so its length is at least one).
    noname <- bytes
    noname[lay$records_at + 12L] <- as.raw(0L)
    p$record_no_name <- bs_bytes_to_bam(noname, file.path(dir, "record_no_name.bam"))

    # A truncated transfer: the BGZF end-of-file marker is gone. samtools and
    # scanBam() read such a file as far as it goes and warn.
    full <- readBin(base, "raw", file.info(base)$size)
    p$no_eof_marker <- file.path(dir, "no_eof_marker.bam")
    writeBin(head(full, -28L), p$no_eof_marker)

    .bs_damaged_cache$paths <- p
    p
}


# --- odd but valid files ---------------------------------------------------------

.bs_odd_cache <- new.env(parent = emptyenv())

bs_odd <- function() {
    if (!is.null(.bs_odd_cache$paths)) return(.bs_odd_cache$paths)

    dir <- file.path(tempdir(), "bamscaler-odd")
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    p <- list()

    # No @SQ line at all, which is what an aligner writes for a read set in
    # which nothing aligned. ompBAM rejected such a header outright.
    sam <- file.path(dir, "no_sq.sam")
    writeLines(c(
        "@HD\tVN:1.6",
        bs_rec("u1", flag = 4L, rname = "*", pos = 0L, mapq = 0L, cigar = "*",
               seq = "ACGTACGTAC", qual = "IIIIIIIIII"),
        bs_rec("u2", flag = 4L, rname = "*", pos = 0L, mapq = 0L, cigar = "*",
               seq = "TTTTGGGGCC", qual = "IIIIIIIIII"),
        bs_rec("u3", flag = 77L, rname = "*", pos = 0L, mapq = 0L, cigar = "*",
               seq = "AAAACCCCGG", qual = "IIIIIIIIII"),
        bs_rec("u3", flag = 141L, rname = "*", pos = 0L, mapq = 0L, cigar = "*",
               seq = "GGGGTTTTAA", qual = "IIIIIIIIII")
    ), sam)
    p$no_sq <- suppressMessages(
        Rsamtools::asBam(sam, file.path(dir, "no_sq"), overwrite = TRUE,
                         indexDestination = FALSE))
    unlink(sam)

    # A header with references but no record that maps: coverage is zero
    # everywhere, and a bigWig of it must still carry an index.
    p$unmapped_only <- bs_write_bam(dir, "unmapped_only", c(
        bs_rec("u1", flag = 4L, rname = "*", pos = 0L, mapq = 0L, cigar = "*",
               seq = "ACGTACGTAC", qual = "IIIIIIIIII"),
        bs_rec("u2", flag = 4L, rname = "*", pos = 0L, mapq = 0L, cigar = "*",
               seq = "TTTTGGGGCC", qual = "IIIIIIIIII")
    ), sq = c(chr1 = 5000L, chr2 = 3000L), index = FALSE)

    # A reference name at the length SAM permits. A fixed 1,000-byte buffer in
    # the header reader overflowed and the session aborted.
    p$long_sn <- bs_write_bam(dir, "long_sn",
        bs_rec("r1", rname = strrep("s", 1000L), pos = 100L),
        sq = stats::setNames(10000L, strrep("s", 1000L)), index = FALSE)

    # SAM's "same as reference" base: nt16 code 0, which the DNA alphabet has
    # no letter for and scanBam() reports as "-".
    p$equals_base <- bs_write_bam(dir, "equals_base", c(
        bs_rec("e1", pos = 100L, cigar = "10M", seq = "==========",
               qual = "IIIIIIIIII"),
        bs_rec("e2", pos = 200L, cigar = "10M", seq = "A=C=G=T=N=",
               qual = "IIIIIIIIII"),
        bs_rec("e3", pos = 300L)
    ), index = FALSE)

    # A `c`-typed tag far enough into the record to need more than a signed
    # byte of offset: bowtie2's AS and XS on a read of ordinary length. The
    # offset was held in an int8_t, so from about 55 bases on the value read
    # was whichever byte the wrapped offset landed on.
    p$c_tag_offsets <- bs_write_bam(dir, "c_tag_offsets",
        lapply(seq(40L, 300L, by = 20L), function(L) {
            bs_rec(sprintf("len%03d", L), pos = 100L * (L %/% 20L),
                   cigar = sprintf("%dM", L),
                   tags = c(sprintf("AS:i:%d", -(L %/% 10L)),
                            sprintf("XS:i:%d", -(L %/% 5L)),
                            sprintf("NM:i:%d", L %/% 50L),
                            "YT:Z:UU"))
        }), sq = c(chr1 = 100000L), index = FALSE)

    # An unmapped record stored beside its mapped mate: it carries RNAME and
    # POS but no CIGAR, so a `which` range selects it on the position it
    # stores, as samtools and scanBam() select it.
    p$placed_unmapped <- bs_write_bam(dir, "placed_unmapped", c(
        bs_rec("q1", flag = 73L, rname = "chr1", pos = 1000L, mrnm = "=",
               mpos = 1000L),
        bs_rec("q1", flag = 133L, rname = "chr1", pos = 1000L, mapq = 0L,
               cigar = "*", mrnm = "=", mpos = 1000L,
               seq = "ACGTACGTAC", qual = "IIIIIIIIII"),
        bs_rec("q2", flag = 73L, rname = "chr1", pos = 5000L, mrnm = "=",
               mpos = 5000L),
        bs_rec("q2", flag = 133L, rname = "chr1", pos = 5000L, mapq = 0L,
               cigar = "*", mrnm = "=", mpos = 5000L,
               seq = "ACGTACGTAC", qual = "IIIIIIIIII"),
        bs_rec("m1", pos = 2000L)
    ), index = TRUE)

    .bs_odd_cache$paths <- p
    p
}


# --- a BAM with more references than one chromosome-tree node holds ---------------

# The bigWig chromosome B+ tree holds min(nKeys, 32767) keys per node, so above
# that it gains a level. Its keys must be sorted by name, where the BAM header's
# order is the aligner's; the writer wrote them in header order, and a
# kent-derived reader, which binary-descends the tree, then failed to find most
# contigs. Names descend here so the two orders disagree everywhere.
bs_many_contig_bam <- function(dir, n, name = sprintf("many%d", n)) {
    nm <- sprintf("c%06d", rev(seq_len(n)))
    probes <- nm[unique(c(1L, 2L, n %/% 2L, n %/% 2L + 1L, n - 1L, n))]
    sam <- file.path(dir, paste0(name, ".sam"))
    con <- file(sam, "w")
    on.exit({ close(con); unlink(sam) }, add = TRUE)
    writeLines("@HD\tVN:1.6\tSO:coordinate", con)
    writeLines(sprintf("@SQ\tSN:%s\tLN:1000", nm), con)
    writeLines(vapply(seq_along(probes), function(i)
        bs_rec(sprintf("p%d", i), rname = probes[i], pos = 10L), ""), con)
    close(con)
    on.exit(unlink(sam), add = FALSE)
    bam <- suppressMessages(
        Rsamtools::asBam(sam, file.path(dir, name), overwrite = TRUE,
                         indexDestination = FALSE))
    list(bam = bam, contigs = nm, probes = probes)
}
