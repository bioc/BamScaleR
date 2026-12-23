# Edge-case BAM corpus for the differential tests in
# test-correctness-vs-standard.R.
#
# Every file is written from SAM text with Rsamtools::asBam(), so the corpus
# needs no external program and the standard readers and BamScaleR see exactly
# the same bytes. asBam() sorts by coordinate and htslib chooses each tag's
# narrowest storage type, so the BAM records are the ones a real pipeline
# produces rather than a hand-assembled approximation.
#
# bs_corpus() builds the corpus once per test session and returns a named list
# of paths. Members are small; the whole corpus is a few hundred kilobytes.

# Query bases a CIGAR consumes: M, I, S, = and X. Used to give each record a
# SEQ and QUAL of the length the format requires.
.bs_qlen <- function(cigar) {
    if (identical(cigar, "*")) return(0L)
    ops <- regmatches(cigar, gregexpr("[0-9]+[MIDNSHP=X]", cigar))[[1]]
    len <- as.integer(sub("[A-Z=]$", "", ops))
    op <- substring(ops, nchar(ops))
    sum(len[op %in% c("M", "I", "S", "=", "X")])
}

# One SAM record. `seq` and `qual` default to runs of the length the CIGAR
# implies; pass "*" for a record without them.
bs_rec <- function(qname, flag = 0L, rname = "chr1", pos = 1L, mapq = 60L,
                   cigar = "10M", mrnm = "*", mpos = 0L, isize = 0L,
                   seq = NULL, qual = NULL, tags = character()) {
    n <- .bs_qlen(cigar)
    if (is.null(seq)) seq <- if (n > 0L) strrep("A", n) else "*"
    if (is.null(qual)) qual <- if (n > 0L) strrep("I", n) else "*"
    paste(c(qname, flag, rname, pos, mapq, cigar, mrnm, mpos, isize,
            seq, qual, tags), collapse = "\t")
}

# Write a BAM from SAM text. `sq` gives the @SQ lines as name = length.
bs_write_bam <- function(dir, name, records,
                         sq = c(chr1 = 100000L),
                         sort_order = "coordinate", index = TRUE) {
    sam <- file.path(dir, paste0(name, ".sam"))
    writeLines(c(
        sprintf("@HD\tVN:1.6\tSO:%s", sort_order),
        sprintf("@SQ\tSN:%s\tLN:%d", names(sq), as.integer(sq)),
        as.character(unlist(records, use.names = FALSE))
    ), sam)
    out <- Rsamtools::asBam(sam, file.path(dir, name),
                            overwrite = TRUE, indexDestination = index)
    unlink(sam)
    out
}

# Every field BamScaleR supports, in Rsamtools::scanBamWhat() order. The two
# that file leaves out, groupid and mate_status, are products of Rsamtools' own
# mate pairing rather than of the records.
ALL_WHAT <- c("qname", "flag", "rname", "strand", "pos", "qwidth", "mapq",
              "cigar", "mrnm", "mpos", "isize", "seq", "qual")

# bam_read(as = "scanBam") against scanBam(), field by field, so that a failure
# names the field and the file rather than printing two whole lists.
expect_scanbam_fields <- function(bam, what = ALL_WHAT, tag = character(),
                                  param = NULL, threads = 1L,
                                  label = basename(bam)) {
    if (is.null(param)) {
        param <- Rsamtools::ScanBamParam(what = what, tag = tag)
    }
    ref <- Rsamtools::scanBam(bam, param = param)
    got <- BamScaleR::bam_read(bam, param = param, as = "scanBam",
                               threads = threads)
    expect_identical(length(got), length(ref),
                     info = sprintf("%s: number of batches", label))
    for (b in seq_along(ref)) {
        for (fl in Rsamtools::bamWhat(param)) {
            expect_identical(
                got[[b]][[fl]], ref[[b]][[fl]],
                info = sprintf("%s | batch %d | field %s | threads %d",
                               label, b, fl, threads)
            )
        }
        expect_identical(
            got[[b]]$tag, ref[[b]]$tag,
            info = sprintf("%s | batch %d | tags | threads %d", label, b, threads)
        )
    }
    invisible(NULL)
}


# coverage() of the standard reader's result: the reference that
# bam_coverage() is compared against.
bs_reference_coverage <- function(bam) {
    GenomicRanges::coverage(
        suppressWarnings(GenomicAlignments::readGAlignments(bam)))
}

.bs_corpus_cache <- new.env(parent = emptyenv())

bs_corpus <- function() {
    if (!is.null(.bs_corpus_cache$paths)) return(.bs_corpus_cache$paths)

    dir <- file.path(tempdir(), "bamscaler-corpus")
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    p <- list()

    # --- size, and the BGZF block boundary -----------------------------------
    # A BAM whose records all fit in the decompression budget of the header read
    # (about 64 kB uncompressed, roughly the first thousand short reads) took a
    # different path through ompBAM than a larger one, and returned nothing.
    p$empty <- bs_write_bam(dir, "empty", character())
    p$one_record <- bs_write_bam(dir, "one_record", bs_rec("r1", pos = 11L))
    p$one_block <- bs_write_bam(dir, "one_block",
        vapply(1:900, function(i) bs_rec(sprintf("q%05d", i), pos = i), ""))
    p$two_blocks <- bs_write_bam(dir, "two_blocks",
        vapply(1:2500, function(i) bs_rec(sprintf("q%05d", i), pos = i), ""))

    # --- CIGARs above the 65,535-operation field ------------------------------
    # Stored as a <l_seq>S<ref_len>N placeholder plus a CG:B,I tag.
    long_cigar <- strrep("1M1I", 40000L)          # 80,000 operations
    p$long_cigar_only <- bs_write_bam(dir, "long_cigar_only",
        bs_rec("long1", pos = 1L, cigar = long_cigar))
    p$long_cigar <- bs_write_bam(dir, "long_cigar", c(
        bs_rec("long1", pos = 1L, cigar = long_cigar),
        bs_rec("long2", pos = 50001L, cigar = strrep("2M1D", 30000L)),
        vapply(1:50, function(i) bs_rec(sprintf("s%03d", i), pos = 90000L + i), "")
    ))
    # A CIGAR that merely looks like the placeholder: a soft clip of every base
    # followed by N, and no CG tag. htslib leaves it alone and so must we.
    p$placeholder_no_cg <- bs_write_bam(dir, "placeholder_no_cg", c(
        bs_rec("fp1", pos = 1L, cigar = "100S50N"),
        bs_rec("fp2", pos = 500L, cigar = "60S40N"),
        bs_rec("ok1", pos = 900L, cigar = "10M")
    ))

    # --- CIGAR operations -----------------------------------------------------
    p$ops <- bs_write_bam(dir, "ops", c(
        bs_rec("m", pos = 100L, cigar = "20M"),
        bs_rec("soft", pos = 200L, cigar = "5S10M5S"),
        bs_rec("hard", pos = 300L, cigar = "5H10M5H"),
        bs_rec("ins", pos = 400L, cigar = "5M3I5M"),
        bs_rec("del", pos = 500L, cigar = "5M3D5M"),
        bs_rec("skip", pos = 600L, cigar = "5M100N5M"),
        bs_rec("pad", pos = 700L, cigar = "5M2P5M"),
        bs_rec("eqx", pos = 800L, cigar = "5=3X2="),
        bs_rec("all", pos = 900L, cigar = "2H3S4M1I2D5N1P3=2X4S1H"),
        bs_rec("onebase", pos = 1000L, cigar = "1M"),
        bs_rec("allsoft", pos = 1100L, cigar = "25S")
    ))

    # --- unmapped, and records without SEQ ------------------------------------
    p$unmapped <- bs_write_bam(dir, "unmapped", c(
        bs_rec("u1", flag = 4L, rname = "*", pos = 0L, mapq = 0L, cigar = "*",
               seq = strrep("ACGT", 5L), qual = strrep("I", 20L)),
        bs_rec("u2", flag = 4L, rname = "*", pos = 0L, mapq = 0L, cigar = "*"),
        bs_rec("m1", pos = 100L),
        bs_rec("m2", pos = 200L, flag = 16L)
    ))
    p$no_seq <- bs_write_bam(dir, "no_seq", c(
        bs_rec("n1", pos = 100L, cigar = "10M", seq = "*", qual = "*"),
        bs_rec("n2", pos = 200L, cigar = "20M", seq = "*", qual = "*"),
        bs_rec("n3", pos = 300L)
    ))

    # --- MAPQ, including 255 ("unavailable") ----------------------------------
    p$mapq <- bs_write_bam(dir, "mapq",
        Map(function(i, q) bs_rec(sprintf("m%03d", i), pos = 100L * i, mapq = q),
            seq_along(c(0L, 1L, 10L, 30L, 60L, 254L, 255L)),
            c(0L, 1L, 10L, 30L, 60L, 254L, 255L)))

    # --- flag combinations -----------------------------------------------------
    flags <- c(0L, 16L, 256L, 272L, 512L, 1024L, 2048L, 2064L, 1040L, 1280L)
    p$flags <- bs_write_bam(dir, "flags",
        Map(function(i, f) bs_rec(sprintf("f%03d", i), flag = f, pos = 100L * i),
            seq_along(flags), flags))

    # --- pairs -----------------------------------------------------------------
    p$paired <- bs_write_bam(dir, "paired", c(
        # proper pair on chr1
        bs_rec("p1", flag = 99L,  rname = "chr1", pos = 100L, mrnm = "=", mpos = 300L, isize = 220L),
        bs_rec("p1", flag = 147L, rname = "chr1", pos = 300L, mrnm = "=", mpos = 100L, isize = -220L),
        # pair with the mate on chr2
        bs_rec("p2", flag = 97L,  rname = "chr1", pos = 500L, mrnm = "chr2", mpos = 100L),
        bs_rec("p2", flag = 145L, rname = "chr2", pos = 100L, mrnm = "chr1", mpos = 500L),
        # mate unmapped
        bs_rec("p3", flag = 73L,  rname = "chr1", pos = 700L, mrnm = "=", mpos = 700L),
        bs_rec("p3", flag = 133L, rname = "chr1", pos = 700L, mapq = 0L, cigar = "*",
               mrnm = "=", mpos = 700L, seq = strrep("A", 10L), qual = strrep("I", 10L)),
        # secondary alignment of a pair
        bs_rec("p4", flag = 355L, rname = "chr1", pos = 900L, mrnm = "=", mpos = 1100L, isize = 210L),
        bs_rec("p4", flag = 403L, rname = "chr1", pos = 1100L, mrnm = "=", mpos = 900L, isize = -210L),
        # unpaired record among them
        bs_rec("s1", rname = "chr1", pos = 1300L)
    ), sq = c(chr1 = 100000L, chr2 = 50000L))

    # --- positions at the edges of a sequence ----------------------------------
    p$boundaries <- bs_write_bam(dir, "boundaries", c(
        bs_rec("b1", rname = "small", pos = 1L, cigar = "10M"),
        bs_rec("b2", rname = "small", pos = 91L, cigar = "10M"),   # ends exactly at LN
        bs_rec("b3", rname = "small", pos = 96L, cigar = "10M"),   # runs past LN
        bs_rec("b4", rname = "small", pos = 100L, cigar = "1M")    # last base
    ), sq = c(small = 100L))

    # --- several sequences, one of them without records ------------------------
    p$multi_contig <- bs_write_bam(dir, "multi_contig", c(
        bs_rec("a1", rname = "chrA", pos = 100L),
        bs_rec("a2", rname = "chrA", pos = 200L),
        bs_rec("c1", rname = "chrC", pos = 50L),
        bs_rec("c2", rname = "chrC", pos = 60L, flag = 16L)
    ), sq = c(chrA = 1000L, chrB = 2000L, chrC = 3000L))

    # --- every tag type the format defines -------------------------------------
    # SAM text has one integer type; htslib narrows each value on write, so these
    # magnitudes cover the stored types c, C, s, S, i and I.
    p$tags <- bs_write_bam(dir, "tags", c(
        bs_rec("t1", pos = 100L, tags = c(
            "XA:A:c", "NM:i:3", "XN:i:-128", "XC:i:255", "XS:i:-32768",
            "XU:i:65535", "XL:i:-2147483647", "XM:i:2147483647",
            "XF:f:3.14159", "XZ:Z:a string with spaces", "XH:H:1AE301",
            "BC:B:c,-1,2,-3", "BD:B:C,1,2,250", "BE:B:s,-300,300",
            "BF:B:S,1,60000", "BG:B:i,-100000,100000", "BH:B:I,1,4000000000",
            "BI:B:f,1.5,-2.5")),
        bs_rec("t2", pos = 200L, tags = c("NM:i:0", "XZ:Z:")),
        bs_rec("t3", pos = 300L),                                  # no tags at all
        bs_rec("t4", pos = 400L, tags = c("XA:A:x", "XF:f:-0.5"))
    ))

    # --- read names at the format's limit ---------------------------------------
    p$long_qname <- bs_write_bam(dir, "long_qname", c(
        bs_rec(strrep("n", 254L), pos = 100L),
        bs_rec("a", pos = 200L),
        bs_rec(strrep("xy", 100L), pos = 300L)
    ))

    # --- junctions and repeated positions ----------------------------------------
    p$spliced <- bs_write_bam(dir, "spliced", c(
        bs_rec("j1", pos = 100L, cigar = "10M50N10M"),
        bs_rec("j2", pos = 200L, cigar = "5M100N5M2000N5M"),
        bs_rec("j3", pos = 300L, cigar = "20M"),
        bs_rec("j4", pos = 400L, cigar = "3M1N3M1N3M1N3M")
    ))
    p$same_pos <- bs_write_bam(dir, "same_pos",
        vapply(1:50, function(i) bs_rec(sprintf("d%03d", i), pos = 500L), ""))

    # --- randomised records, from a fixed seed ------------------------------------
    p$random <- bs_write_bam(dir, "random", bs_random_records(1500L, seed = 20261223L),
                             sq = c(rchr1 = 50000L, rchr2 = 30000L))

    # --- BAMs shipped by the packages this one is compared against -----------------
    p$ompbam_example <- ompBAM::example_BAM("Unsorted")
    ex1 <- system.file("extdata", "ex1.bam", package = "Rsamtools")
    if (nzchar(ex1)) p$rsamtools_ex1 <- ex1

    .bs_corpus_cache$paths <- p
    p
}

# Random but valid records: a seeded generator, so a failure is reproducible.
bs_random_records <- function(n, seed) {
    set.seed(seed)
    chrs <- c("rchr1", "rchr2")
    lens <- c(rchr1 = 50000L, rchr2 = 30000L)
    bases <- c("A", "C", "G", "T", "N")
    vapply(seq_len(n), function(i) {
        unmapped <- stats::runif(1) < 0.05
        chr <- sample(chrs, 1L)
        qlen <- sample(20:120, 1L)
        if (unmapped) {
            return(bs_rec(sprintf("r%05d", i), flag = 4L, rname = "*", pos = 0L,
                          mapq = 0L, cigar = "*",
                          seq = paste(sample(bases, qlen, TRUE), collapse = ""),
                          qual = paste(sample(strsplit(rawToChar(as.raw(34:73)), "")[[1]],
                                              qlen, TRUE), collapse = "")))
        }
        # A CIGAR of random operations that consumes exactly qlen query bases.
        left <- qlen
        parts <- character()
        while (left > 0L) {
            op <- sample(c("M", "M", "M", "I", "S", "=", "X"), 1L)
            take <- min(left, sample(1:30, 1L))
            parts <- c(parts, paste0(take, op))
            left <- left - take
            # Operations that consume reference only, between query operations.
            if (left > 0L && stats::runif(1) < 0.3) {
                parts <- c(parts, paste0(sample(1:200, 1L), sample(c("D", "N"), 1L)))
            }
        }
        cigar <- paste(parts, collapse = "")
        span <- sum(as.integer(sub("[A-Z=]$", "", regmatches(cigar,
            gregexpr("[0-9]+[MDN=X]", cigar))[[1]])))
        pos <- sample(seq_len(max(1L, lens[[chr]] - span)), 1L)
        bs_rec(sprintf("r%05d", i),
               flag = sample(c(0L, 16L, 256L, 272L, 1024L), 1L),
               rname = chr, pos = pos, mapq = sample(c(0L, 1L, 30L, 60L, 255L), 1L),
               cigar = cigar,
               seq = paste(sample(bases, qlen, TRUE), collapse = ""),
               qual = paste(sample(strsplit(rawToChar(as.raw(34:73)), "")[[1]],
                                   qlen, TRUE), collapse = ""),
               tags = if (stats::runif(1) < 0.5) sprintf("NM:i:%d", sample(0:5, 1L)) else character())
    }, "")
}
