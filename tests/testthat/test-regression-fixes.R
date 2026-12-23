# One test per defect found while enumerating the API surface.
#
# Each of these returned a wrong answer, warned where the standard readers do
# not, crashed the session, or ran without end. They are grouped by the part of
# the package they belong to, and each test names what went wrong, so a failure
# here says which defect has come back rather than only that something differs.
#
# As in test-correctness-vs-standard.R, the expected value is whatever
# Rsamtools or GenomicAlignments returns for the same file and the same
# settings wherever a reference exists. Where none does -- a header the
# standard readers reject outright, a bigWig field -- the test asserts the
# documented behaviour, and says so.

ALL_WHAT_FIELDS <- Rsamtools::scanBamWhat()
SUPPORTED_WHAT <- setdiff(ALL_WHAT_FIELDS, c("groupid", "mate_status"))


# --- a damaged header is reported, not read past -------------------------------

test_that("a header that runs past the end of the file is an error", {
    # Reading l_text bytes of header text without checking l_text against what
    # the file holds read off the end of the decompression buffer (SIGSEGV);
    # allocating one name per declared reference without that check ran until
    # the machine was out of memory. Neither returns here.
    dmg <- bs_damaged()
    for (nm in c("l_text_past_eof", "n_ref_past_eof", "short_ref_list")) {
        expect_error(
            BamScaleR::bam_read(dmg[[nm]], what = "qname"),
            regexp = "BAM header", info = nm)
        # The message names the file, which matters when a list of BAMs is read.
        expect_error(
            BamScaleR::bam_read(dmg[[nm]], what = "qname"),
            regexp = basename(dmg[[nm]]), fixed = FALSE, info = nm)
    }
})

test_that("a header with a repeated reference name is an error", {
    # SAM requires @SQ SN to be unique. With two the same, every record of the
    # second reference was reported under the first, and the seqinfo of a
    # GAlignments result held one name twice.
    dmg <- bs_damaged()
    expect_error(
        BamScaleR::bam_read(dmg$duplicate_sn, what = "rname"),
        "appears more than once")
    expect_error(BamScaleR::bam_count(dmg$duplicate_sn), "appears more than once")
})

test_that("a reference longer than an R integer is an error", {
    # Such a length cannot reach seqlengths() intact; it came back negative.
    dmg <- bs_damaged()
    expect_error(
        BamScaleR::bam_read(dmg$ref_too_long, what = "rname"),
        "above the 2147483647 that SAM allows")
})

test_that("a corrupt record is reported, with the file named", {
    # A record naming a reference the header does not declare was read as
    # mapped, giving NA rname and pos beside a real strand, mapq and cigar --
    # a row scanBam() never produces -- while the GAlignments path dropped it,
    # so the two disagreed on how many records the file holds. A record whose
    # read name is of length zero, which the format forbids, had every later
    # field read one byte early: the probe suite saw a CIGAR of "167773878?"
    # and a GAlignments whose end preceded its start.
    dmg <- bs_damaged()
    for (nm in c("record_bad_refid", "record_no_name")) {
        expect_error(
            BamScaleR::bam_read(dmg[[nm]], what = c("qname", "rname", "pos")),
            regexp = "corrupt record", info = nm)
        expect_error(
            BamScaleR::bam_read(dmg[[nm]], what = c("qname", "rname", "pos")),
            regexp = basename(dmg[[nm]]), info = nm)
        # Every entry point checks, not only the one that reads fields.
        expect_error(BamScaleR::bam_count(dmg[[nm]]), "corrupt record", info = nm)
        expect_error(BamScaleR::bam_coverage(dmg[[nm]]), "corrupt record", info = nm)
        expect_error(
            BamScaleR::bam_read(dmg[[nm]], what = c("rname", "pos", "cigar", "strand"),
                                as = "GAlignments"),
            "corrupt record", info = nm)
    }
})

test_that("a missing end-of-file block warns and reads what is there", {
    # The mark of a truncated transfer. ompBAM treated it as a fatal error and
    # returned nothing, where samtools and scanBam() read the file as far as it
    # goes and warn; the file in hand is often all there is.
    dmg <- bs_damaged()
    expect_warning(
        got <- BamScaleR::bam_read(dmg$no_eof_marker, what = SUPPORTED_WHAT),
        "no BGZF end-of-file block")
    ref <- suppressWarnings(Rsamtools::scanBam(
        dmg$no_eof_marker,
        param = Rsamtools::ScanBamParam(what = SUPPORTED_WHAT))[[1]])
    expect_identical(nrow(got), length(ref$qname))
    expect_identical(as.character(got$qname), ref$qname)
    expect_identical(got$pos, ref$pos)
})


# --- a BAM whose header declares no reference sequence ---------------------------

test_that("a BAM with no @SQ line is read, field for field", {
    # What an aligner writes for a read set in which nothing aligned. ompBAM
    # rejected the header, so the file could not be read at all.
    odd <- bs_odd()
    for (th in c(1L, 4L)) {
        expect_scanbam_fields(odd$no_sq, what = SUPPORTED_WHAT, threads = th,
                              label = "no @SQ")
    }
})

test_that("the summaries of a BAM with no @SQ line match the standard readers", {
    odd <- bs_odd()
    expect_identical(BamScaleR::bam_coverage(odd$no_sq),
                     bs_reference_coverage(odd$no_sq))
    # Every record is unmapped, so all of them are counted under "*", and
    # neither a mapping-quality nor a fragment-size distribution has any row.
    cnt <- BamScaleR::bam_count(odd$no_sq)
    expect_identical(as.character(cnt$seqname), "*")
    expect_identical(sum(cnt$count), 4)
    expect_identical(nrow(BamScaleR::mapq_dist(odd$no_sq)), 0L)
    expect_identical(nrow(BamScaleR::fragment_sizes(odd$no_sq)), 0L)
    # GAlignments output keeps no record and no metadata column, as the
    # reference keeps none.
    expect_identical(
        BamScaleR::bam_read(odd$no_sq, what = character(), as = "GAlignments"),
        suppressWarnings(GenomicAlignments::readGAlignments(odd$no_sq)))
})

test_that("a reference name at the length SAM permits is read", {
    # The header reader copied each name into a fixed 1,000-byte buffer, so a
    # name of that length overflowed it and the session aborted (SIGABRT).
    odd <- bs_odd()
    expect_scanbam_fields(odd$long_sn, what = c("qname", "rname", "pos"),
                          label = "1000-character SN")
    got <- BamScaleR::bam_read(odd$long_sn, what = "rname")
    expect_identical(nchar(as.character(got$rname)), 1000L)
})


# --- tags ------------------------------------------------------------------------

test_that("a c-typed tag is read at any offset in the record", {
    # ompBAM's tagVal_c() held the offset of the value in an int8_t, where
    # every other type holds it in a uint32_t. From about 55 bases on, the
    # offset wrapped and the function returned whichever byte it then landed
    # on: bowtie2's AS and XS, which htslib stores as `c` for the usual
    # magnitudes, were wrong for every read of ordinary length.
    odd <- bs_odd()
    for (th in c(1L, 4L)) {
        expect_scanbam_fields(odd$c_tag_offsets,
                              what = c("qname", "qwidth"),
                              tag = c("AS", "XS", "NM"), threads = th,
                              label = "c tag by read length")
    }
    # And in every other output shape, since each reads tags its own way.
    for (as in c("DataFrame", "data.frame")) {
        got <- BamScaleR::bam_read(odd$c_tag_offsets, what = "qname",
                                   tag = c("AS", "XS"), as = as)
        ref <- Rsamtools::scanBam(odd$c_tag_offsets, param = Rsamtools::ScanBamParam(
            what = "qname", tag = c("AS", "XS")))[[1]]
        expect_identical(as.integer(got$AS), ref$tag$AS, info = as)
        expect_identical(as.integer(got$XS), ref$tag$XS, info = as)
    }
    ga <- BamScaleR::bam_read(odd$c_tag_offsets,
                              what = c("rname", "pos", "cigar", "strand"),
                              tag = c("AS", "XS"), as = "GAlignments")
    ref_ga <- suppressWarnings(GenomicAlignments::readGAlignments(
        odd$c_tag_offsets,
        param = Rsamtools::ScanBamParam(what = c("rname", "pos", "cigar", "strand"),
                                        tag = c("AS", "XS"))))
    expect_identical(ga, ref_ga)
})

test_that("a tag no record carries is logical NA, and NULL in scanBam shape", {
    # It was a character column of NA, so a tag's type depended on whether the
    # file happened to carry it. readGAlignments() gives a logical column.
    corpus <- bs_corpus()
    for (nm in c("tags", "one_record", "ops")) {
        got <- BamScaleR::bam_read(corpus[[nm]], what = "qname", tag = "ZZ")
        expect_true(is.logical(got$ZZ), info = nm)
        expect_true(all(is.na(got$ZZ)), info = nm)
        ref <- Rsamtools::scanBam(corpus[[nm]], param = Rsamtools::ScanBamParam(
            what = "qname", tag = "ZZ"))[[1]]
        scan <- BamScaleR::bam_read(corpus[[nm]], what = "qname", tag = "ZZ",
                                    as = "scanBam")[[1]]
        expect_identical(scan$tag, ref$tag, info = nm)
        ga <- BamScaleR::bam_read(corpus[[nm]], what = "rname", tag = "ZZ",
                                  as = "GAlignments")
        ref_ga <- suppressWarnings(GenomicAlignments::readGAlignments(
            corpus[[nm]], param = Rsamtools::ScanBamParam(what = "rname", tag = "ZZ")))
        expect_identical(ga, ref_ga, info = nm)
    }
})

test_that("a tag asked for twice is returned as scanBam returns it", {
    # unique() was applied to the request, so scanBam shape came back one tag
    # short of what was asked for.
    corpus <- bs_corpus()
    tags <- c("NM", "NM", "XZ")
    param <- Rsamtools::ScanBamParam(what = "qname", tag = tags)
    expect_identical(
        BamScaleR::bam_read(corpus$tags, param = param, as = "scanBam"),
        Rsamtools::scanBam(corpus$tags, param = param))
    # A data frame cannot hold two columns of one name, so it holds it once.
    got <- BamScaleR::bam_read(corpus$tags, what = "qname", tag = tags)
    expect_identical(sum(names(got) == "NM"), 1L)
})

test_that("a tag name that is not two characters is an error", {
    corpus <- bs_corpus()
    for (bad in list("N", "NMX", "")) {
        expect_error(BamScaleR::bam_read(corpus$tags, what = "qname", tag = bad),
                     "two characters", info = bad)
    }
})


# --- the fields of a result ------------------------------------------------------

test_that("fields come in scanBamWhat() order however they were asked for", {
    # The columns followed the order of the request, where scanBam() returns
    # them in its own order, so a result could not be bound to or compared with
    # one from scanBam() without reordering.
    corpus <- bs_corpus()
    specs <- list(
        rev(SUPPORTED_WHAT),
        c("pos", "qname"),
        c("seq", "flag", "qual"),
        c("isize", "mrnm", "mpos", "rname"),
        sample(SUPPORTED_WHAT),
        SUPPORTED_WHAT)
    for (w in specs) {
        param <- Rsamtools::ScanBamParam(what = w)
        ref <- Rsamtools::scanBam(corpus$random, param = param)[[1]]
        got <- BamScaleR::bam_read(corpus$random, param = param, as = "scanBam")[[1]]
        expect_identical(names(got), names(ref),
                         info = paste(w, collapse = ","))
        for (fl in names(ref)) {
            expect_identical(got[[fl]], ref[[fl]],
                             info = sprintf("%s | %s", paste(w, collapse = ","), fl))
        }
        # The frame shapes take the same order, less the fields they cannot hold.
        df <- BamScaleR::bam_read(corpus$random, param = param, as = "DataFrame")
        expect_identical(names(df), names(ref),
                         info = paste(w, collapse = ","))
    }
})

test_that("asking only for tags returns only the tags", {
    corpus <- bs_corpus()
    param <- Rsamtools::ScanBamParam(what = character(), tag = c("NM", "XZ"))
    expect_identical(
        BamScaleR::bam_read(corpus$tags, param = param, as = "scanBam"),
        Rsamtools::scanBam(corpus$tags, param = param))
})

test_that("the fields scanBam() derives from pairing are dropped with a warning", {
    # groupid and mate_status are products of Rsamtools' own mate pairing, not
    # of the records. They were accepted and silently returned as NA.
    corpus <- bs_corpus()
    expect_warning(
        got <- BamScaleR::bam_read(corpus$paired,
                                   what = c("qname", "groupid", "mate_status")),
        "groupid")
    expect_identical(names(got), "qname")
})

test_that("an explicitly empty request warns before the defaults are read", {
    # ?bam_read records the difference: scanBam() warns and returns nothing,
    # while BamScaleR warns and reads its default fields, which is what a
    # caller who passed ScanBamParam(which = ...) without a `what` wanted. It
    # used to read them without saying so.
    corpus <- bs_corpus()
    expect_warning(
        got <- BamScaleR::bam_read(corpus$one_record, what = character(),
                                   tag = character()),
        "no BAM fields selected")
    expect_identical(names(got),
                     c("qname", "flag", "rname", "pos", "mapq", "cigar"))
    # Omitting `what` asks for the same fields and says nothing.
    expect_silent(plain <- BamScaleR::bam_read(corpus$one_record))
    expect_identical(names(plain), names(got))
    # A GAlignments result takes no metadata column from the fallback: the
    # reference returns none either.
    expect_warning(
        ga <- BamScaleR::bam_read(corpus$one_record, what = character(),
                                  tag = character(), as = "GAlignments"),
        "no BAM fields selected")
    expect_identical(ncol(S4Vectors::mcols(ga)), 0L)
})

test_that("the same-as-reference base is reported as scanBam reports it", {
    # BAM nt16 code 0 is SAM's "=", a base equal to the reference. The
    # Biostrings DNA alphabet has no letter for it and scanBam() reports "-";
    # the compact decoder gave "=", so compact and compatible output disagreed.
    odd <- bs_odd()
    expect_scanbam_fields(odd$equals_base, what = c("qname", "seq", "qual"),
                          label = "= base")
    ref <- Rsamtools::scanBam(odd$equals_base, param = Rsamtools::ScanBamParam(
        what = "seq"))[[1]]$seq
    compact <- BamScaleR::bam_read(odd$equals_base, what = c("seq", "qual"),
                                  seqqual_mode = "compact", as = "data.frame")
    expect_identical(
        BamScaleR::decode_compact_seq(compact$seq, compact$seq_width),
        as.character(ref))
})


# --- which ------------------------------------------------------------------------

test_that("a which range selects an unmapped record stored on that range", {
    # A record that is unmapped but carries RNAME and POS -- what a writer does
    # with the unmapped mate of a mapped read -- is selected on the position it
    # stores, as samtools and scanBam() select it. The interval test used the
    # reported position, which is NA for such a record, so all of them were
    # dropped: 17 of the 727 records that samtools counts in Rsamtools' ex1.bam
    # over seq1:1-800.
    odd <- bs_odd()
    which <- GenomicRanges::GRanges(c("chr1", "chr1"),
                                   IRanges::IRanges(c(900L, 4900L),
                                                    c(1100L, 5100L)))
    param <- Rsamtools::ScanBamParam(what = c("qname", "flag", "rname", "pos"),
                                     which = which)
    ref <- Rsamtools::scanBam(odd$placed_unmapped, param = param)
    got <- BamScaleR::bam_read(odd$placed_unmapped, param = param, as = "scanBam")
    expect_identical(lengths(lapply(got, `[[`, "qname")),
                     lengths(lapply(ref, `[[`, "qname")))
    expect_identical(sort(unlist(lapply(got, `[[`, "qname"), use.names = FALSE)),
                     sort(unlist(lapply(ref, `[[`, "qname"), use.names = FALSE)))
    # bam_count applies the same test.
    expect_identical(
        as.integer(sum(BamScaleR::bam_count(odd$placed_unmapped,
                                            param = param)$count)),
        as.integer(sum(Rsamtools::countBam(odd$placed_unmapped,
                                           param = param)$records)))
})

test_that("which selection agrees with scanBam over the corpus", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        bam <- corpus[[nm]]
        si <- Rsamtools::scanBamHeader(bam)[[1]]$targets
        # scanBam() reads a `which` through the BAM index, so a file without
        # one has no reference to compare against. BamScaleR reads the whole
        # file, so it needs none.
        if (!length(si) || !file.exists(paste0(bam, ".bai"))) next
        # Two ranges on the first reference, and one on the last. A range is
        # kept only where it fits inside its reference.
        first <- names(si)[1]
        last <- names(si)[length(si)]
        spans <- list(c(first, 1L, min(500L, si[[1]])),
                      c(first, 1000L, min(5000L, si[[1]])),
                      c(last, 1L, min(2000L, si[[length(si)]])))
        spans <- Filter(function(x) as.integer(x[2]) <= as.integer(x[3]), spans)
        if (!length(spans)) next
        gr <- GenomicRanges::GRanges(
            vapply(spans, `[`, "", 1L),
            IRanges::IRanges(as.integer(vapply(spans, `[`, "", 2L)),
                             as.integer(vapply(spans, `[`, "", 3L))))
        param <- Rsamtools::ScanBamParam(
            what = c("qname", "flag", "rname", "pos", "cigar"), which = gr)
        ref <- Rsamtools::scanBam(bam, param = param)
        got <- BamScaleR::bam_read(bam, param = param, as = "scanBam")
        # ?bam_read records that a record overlapping several ranges is
        # returned once, so the comparison is over the union. A read name can
        # belong to more than one record, so a record is keyed by its name, its
        # flag and the position it stores.
        key <- function(x) sort(unique(paste(x$qname, x$flag, x$rname, x$pos)))
        expect_identical(
            key(list(qname = unlist(lapply(got, `[[`, "qname"), use.names = FALSE),
                     flag = unlist(lapply(got, `[[`, "flag"), use.names = FALSE),
                     rname = unlist(lapply(got, function(b) as.character(b$rname)),
                                    use.names = FALSE),
                     pos = unlist(lapply(got, `[[`, "pos"), use.names = FALSE))),
            key(list(qname = unlist(lapply(ref, `[[`, "qname"), use.names = FALSE),
                     flag = unlist(lapply(ref, `[[`, "flag"), use.names = FALSE),
                     rname = unlist(lapply(ref, function(b) as.character(b$rname)),
                                    use.names = FALSE),
                     pos = unlist(lapply(ref, `[[`, "pos"), use.names = FALSE))),
            info = nm)
    }
})

test_that("seq and qual over several ranges hold only the records returned", {
    # Each batch's seq was a subset view of the whole file's pool, so it was
    # not identical() to scanBam()'s even where every letter agreed.
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        bam <- corpus[[nm]]
        si <- Rsamtools::scanBamHeader(bam)[[1]]$targets
        if (!length(si) || !file.exists(paste0(bam, ".bai"))) next
        if (si[[1]] < 900L) next
        gr <- GenomicRanges::GRanges(
            rep(names(si)[1], 2L),
            IRanges::IRanges(c(1L, 200L), c(150L, 900L)))
        param <- Rsamtools::ScanBamParam(what = c("qname", "seq", "qual"),
                                         which = gr)
        ref <- Rsamtools::scanBam(bam, param = param)
        got <- BamScaleR::bam_read(bam, param = param, as = "scanBam")
        for (b in seq_along(ref)) {
            if (!length(ref[[b]]$qname)) next
            keep <- !duplicated(ref[[b]]$qname) &
                ref[[b]]$qname %in% got[[b]]$qname
            if (!all(keep)) next
            expect_identical(got[[b]]$seq, ref[[b]]$seq,
                             info = sprintf("%s | batch %d | seq", nm, b))
            expect_identical(got[[b]]$qual, ref[[b]]$qual,
                             info = sprintf("%s | batch %d | qual", nm, b))
        }
    }
})


# --- flags ---------------------------------------------------------------------------

test_that("flag filtering reads the keep0/keep1 masks scanBamFlag builds", {
    # The filter was read back through its named logical form, which cannot
    # express a bit that is forbidden both set and clear. A mask built by hand
    # was then read as its opposite.
    corpus <- bs_corpus()
    bits <- c(1L, 2L, 4L, 8L, 16L, 32L, 64L, 128L, 256L, 512L, 1024L, 2048L)
    for (b in bits) {
        for (want in c(TRUE, FALSE)) {
            keep <- if (want) c(keep0 = bitwAnd(bitwNot(b), 0xFFFL),
                                keep1 = 0xFFFL)
                    else c(keep0 = 0xFFFL, keep1 = bitwAnd(bitwNot(b), 0xFFFL))
            param <- Rsamtools::ScanBamParam(what = c("qname", "flag"),
                                             flag = keep)
            ref <- Rsamtools::scanBam(corpus$flags, param = param)[[1]]
            got <- BamScaleR::bam_read(corpus$flags, param = param,
                                       as = "scanBam")[[1]]
            expect_identical(got$flag, ref$flag,
                             info = sprintf("bit %d set=%s", b, want))
        }
    }
    # A mask no record can satisfy selects nothing, as in scanBam().
    contradictory <- c(keep0 = 0xFEFL, keep1 = 0xFEFL)
    param <- Rsamtools::ScanBamParam(what = "flag", flag = contradictory)
    expect_identical(
        BamScaleR::bam_read(corpus$flags, param = param, as = "scanBam")[[1]]$flag,
        Rsamtools::scanBam(corpus$flags, param = param)[[1]]$flag)
})


# --- bigWig ----------------------------------------------------------------------------

test_that("a bigWig records the coverage's own maximum and sums", {
    # Two defects met here. The running minimum and maximum were updated in one
    # if/else, so a value that lowered the minimum was never offered to the
    # maximum: a file whose highest value occurred only in its first interval
    # reported a lower one. And the initial maximum was DBL_MIN, the smallest
    # positive double (2.2e-308), not -DBL_MAX, so a file with one interval
    # reported that instead of its value -- the number a genome browser then
    # autoscales the track to.
    corpus <- bs_corpus()
    dir <- withr::local_tempdir()
    for (nm in names(corpus)) {
        out <- file.path(dir, paste0(nm, ".bw"))
        BamScaleR::bam_coverage_bigwig(corpus[[nm]], out, threads = 1L)
        got <- bs_bw_summary(out)
        want <- bs_coverage_summary(BamScaleR::bam_coverage(corpus[[nm]]))
        expect_false(is.null(got), info = nm)
        if (want$validCount == 0) {
            # ?bam_coverage_bigwig records that a file with no covered base
            # gets one zero-valued interval, so that it has an index a reader
            # will open.
            expect_identical(got$validCount, 1, info = nm)
            expect_equal(got$maxVal, 0, info = nm)
            next
        }
        expect_identical(got$validCount, want$validCount, info = nm)
        expect_equal(got$maxVal, want$maxVal, info = nm)
        expect_equal(got$minVal, want$minVal, info = nm)
        expect_equal(got$sumData, want$sumData, info = nm)
        expect_equal(got$sumSquares, want$sumSquares, info = nm)
    }
})

test_that("every bigWig written carries an index a reader will accept", {
    # With no data block libBigWig writes no R-tree index and still reports
    # success, leaving fullIndexOffset at zero -- which every kent-derived
    # reader refuses ("not a chromosome id r-tree index file"), rtracklayer
    # included. A BAM with no record, or none that maps, produced such a file.
    corpus <- bs_corpus()
    dir <- withr::local_tempdir()
    for (nm in names(corpus)) {
        out <- file.path(dir, paste0(nm, ".bw"))
        BamScaleR::bam_coverage_bigwig(corpus[[nm]], out, threads = 1L)
        hdr <- bs_bw_header(out)
        expect_identical(hdr$magic, BIGWIG_MAGIC, info = nm)
        expect_gt(hdr$fullIndexOffset, 0)
        expect_identical(hdr$indexMagic, BIGWIG_IDX_MAGIC, info = nm)
        expect_gt(hdr$nBlocks, 0)
    }
})

test_that("a bigWig of a BAM with no covered base imports as zero coverage", {
    skip_on_os("windows")
    skip_if_not_installed("rtracklayer")
    corpus <- bs_corpus()
    odd <- bs_odd()
    dir <- withr::local_tempdir()
    # A BAM with no record, and one whose records are all unmapped.
    for (nm in c("empty", "unmapped_only")) {
        bam <- if (nm == "empty") corpus$empty else odd$unmapped_only
        expect_identical(
            sum(vapply(BamScaleR::bam_coverage(bam),
                       function(x) sum(as.numeric(x)), 0)), 0,
            info = nm)
        out <- file.path(dir, paste0(nm, ".bw"))
        BamScaleR::bam_coverage_bigwig(bam, out, threads = 1L)
        imp <- rtracklayer::import(out, as = "RleList")
        expect_true(all(vapply(imp, function(x) all(as.numeric(x) == 0), TRUE)),
                    info = nm)
        # The documented equivalent writes the same thing for the same input.
        rt <- file.path(dir, paste0(nm, "-rtracklayer.bw"))
        rtracklayer::export.bw(BamScaleR::bam_coverage(bam), rt)
        expect_identical(imp, rtracklayer::import(rt, as = "RleList"), info = nm)
    }
})

test_that("a bigWig of a BAM with no reference sequence is refused", {
    # bam_read() reads such a file, but a bigWig declares the references in its
    # header, so there is nothing to write. Asking for no zoom level and
    # writing nothing left a file whose index a reader refuses, which looked
    # like success.
    odd <- bs_odd()
    out <- file.path(withr::local_tempdir(), "no_sq.bw")
    expect_error(BamScaleR::bam_coverage_bigwig(odd$no_sq, out),
                 "declares no reference sequences")
    expect_false(file.exists(out))
})

test_that("a bigWig keeps every contig when there are more than one tree node", {
    # The chromosome B+ tree holds min(nKeys, 32767) keys per node, so above
    # that it gains a level, and its keys must be sorted by name because a
    # reader binary-descends the tree. They were written in the BAM header's
    # order, which is the aligner's; with names in descending order a reader
    # then found almost nothing -- 5 of 6 probe contigs were lost.
    skip_on_os("windows")
    skip_if_not_installed("rtracklayer")
    skip_on_cran()
    dir <- withr::local_tempdir()
    for (n in c(1000L, 32768L)) {
        many <- bs_many_contig_bam(dir, n)
        out <- file.path(dir, sprintf("many%d.bw", n))
        BamScaleR::bam_coverage_bigwig(many$bam, out, threads = 1L)
        imp <- rtracklayer::import(out, as = "RleList")
        expect_identical(length(imp), n, info = as.character(n))
        # Every contig of the header is there, and each probe keeps its own
        # coverage: a tree whose keys and values had come apart would report
        # another contig's.
        expect_true(all(many$probes %in% names(imp)), info = as.character(n))
        ref <- BamScaleR::bam_coverage(many$bam)
        for (p in many$probes) {
            expect_equal(as.numeric(imp[[p]]), as.numeric(ref[[p]]),
                         info = sprintf("n=%d | %s", n, p))
        }
    }
})

test_that("a bigWig's zoom levels carry the sums of their records", {
    # The running sum and sum-of-squares were written into a zoom record only
    # when the next record replaced it, so the last record of every zoom buffer
    # kept zeros. A mean read from a zoom level came back 0.
    skip_on_os("windows")
    skip_if_not_installed("rtracklayer")
    dir <- withr::local_tempdir()
    corpus <- bs_corpus()
    for (nm in c("same_pos", "one_record", "random")) {
        out <- file.path(dir, paste0(nm, ".bw"))
        BamScaleR::bam_coverage_bigwig(corpus[[nm]], out, threads = 1L)
        cov <- BamScaleR::bam_coverage(corpus[[nm]])
        bw <- rtracklayer::BigWigFile(out)
        si <- GenomeInfoDb::seqinfo(bw)
        for (chr in GenomeInfoDb::seqnames(si)) {
            len <- GenomeInfoDb::seqlengths(si)[[chr]]
            gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(1L, len))
            got <- rtracklayer::summary(bw, gr, size = 1L, type = "mean")[[1]]$score
            # A bigWig mean is the sum over the bases the file covers, divided
            # by how many they are -- the two numbers a zoom record holds.
            # Both came out of a zoom level whose sums the writer had left at
            # zero, so this read 0 however much coverage there was.
            v <- as.numeric(S4Vectors::runValue(cov[[chr]]))
            l <- as.numeric(S4Vectors::runLength(cov[[chr]]))
            keep <- v > 0
            want <- if (any(keep)) sum(v[keep] * l[keep]) / sum(l[keep]) else 0
            expect_equal(got, want, tolerance = 1e-5,
                         info = sprintf("%s | %s | mean", nm, chr))
        }
    }
})


# --- arguments the reader cannot honour ------------------------------------------------

test_that("a yieldSize is ignored with a warning, not silently", {
    # scanBam() and readGAlignments() return only that many records per call.
    # BamScaleR reads the file in one pass, so a yieldSize call that looked
    # like it had worked returned the whole file.
    corpus <- bs_corpus()
    bf <- Rsamtools::BamFile(corpus$two_blocks, yieldSize = 10L)
    expect_warning(got <- BamScaleR::bam_read(bf, what = "qname"),
                   "yieldSize")
    expect_identical(nrow(got), 2500L)
    bfl <- Rsamtools::BamFileList(corpus$two_blocks, yieldSize = 10L)
    expect_warning(BamScaleR::bam_read(bfl, what = "qname"), "yieldSize")
})

test_that("unsupported param fields warn and are ignored", {
    corpus <- bs_corpus()
    expect_warning(
        BamScaleR::bam_read(corpus$one_record,
                            param = Rsamtools::ScanBamParam(what = "qname",
                                                            simpleCigar = TRUE)),
        "simpleCigar")
    expect_warning(
        BamScaleR::bam_read(corpus$one_record,
                            param = Rsamtools::ScanBamParam(what = "qname",
                                                            reverseComplement = TRUE)),
        "reverseComplement")
})

test_that("arguments outside their range are refused before any record is read", {
    corpus <- bs_corpus()
    expect_error(BamScaleR::bam_read(corpus$one_record, what = "qname",
                                     auto_threads = 1L),
                 "auto_threads")
    expect_error(BamScaleR::bam_read(corpus$one_record, what = "qname",
                                     auto_threads = NA),
                 "auto_threads")
    expect_error(BamScaleR::fragment_sizes(corpus$paired, max_fragment = 0L),
                 "positive integer")
    # A histogram is allocated per thread before any record is read, so a large
    # max_fragment asks for its memory up front; the message names the figure.
    expect_error(
        BamScaleR::fragment_sizes(corpus$paired, max_fragment = 1e8,
                                  threads = 4L),
        "max_fragment")
    compact <- BamScaleR::bam_read(corpus$one_record, what = "seq",
                                   seqqual_mode = "compact", as = "data.frame")
    expect_error(
        BamScaleR::decode_compact_seq(compact$seq,
                                      factor(compact$seq_width)),
        "qwidth")
})


# --- the result carries nothing of the reader's own ---------------------------------------

test_that("no internal attribute reaches the result", {
    # The reader passes the header's names and lengths, the sentinel it uses
    # for an absent tag, and the file's path to the assembly step as attributes
    # of the raw frame. A request for every column took a shortcut that
    # returned the frame as it stood, so all four reached the caller -- the
    # path of the BAM among them.
    corpus <- bs_corpus()
    internal <- c("seqnames_header", "seqlengths_header", "tag_na_sentinel",
                  "bam_file")
    for (as in c("data.frame", "DataFrame")) {
        for (w in list(SUPPORTED_WHAT, c("qname", "flag"), "pos")) {
            got <- BamScaleR::bam_read(corpus$random, what = w, as = as)
            expect_identical(intersect(names(attributes(got)), internal),
                             character(0),
                             info = sprintf("%s | %s", as, paste(w, collapse = ",")))
        }
    }
})


# --- parallel dispatch keeps BiocParallel's error contract ---------------------

test_that("a BPPARAM resolving to one worker still goes through bplapply", {
    # `if (workers_target <= 1L) lapply(files, FUN)` short-circuited every param
    # that resolved to a single worker -- SerialParam(), MulticoreParam(1), and
    # anything auto_threads capped to one -- so BiocParallel's error contract was
    # silently dropped: bptry() returned nothing and one damaged file threw away
    # every other file's result. BPPARAM = NULL is the only documented serial
    # path and keeps lapply().
    skip_if_not_installed("BiocParallel")
    corpus <- bs_corpus()
    damaged <- bs_damaged()
    files <- c(corpus$two_blocks, damaged[["record_bad_refid"]], corpus$ops)
    names(files) <- basename(files)
    shape <- function(r) unname(vapply(r, function(z) class(z)[1L], character(1)))
    want <- c("data.frame", "remote_error", "data.frame")

    # SerialParam is one worker by definition and works on every platform, so
    # the defect this test exists for is checked everywhere.
    got <- BiocParallel::bptry(BamScaleR::bam_count(
        files, BPPARAM = BiocParallel::SerialParam(stop.on.error = FALSE)
    ))
    expect_identical(shape(got), want, info = "SerialParam")

    # MulticoreParam has no forking on Windows, where it degrades to a serial
    # param; the fork tests in test-bamscale.R skip there for the same reason.
    skip_on_os("windows")
    for (n in c(1L, 2L)) {
        got <- BiocParallel::bptry(BamScaleR::bam_count(
            files, BPPARAM = BiocParallel::MulticoreParam(n, stop.on.error = FALSE)
        ))
        expect_identical(shape(got), want, info = sprintf("MulticoreParam(%d)", n))
    }

    # The same holds when auto_threads is what collapses the worker count: the
    # plan may change, the failure semantics may not.
    got <- BiocParallel::bptry(BamScaleR::bam_count(
        files,
        BPPARAM = BiocParallel::MulticoreParam(2, stop.on.error = FALSE),
        threads = 1024L, auto_threads = TRUE
    ))
    expect_identical(shape(got), want, info = "auto_threads collapse")
})


# --- which_label matches the reference, in every output mode -------------------

test_that("which_label is a factor Rle for the alignment modes", {
    # The reader hands labels up as character, and the two alignment modes
    # emitted them unchanged, so identical() against readGAlignments() failed on
    # the column's class alone even though every label agreed.
    corpus <- bs_corpus()
    bam <- corpus$rsamtools_ex1
    ranges <- GenomicRanges::GRanges(
        "seq1", IRanges::IRanges(c(1L, 1200L), c(1000L, 2000L))
    )
    param <- Rsamtools::ScanBamParam(what = c("qname", "pos"), which = ranges)

    got <- BamScaleR::bam_read(bam, param = param, as = "GAlignments",
                               with.which_label = TRUE)
    ref <- GenomicAlignments::readGAlignments(bam, param = param,
                                              with.which_label = TRUE)
    expect_identical(got, ref)
    expect_s4_class(S4Vectors::mcols(got)$which_label, "Rle")
    expect_identical(levels(S4Vectors::runValue(S4Vectors::mcols(got)$which_label)),
                     c("seq1:1-1000", "seq1:1200-2000"))

    # A frame keeps the character column a data.frame can hold.
    df <- BamScaleR::bam_read(bam, param = param, as = "data.frame",
                              with.which_label = TRUE)
    expect_type(df$which_label, "character")
})

test_that("as = 'scanBam' returns which_label when it is asked for", {
    # All four other output modes added the column; the scanBam branch never
    # passed with.which_label on, so the column it had already read was dropped
    # before emission, with no warning.
    corpus <- bs_corpus()
    bam <- corpus$rsamtools_ex1
    ranges <- GenomicRanges::GRanges(
        "seq1", IRanges::IRanges(c(1L, 1200L), c(1000L, 2000L))
    )
    param <- Rsamtools::ScanBamParam(what = c("qname", "flag"), which = ranges)

    got <- BamScaleR::bam_read(bam, param = param, as = "scanBam",
                               with.which_label = TRUE)
    for (i in seq_along(got)) {
        expect_true("which_label" %in% names(got[[i]]),
                    info = sprintf("batch %d", i))
        expect_identical(unique(got[[i]]$which_label), names(got)[[i]],
                         info = sprintf("batch %d label", i))
    }
    # Without the flag the column stays out, as before.
    plain <- BamScaleR::bam_read(bam, param = param, as = "scanBam")
    expect_false("which_label" %in% names(plain[[1L]]))
})


# --- strandMode ----------------------------------------------------------------

test_that("strandMode reaches GAlignmentPairs and matches the reference", {
    # strandMode = 1L was hardcoded in the makeGAlignmentPairs() call and the
    # argument did not exist, so the other two conventions could only be had by
    # assigning strandMode() after the fact.
    corpus <- bs_corpus()
    param <- Rsamtools::ScanBamParam(what = "qname")
    for (sm in c(0L, 1L, 2L)) {
        got <- BamScaleR::bam_read(corpus$paired, param = param,
                                   as = "GAlignmentPairs", strandMode = sm)
        ref <- GenomicAlignments::readGAlignmentPairs(
            corpus$paired, param = param, strandMode = sm
        )
        expect_identical(got, ref, info = sprintf("strandMode = %d", sm))
        expect_identical(GenomicAlignments::strandMode(got), sm,
                         info = sprintf("strandMode() = %d", sm))
    }
    expect_error(
        BamScaleR::bam_read(corpus$paired, as = "GAlignmentPairs", strandMode = 3L),
        "must be 0, 1 or 2"
    )
})


# --- a flag filter that contradicts the output mode is an error ----------------

test_that("a flag the alignment mode cannot satisfy is an error, not an empty object", {
    # The unmapped-record exclusion the alignment modes require was applied
    # unconditionally and never reconciled against param$flag, so "your filter
    # asks for records this mode cannot hold" and "the file has none of those
    # reads" were indistinguishable: both gave a silent length-0 object, where
    # readGAlignments() aborts.
    corpus <- bs_corpus()
    cases <- list(
        list(as = "GAlignments",
             flag = Rsamtools::scanBamFlag(isUnmappedQuery = TRUE),
             bit = "isUnmappedQuery"),
        list(as = "GAlignmentPairs",
             flag = Rsamtools::scanBamFlag(isUnmappedQuery = TRUE),
             bit = "isUnmappedQuery"),
        list(as = "GAlignmentPairs",
             flag = Rsamtools::scanBamFlag(isPaired = FALSE),
             bit = "isPaired"),
        list(as = "GAlignmentPairs",
             flag = Rsamtools::scanBamFlag(hasUnmappedMate = TRUE),
             bit = "hasUnmappedMate")
    )
    reader <- list(GAlignments = GenomicAlignments::readGAlignments,
                   GAlignmentPairs = GenomicAlignments::readGAlignmentPairs)
    for (bam in c(corpus$unmapped, corpus$paired, corpus$random)) {
        for (case in cases) {
            param <- Rsamtools::ScanBamParam(what = c("qname", "flag"),
                                             flag = case$flag)
            lbl <- sprintf("%s | %s | %s", basename(bam), case$as, case$bit)
            expect_error(
                BamScaleR::bam_read(bam, param = param, as = case$as),
                case$bit, info = lbl
            )
            # The reference refuses the same request.
            expect_error(reader[[case$as]](bam, param = param), NULL, info = lbl)
        }
    }

    # The same flags are legitimate for every scan-shaped output, and still are.
    param <- Rsamtools::ScanBamParam(
        what = c("qname", "flag"),
        flag = Rsamtools::scanBamFlag(isUnmappedQuery = TRUE)
    )
    for (as in c("data.frame", "DataFrame", "scanBam")) {
        expect_silent(BamScaleR::bam_read(corpus$unmapped, param = param, as = as))
    }
})


# --- the compact decoders ------------------------------------------------------

test_that("decode_compact_seq rejects a width that overflows the byte count", {
    # (width + 1) / 2 is signed-integer overflow at width == INT_MAX: `needed`
    # came out negative, the length guard passed, a 2 GB string was allocated
    # and Rf_mkCharLen() failed about a minute later with an empty message,
    # where every neighbouring width errored at once.
    two <- list(as.raw(c(0x12, 0x48)))
    elapsed <- system.time(
        msg <- tryCatch(BamScaleR::decode_compact_seq(two, .Machine$integer.max),
                        error = conditionMessage)
    )[["elapsed"]]
    expect_true(nzchar(msg))
    expect_lt(elapsed, 5)
    expect_identical(
        msg,
        tryCatch(BamScaleR::decode_compact_seq(two, .Machine$integer.max - 1L),
                 error = conditionMessage)
    )
})

test_that("decode_compact_seq requires exactly the bytes the width calls for", {
    # A width smaller than the bytes stored returned a silent prefix -- the only
    # input in the whole surface that gave unflagged wrong-length output. A
    # frame whose `seq` and `seq_width` columns were paired up wrongly decoded
    # to truncated reads instead of failing.
    five <- list(as.raw(c(0x12, 0x48, 0x12, 0x48, 0x12)))   # 10 bases in 5 bytes
    expect_identical(BamScaleR::decode_compact_seq(five, 10L), "ACGTACGTAC")
    # An odd width packs into the same byte count, so 9 is still legitimate.
    expect_identical(BamScaleR::decode_compact_seq(five, 9L), "ACGTACGTA")
    expect_error(BamScaleR::decode_compact_seq(five, 4L), "exactly")
    expect_error(BamScaleR::decode_compact_seq(five, 11L), "exactly")

    # Every corpus file still round-trips: compact output always stores
    # ceiling(seq_width / 2) bytes, so the stricter check cannot reject it.
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        x <- BamScaleR::bam_read(corpus[[nm]], what = c("qwidth", "seq"),
                                 as = "data.frame", seqqual_mode = "compact")
        if (nrow(x) == 0L) next
        expect_identical(
            as.character(BamScaleR::decode_seqqual_compact(x)$seq),
            as.character(Rsamtools::scanBam(
                corpus[[nm]],
                param = Rsamtools::ScanBamParam(what = "seq"))[[1L]]$seq),
            info = nm
        )
    }
})

test_that("decode_compact_seq type-checks an element whatever its width", {
    # The zero-width shortcut returned "" and `continue`d before the RAWSXP
    # check, so validation depended on the width: a malformed list was only
    # partly diagnosed.
    expect_error(BamScaleR::decode_compact_seq(list(NULL), 0L), "raw")
    expect_error(BamScaleR::decode_compact_seq(list("x"), 0L), "raw")
    expect_error(BamScaleR::decode_compact_seq(list(1:9), 0L), "raw")
    expect_error(BamScaleR::decode_compact_seq(list("x", "y"), c(0L, 4L)), "raw")
    # A genuinely empty record still decodes to "".
    expect_identical(BamScaleR::decode_compact_seq(list(raw()), 0L), "")
})


# --- bam_coverage_bigwig arguments ---------------------------------------------

test_that("bigWig arguments reject NA and out-of-range values", {
    # n_zooms, compress_level, parallel and verbose reached C++ as plain ints
    # with no checks: NA_INTEGER is INT_MIN, and `INT_MIN != 0` is true, so NA
    # for either logical was taken as TRUE and an out-of-range level was
    # silently discarded -- while `threads`, in the same signature, already
    # refused NA.
    corpus <- bs_corpus()
    out <- tempfile(fileext = ".bw")
    expect_error(BamScaleR::bam_coverage_bigwig(corpus$random, out, n_zooms = NA),
                 "n_zooms")
    expect_error(BamScaleR::bam_coverage_bigwig(corpus$random, out, n_zooms = -1L),
                 "n_zooms")
    expect_error(BamScaleR::bam_coverage_bigwig(corpus$random, out, n_zooms = 65535L),
                 "n_zooms")
    for (bad in list(NA, NA_integer_, 42L, -2L, 10L)) {
        expect_error(
            BamScaleR::bam_coverage_bigwig(corpus$random, out, compress_level = bad),
            "compress_level",
            info = paste("compress_level =", format(bad))
        )
    }
    for (bad in list(NA, "yes", 1L)) {
        expect_error(
            BamScaleR::bam_coverage_bigwig(corpus$random, out, parallel = bad),
            "parallel", info = paste("parallel =", format(bad))
        )
        expect_error(
            BamScaleR::bam_coverage_bigwig(corpus$random, out, verbose = bad),
            "verbose", info = paste("verbose =", format(bad))
        )
    }
    # Legal values still work, and the file stays small at the cap.
    for (nz in c(0L, 1L, 10L, 1024L)) {
        o <- tempfile(fileext = ".bw")
        BamScaleR::bam_coverage_bigwig(corpus$random, o, n_zooms = nz)
        expect_lt(file.size(o), 100000)
    }
})

test_that("a bigWig written at any legal n_zooms imports back", {
    # rtracklayer's bigWig reader goes through the UCSC udc layer and is
    # unsupported on Windows, so the import half of the n_zooms check lives in
    # its own test; the argument validation above runs everywhere.
    skip_on_os("windows")
    skip_if_not_installed("rtracklayer")
    corpus <- bs_corpus()
    for (nz in c(0L, 1L, 10L, 1024L)) {
        o <- tempfile(fileext = ".bw")
        BamScaleR::bam_coverage_bigwig(corpus$random, o, n_zooms = nz)
        imported <- rtracklayer::import.bw(o)
        expect_s4_class(imported, "GRanges")
        expect_gt(length(imported), 0L)
    }
})

test_that("outfile may not be an index of an input BAM", {
    # The guard compared outfile against the input BAM paths only, so
    # paste0(bam, ".bai") for paste0(bam, ".bw") silently replaced a 208-byte
    # index with a bigWig: the BAM still read, every indexed query stopped
    # working.
    corpus <- bs_corpus()
    bam <- corpus$random
    bai <- paste0(bam, ".bai")
    skip_if_not(file.exists(bai))
    before <- file.size(bai)
    expect_error(BamScaleR::bam_coverage_bigwig(bam, bai), "index")
    expect_identical(file.size(bai), before)
    # The index still works.
    expect_silent(Rsamtools::scanBam(
        bam,
        param = Rsamtools::ScanBamParam(
            which = GenomicRanges::GRanges("rchr1", IRanges::IRanges(1L, 1000L)),
            what = "pos"
        )
    ))
    expect_error(BamScaleR::bam_coverage_bigwig(bam, bam), "input BAM")
})

test_that("bam_coverage_bigwig returns a character vector for any file count", {
    # Multi-file input returned a list of length-1 character vectors, so
    # file.exists() on the return value was an error for two files and fine for
    # one.
    corpus <- bs_corpus()
    one <- tempfile(fileext = ".bw")
    got <- BamScaleR::bam_coverage_bigwig(corpus$one_record, one)
    expect_type(got, "character")
    expect_true(all(file.exists(got)))

    outs <- replicate(3L, tempfile(fileext = ".bw"))
    got3 <- BamScaleR::bam_coverage_bigwig(
        c(corpus$one_record, corpus$ops, corpus$random), outfile = outs
    )
    expect_type(got3, "character")
    expect_length(got3, 3L)
    expect_true(all(file.exists(got3)))
    expect_identical(names(got3),
                     basename(c(corpus$one_record, corpus$ops, corpus$random)))
})


# --- what counts as a file argument --------------------------------------------

test_that("an empty file list is refused whatever container it came in", {
    # The character branch's length check had no counterpart in the
    # BamFileList branch, so the same "no files" input errored from one
    # container and returned a silent empty list from the other.
    expect_error(BamScaleR::bam_read(character(0)), "non-empty")
    expect_error(BamScaleR::bam_read(Rsamtools::BamFileList(character(0))),
                 "non-empty")
    expect_error(BamScaleR::bam_count(Rsamtools::BamFileList(character(0))),
                 "non-empty")
    expect_error(
        BamScaleR::bam_coverage_bigwig(Rsamtools::BamFileList(character(0)),
                                       outfile = character(0)),
        "non-empty"
    )
})

test_that("a partially named input keeps the names given and fills the rest", {
    # A character vector kept the empty name, leaving an element that could not
    # be reached by name; a BamFileList threw away every name as soon as one was
    # empty. One rule now: a name given is kept, a missing one becomes the
    # basename.
    corpus <- bs_corpus()
    a <- corpus$one_record
    b <- corpus$ops
    want <- c("one", basename(b))
    expect_identical(names(BamScaleR::bam_count(structure(c(a, b),
                                                          names = c("one", "")))),
                     want)
    expect_identical(names(BamScaleR::bam_count(Rsamtools::BamFileList(c(one = a, b)))),
                     want)
    # Fully named and fully unnamed are unchanged.
    expect_identical(names(BamScaleR::bam_count(structure(c(a, b),
                                                          names = c("one", "two")))),
                     c("one", "two"))
    expect_identical(names(BamScaleR::bam_count(c(a, b))), basename(c(a, b)))
})

test_that("a relative path is made absolute on this platform", {
    # "p:q.bam" is a legal relative filename on POSIX, and the drive-letter
    # branch of the regex classified it as absolute, so a worker with another
    # working directory was handed a path it could not open -- the very thing
    # the function exists to prevent.
    skip_on_os("windows")
    old <- setwd(tempdir())
    on.exit(setwd(old), add = TRUE)
    got <- BamScaleR:::.bamscale_abs_path(
        c("rel.bam", "p:q.bam", "1:2.bam", "\\back.bam", "./dot.bam", "/already.bam")
    )
    expect_true(all(startsWith(got, "/")), info = paste(got, collapse = " | "))
    expect_identical(got[[6L]], "/already.bam")
})


# --- documented departures, pinned so that a change of mind trips a test -------

test_that("GAlignmentPairs with `which` returns only pairs with both mates in range", {
    # Not a defect but the documented departure, pinned with numbers: this
    # reader filters records before pairing, where readGAlignmentPairs() opens
    # the file with asMates = TRUE, so htslib fetches the mate of every
    # selected record even when it falls outside the ranges, and assembles the
    # pairs one range at a time. Implementing mate rescue is what would make
    # these equal; this test then fails and ?bam_read must be updated with it.
    corpus <- bs_corpus()
    bam <- corpus$rsamtools_ex1
    one <- GenomicRanges::GRanges("seq1", IRanges::IRanges(1L, 1000L))
    param <- Rsamtools::ScanBamParam(what = "qname", which = one)

    got <- BamScaleR::bam_read(bam, param = param, as = "GAlignmentPairs")
    ref <- GenomicAlignments::readGAlignmentPairs(bam, param = param)
    expect_lt(length(got), length(ref))
    # Every pair this reader returns has both mates inside the range.
    expect_true(all(
        GenomicAlignments::start(GenomicAlignments::first(got)) <= 1000L &
        GenomicAlignments::start(GenomicAlignments::last(got)) <= 1000L
    ))
    # The reference's extra pairs are the rescued ones, reaching past the range.
    expect_true(any(
        GenomicAlignments::start(GenomicAlignments::last(ref)) > 1000L
    ))
    # Every pair this reader returns is also in the reference's set.
    key <- function(x) paste(
        as.character(GenomicAlignments::seqnames(GenomicAlignments::first(x))),
        GenomicAlignments::start(GenomicAlignments::first(x)),
        GenomicAlignments::start(GenomicAlignments::last(x))
    )
    expect_length(setdiff(key(got), key(ref)), 0L)

    # Without `which` the two agree exactly, which is what makes the `which`
    # path the only difference.
    expect_identical(
        length(BamScaleR::bam_read(bam, param = Rsamtools::ScanBamParam(what = "qname"),
                                   as = "GAlignmentPairs")),
        length(GenomicAlignments::readGAlignmentPairs(
            bam, param = Rsamtools::ScanBamParam(what = "qname")))
    )
})

test_that("a non-seekable input is refused with a message naming it", {
    # BamScaleR reads one file's BGZF blocks across threads, so it cannot take a
    # FIFO, where scanBam() streams it. The behaviour is deliberate; the test
    # pins that it fails cleanly and quickly rather than hanging.
    skip_on_os("windows")
    skip_if_not(nzchar(Sys.which("mkfifo")))
    corpus <- bs_corpus()
    fifo_path <- file.path(tempdir(), "bs-fifo.bam")
    on.exit(unlink(fifo_path), add = TRUE)
    unlink(fifo_path)
    if (system2("mkfifo", shQuote(fifo_path)) != 0L) skip("mkfifo failed")
    system2("sh", c("-c", shQuote(sprintf("cat %s > %s &",
                                          shQuote(corpus$ops),
                                          shQuote(fifo_path)))))
    on.exit(system2("sh", c("-c", shQuote(sprintf("cat %s > /dev/null &",
                                                  shQuote(fifo_path))))),
            add = TRUE)
    expect_error(BamScaleR::bam_read(fifo_path), regexp = basename(fifo_path))
})
