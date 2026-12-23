# Differential correctness against the standard readers.
#
# Every assertion in this file compares a BamScaleR result with the result of
# Rsamtools or GenomicAlignments on the same file with the same settings, using
# identical(). Almost nothing is asserted against a value written into the test,
# so a wrong answer fails whether or not anyone anticipated the way it is wrong.
# That is the point: the two defects this file was written for -- a BAM small
# enough to fit in one BGZF block returning no records, and a CIGAR above
# 65,535 operations returning a placeholder -- were both silent wrong answers
# that the expectation-based tests could not see.
#
# The corpus is built by helper-corpus.R and covers the format's corners: an
# empty BAM, a one-record BAM, records either side of the BGZF block boundary,
# CIGARs above the 16-bit operation field, every CIGAR operation code, unmapped
# records, records without SEQ, every MAPQ including 255, the flag
# combinations, pairs of every kind, alignments at and past a sequence's end,
# every tag type, read names at the format's limit, and randomised records from
# a fixed seed. The example BAMs shipped by ompBAM and Rsamtools are included as
# full-size real data.
#
# Where BamScaleR departs from Rsamtools by design, ?bam_read documents the
# departure and the test encodes the documented behaviour rather than papering
# over it; each such place says so.

# The four fields GAlignments keeps in its own slots. readGAlignments() returns
# every field of `what` as a metadata column, these four included, so a
# comparison must give both readers the same `what`: GA_CORE asks for four
# metadata columns, and only an empty `what` asks for none.
GA_CORE <- c("rname", "pos", "cigar", "strand")

# readGAlignments()' own default `what`.
GA_NONE <- character()

# Every remaining scanBam field that GAlignments carries as a metadata column.
# seq and qual are left out: they divert the read off the fast path, which the
# fast-versus-validating comparison needs to exercise.
GA_MCOLS <- setdiff(ALL_WHAT, c(GA_CORE, "seq", "qual"))

# More than one thread exercises the chunked read and the order-preserving
# merge; the result must not depend on either.
TEST_THREADS <- c(1L, 4L)


# --- comparison helpers -------------------------------------------------------
# expect_scanbam_fields() is in helper-corpus.R: test-regression-fixes.R uses it
# too.

# readGAlignments() asked for exactly the fields BamScaleR was asked for.
ref_galignments <- function(bam, what, ...) {
    suppressWarnings(GenomicAlignments::readGAlignments(
        bam, param = Rsamtools::ScanBamParam(what = what), ...))
}

# An order-independent description of a GAlignmentPairs object. ?bam_read
# records that pairs whose first mates start at the same position may come in a
# different order from readGAlignmentPairs(), so the pairs are compared as a
# set rather than as a sequence.
ga_pairs_desc <- function(x) {
    fm <- GenomicAlignments::first(x)
    lm <- GenomicAlignments::second(x)
    sort(paste(GenomicAlignments::seqnames(fm), BiocGenerics::start(fm),
               GenomicAlignments::cigar(fm), BiocGenerics::strand(fm),
               GenomicAlignments::seqnames(lm), BiocGenerics::start(lm),
               GenomicAlignments::cigar(lm), BiocGenerics::strand(lm)))
}


# --- the two defects this file was written for ---------------------------------

test_that("a BAM whose records fit in one BGZF block returns them all", {
    # ompBAM 1.16.0 decompressed such a BAM in full while reading the header and
    # then reported end of file, discarding every record. src/ompbam_patch.hpp
    # corrects it. The boundary is about 64 kB of uncompressed records, so the
    # one-record and 900-record files are below it and the 2500-record file is
    # above it.
    corpus <- bs_corpus()
    for (nm in c("one_record", "one_block", "two_blocks")) {
        bam <- corpus[[nm]]
        n_ref <- length(Rsamtools::scanBam(
            bam, param = Rsamtools::ScanBamParam(what = "pos"))[[1]]$pos)
        expect_gt(n_ref, 0L)
        for (th in TEST_THREADS) {
            got <- BamScaleR::bam_read(bam, what = "pos", threads = th)
            expect_identical(nrow(got), n_ref,
                             info = sprintf("%s | threads %d", nm, th))
        }
    }
})

test_that("a CIGAR above 65,535 operations is read from the CG tag", {
    # Such a CIGAR cannot be held in the record's 16-bit operation field. The
    # format stores a <l_seq>S<ref_len>N placeholder there and the real CIGAR in
    # a CG tag of type B,I. ompBAM 1.16.0 failed to recognise the placeholder
    # and returned it; bs_cigar() in src/bamscale.cpp resolves the tag.
    corpus <- bs_corpus()
    for (nm in c("long_cigar_only", "long_cigar")) {
        bam <- corpus[[nm]]
        ref <- Rsamtools::scanBam(
            bam, param = Rsamtools::ScanBamParam(what = "cigar"))[[1]]$cigar
        # The fixture really does contain a CIGAR past the field's range.
        n_ops <- lengths(regmatches(ref, gregexpr("[MIDNSHP=X]", ref)))
        expect_gt(max(n_ops), 65535L)
        for (th in TEST_THREADS) {
            got <- BamScaleR::bam_read(bam, what = "cigar", threads = th)
            expect_identical(got$cigar, ref,
                             info = sprintf("%s | threads %d", nm, th))
        }
        # The reference span follows the CIGAR, so GAlignments and coverage are
        # wrong in the same way when the CIGAR is.
        expect_identical(
            BamScaleR::bam_read(bam, what = GA_CORE, as = "GAlignments"),
            ref_galignments(bam, GA_CORE),
            info = nm
        )
        expect_identical(
            BamScaleR::bam_coverage(bam),
            bs_reference_coverage(bam),
            info = nm
        )
    }
})

test_that("a CIGAR that only looks like the placeholder is left alone", {
    # <l_seq>S<n>N with no CG tag is an ordinary CIGAR: a record soft-clipped
    # over its whole length. htslib leaves it as it stands, and so must this
    # package -- resolving a tag that is not there would return an empty CIGAR.
    bam <- bs_corpus()$placeholder_no_cg
    ref <- Rsamtools::scanBam(
        bam, param = Rsamtools::ScanBamParam(what = "cigar"))[[1]]$cigar
    expect_true(any(grepl("^[0-9]+S[0-9]+N$", ref)))
    for (th in TEST_THREADS) {
        expect_identical(
            BamScaleR::bam_read(bam, what = "cigar", threads = th)$cigar, ref,
            info = sprintf("threads %d", th))
    }
})

test_that("the CG tag is not reported once its CIGAR has been taken from it", {
    # htslib moves the CIGAR out of the tag and deletes the tag, so scanBam()
    # reports no CG value for such a record.
    bam <- bs_corpus()$long_cigar
    expect_scanbam_fields(bam, what = c("qname", "cigar"), tag = c("CG", "NM"),
                          label = "long_cigar CG tag")
})


# --- fields, against scanBam ----------------------------------------------------

test_that("every scanBam field is identical for every BAM in the corpus", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        for (th in TEST_THREADS) {
            expect_scanbam_fields(corpus[[nm]], threads = th, label = nm)
        }
    }
})

test_that("tags of every BAM type are identical to scanBam", {
    corpus <- bs_corpus()
    # XH is left out: ?bam_read records that a tag of type H is reported as NA,
    # because ompBAM offers no accessor for its bytes. The test below checks the
    # part that matters, which is that an H tag costs a record no other tag.
    tags <- c("XA", "NM", "XN", "XC", "XS", "XU", "XL", "XM", "XF", "XZ",
              "ZZ")  # ZZ is carried by no record: scanBam reports NULL
    for (nm in c("tags", "random", "rsamtools_ex1")) {
        for (th in TEST_THREADS) {
            expect_scanbam_fields(corpus[[nm]], what = c("qname", "pos"),
                                  tag = tags, threads = th,
                                  label = sprintf("%s tags", nm))
        }
    }
})

test_that("B array tags hold the values written in the record", {
    # ?bam_read records that a tag of type B is returned as one comma-separated
    # character value per record, where scanBam returns a list of vectors.
    #
    # The reference here is the record itself rather than scanBam, because
    # Rsamtools 2.28.0 applies the wrong sign to three of the seven element
    # types: it reads B:c (signed 8-bit) as unsigned, giving 255 for -1, and
    # B:S and B:I (unsigned) as signed, giving -5536 for 60000 and
    # -294967296 for 4000000000. The values asserted below are the ones the
    # corpus wrote, so the test states what is in the file.
    bam <- bs_corpus()$tags
    expected <- c(BC = "-1,2,-3",                  # B:c  signed 8-bit
                  BD = "1,2,250",                  # B:C  unsigned 8-bit
                  BE = "-300,300",                 # B:s  signed 16-bit
                  BF = "1,60000",                  # B:S  unsigned 16-bit
                  BG = "-100000,100000",           # B:i  signed 32-bit
                  BH = "1,4000000000",             # B:I  unsigned 32-bit
                  BI = "1.5,-2.5")                 # B:f  float
    got <- BamScaleR::bam_read(bam, what = "qname", tag = names(expected),
                               as = "DataFrame")
    for (tg in names(expected)) {
        expect_identical(as.character(got[[tg]])[1], expected[[tg]], info = tg)
        # Only the first record carries them.
        expect_true(all(is.na(as.character(got[[tg]])[-1])), info = tg)
    }
    # For the four types Rsamtools reads with the right sign, its values must be
    # the same values -- compared as values, since the shapes differ by design.
    ok_types <- c("BD", "BE", "BG", "BI")
    ref <- Rsamtools::scanBam(
        bam,
        param = Rsamtools::ScanBamParam(what = "qname", tag = ok_types))[[1]]$tag
    for (tg in ok_types) {
        flat <- vapply(ref[[tg]], function(v) {
            if (is.null(v)) NA_character_ else paste(v, collapse = ",")
        }, character(1))
        expect_identical(as.character(got[[tg]]), unname(flat),
                         info = sprintf("%s | values against scanBam", tg))
    }
})

test_that("a tag of type H costs the record no other tag", {
    # ompBAM 1.16.0 abandoned a record's tag index on reaching a type it did not
    # know, so one H tag made every tag at or after it report absent -- all of
    # them when the H tag came first. src/ompbam_patch.hpp corrects it.
    dir <- withr::local_tempdir()
    others <- c("NM", "XZ", "XF")
    for (pos in c("first", "middle", "last")) {
        h <- "XH:H:1AE301"
        rest <- c("NM:i:7", "XZ:Z:after", "XF:f:1.5")
        tags <- switch(pos,
                       first = c(h, rest),
                       middle = append(rest, h, after = 1L),
                       last = c(rest, h))
        bam <- bs_write_bam(dir, paste0("htag_", pos),
                            c(bs_rec("t1", pos = 100L, tags = tags),
                              bs_rec("t2", pos = 200L)))
        expect_scanbam_fields(bam, what = c("qname", "pos"), tag = others,
                              label = sprintf("H tag %s", pos))
    }
})

test_that("the DataFrame and data.frame modes carry the same columns as scanBam", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        ref <- Rsamtools::scanBam(
            corpus[[nm]],
            param = Rsamtools::ScanBamParam(what = ALL_WHAT))[[1]]
        for (as in c("DataFrame", "data.frame")) {
            got <- BamScaleR::bam_read(corpus[[nm]], what = ALL_WHAT, as = as)
            for (fl in ALL_WHAT) {
                expect_identical(got[[fl]], ref[[fl]],
                                 info = sprintf("%s | %s | field %s", nm, as, fl))
            }
        }
    }
})

test_that("the flag and mapping-quality filters select the same records", {
    corpus <- bs_corpus()
    params <- list(
        minus = Rsamtools::ScanBamParam(
            what = ALL_WHAT,
            flag = Rsamtools::scanBamFlag(isMinusStrand = TRUE)),
        primary_mapq30 = Rsamtools::ScanBamParam(
            what = ALL_WHAT,
            flag = Rsamtools::scanBamFlag(isSecondaryAlignment = FALSE,
                                          isSupplementaryAlignment = FALSE),
            mapqFilter = 30L),
        mapped_pairs = Rsamtools::ScanBamParam(
            what = ALL_WHAT,
            flag = Rsamtools::scanBamFlag(isPaired = TRUE,
                                          isUnmappedQuery = FALSE,
                                          hasUnmappedMate = FALSE)),
        no_duplicates = Rsamtools::ScanBamParam(
            what = ALL_WHAT,
            flag = Rsamtools::scanBamFlag(isDuplicate = FALSE))
    )
    for (nm in names(corpus)) {
        for (pn in names(params)) {
            for (th in TEST_THREADS) {
                expect_scanbam_fields(corpus[[nm]], param = params[[pn]],
                                      threads = th,
                                      label = sprintf("%s | %s", nm, pn))
            }
        }
    }
})

test_that("a single which range selects exactly the records scanBam selects", {
    # One range leaves no ambiguity: every record it keeps belongs to it alone,
    # so the result must be identical to scanBam's.
    corpus <- bs_corpus()
    cases <- list(
        list(nm = "two_blocks",   gr = GenomicRanges::GRanges(
            "chr1", IRanges::IRanges(400L, 1200L))),
        list(nm = "spliced",      gr = GenomicRanges::GRanges(
            "chr1", IRanges::IRanges(1L, 5000L))),
        list(nm = "same_pos",     gr = GenomicRanges::GRanges(
            "chr1", IRanges::IRanges(500L, 509L))),
        list(nm = "boundaries",   gr = GenomicRanges::GRanges(
            "small", IRanges::IRanges(95L, 100L))),
        list(nm = "multi_contig", gr = GenomicRanges::GRanges(
            "chrC", IRanges::IRanges(1L, 1000L))),
        list(nm = "long_cigar",   gr = GenomicRanges::GRanges(
            "chr1", IRanges::IRanges(1L, 100L))),
        list(nm = "random",       gr = GenomicRanges::GRanges(
            "rchr2", IRanges::IRanges(1L, 15000L)))
    )
    for (cs in cases) {
        param <- Rsamtools::ScanBamParam(
            what = setdiff(ALL_WHAT, c("seq", "qual")), which = cs$gr)
        for (th in TEST_THREADS) {
            expect_scanbam_fields(corpus[[cs$nm]], param = param, threads = th,
                                  label = sprintf("%s | one which range", cs$nm))
        }
    }
})

test_that("several which ranges return each record once, in file order", {
    # ?bam_read records the difference from scanBam here: a record overlapping
    # more than one range is returned once, labelled with the first range it
    # overlaps, and records come in file order rather than grouped by range. The
    # set of records must still be the set scanBam returns, each exactly once --
    # a record spanning two ranges is the case that made a stricter comparison
    # of batch against batch fail.
    corpus <- bs_corpus()
    cases <- list(
        spliced = GenomicRanges::GRanges(
            "chr1", IRanges::IRanges(c(90L, 2000L), c(400L, 2500L))),
        two_blocks = GenomicRanges::GRanges(
            "chr1", IRanges::IRanges(c(1L, 1000L), c(500L, 1500L))),
        multi_contig = GenomicRanges::GRanges(
            c("chrA", "chrC"), IRanges::IRanges(c(1L, 1L), c(500L, 500L))),
        random = GenomicRanges::GRanges(
            c("rchr1", "rchr2"), IRanges::IRanges(c(1L, 1L), c(10000L, 10000L)))
    )
    key <- function(b) paste(b$qname, b$pos, b$cigar, b$flag)
    for (nm in names(cases)) {
        param <- Rsamtools::ScanBamParam(
            what = c("qname", "flag", "pos", "cigar"), which = cases[[nm]])
        ref <- Rsamtools::scanBam(corpus[[nm]], param = param)
        got <- BamScaleR::bam_read(corpus[[nm]], param = param, as = "scanBam")
        expect_identical(names(got), names(ref), info = nm)
        got_keys <- unlist(lapply(got, key), use.names = FALSE)
        ref_keys <- unlist(lapply(ref, key), use.names = FALSE)
        expect_identical(sort(got_keys), sort(unique(ref_keys)),
                         info = sprintf("%s | same records as scanBam", nm))
        expect_identical(anyDuplicated(got_keys), 0L,
                         info = sprintf("%s | each record once", nm))
        # File order within the result, which is the order a plain read gives.
        plain <- BamScaleR::bam_read(
            corpus[[nm]], what = c("qname", "flag", "pos", "cigar"),
            as = "scanBam")[[1]]
        expect_identical(got_keys, key(plain)[key(plain) %in% got_keys],
                         info = sprintf("%s | file order", nm))
    }
})

# --- GAlignments and GAlignmentPairs ---------------------------------------------

test_that("GAlignments output is identical to readGAlignments for every BAM", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        bam <- corpus[[nm]]
        # No `what`: the slots alone, which is readGAlignments()' default.
        expect_identical(
            BamScaleR::bam_read(bam, what = GA_NONE, as = "GAlignments"),
            suppressWarnings(GenomicAlignments::readGAlignments(bam)),
            info = sprintf("%s | no metadata columns", nm))
        # The four slot fields are also metadata columns when `what` names
        # them, as readGAlignments() returns them; BamScaleR dropped them.
        expect_identical(
            BamScaleR::bam_read(bam, what = GA_CORE, as = "GAlignments"),
            ref_galignments(bam, GA_CORE),
            info = sprintf("%s | slot fields as metadata columns", nm))
        # Every field that becomes a metadata column, not a subset: mpos and
        # isize were read without their NA conventions in the fast path while
        # a four-field subset passed.
        expect_identical(
            BamScaleR::bam_read(bam, what = GA_MCOLS, as = "GAlignments"),
            ref_galignments(bam, GA_MCOLS),
            info = sprintf("%s | metadata columns", nm))
        # Every field at once, in scanBamWhat() order and reversed: the
        # metadata columns must come in the order they were asked for.
        for (w in list(GA_MCOLS, rev(GA_MCOLS), c(GA_CORE, GA_MCOLS),
                       rev(c(GA_CORE, GA_MCOLS)))) {
            expect_identical(
                BamScaleR::bam_read(bam, what = w, as = "GAlignments"),
                ref_galignments(bam, w),
                info = sprintf("%s | what = %s", nm, paste(w, collapse = ",")))
        }
        expect_identical(
            BamScaleR::bam_read(bam, what = GA_CORE, as = "GAlignments",
                                use.names = TRUE),
            ref_galignments(bam, GA_CORE, use.names = TRUE),
            info = sprintf("%s | use.names", nm))
    }
})

test_that("the GAlignments fast path and the validating path agree", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        for (fields in list(GA_CORE, GA_MCOLS)) {
            fast <- suppressWarnings(
                BamScaleR::bam_read(corpus[[nm]], what = fields, as = "GAlignments"))
            slow <- withr::with_options(
                list(BamScaleR.ga_fastpath = FALSE),
                suppressWarnings(BamScaleR::bam_read(corpus[[nm]], what = fields,
                                                     as = "GAlignments")))
            expect_identical(fast, slow,
                             info = sprintf("%s | %s", nm,
                                            paste(fields, collapse = ",")))
        }
    }
})

test_that("compact seq and qual decode to what scanBam reports", {
    # The compact `seq` column is BAM's packed nibble array, so decoding it
    # needs the number of bases the record stores. That is not the `qwidth`
    # field, which is the CIGAR's query span: it is NA for an unmapped record
    # and non-zero for a record whose SEQ is "*". bam_read() therefore carries
    # the stored width on the column, and the decoder uses it.
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        bam <- corpus[[nm]]
        ref <- Rsamtools::scanBam(
            bam, param = Rsamtools::ScanBamParam(what = c("seq", "qual")))[[1]]
        for (md in c("data.frame", "DataFrame")) {
            raw <- BamScaleR::bam_read(bam, what = c("qwidth", "seq", "qual"),
                                       as = md, seqqual_mode = "compact")
            expect_true("seq_width" %in% colnames(raw),
                        info = sprintf("%s | %s | seq_width column", nm, md))
            got <- BamScaleR::decode_seqqual_compact(raw)
            expect_identical(as.character(got$seq), as.character(ref$seq),
                             info = sprintf("%s | %s | seq", nm, md))
            # The width must survive the frame operations users perform: an
            # attribute did not, which silently returned NA for unmapped reads.
            if (nrow(raw) > 0L) {
                for (idx in list(seq_len(nrow(raw)), rev(seq_len(nrow(raw))),
                                 seq_len(nrow(raw))[c(TRUE, FALSE)])) {
                    sub <- BamScaleR::decode_seqqual_compact(raw[idx, ])
                    expect_identical(as.character(sub$seq),
                                     as.character(ref$seq)[idx],
                                     info = sprintf("%s | %s | subset seq", nm, md))
                }
            }
            # decode_compact_qual() reports a missing quality as "*", where
            # scanBam() returns a run of 0xFF bytes; compare the rest.
            got_qual <- as.character(got$qual)
            ref_qual <- as.character(ref$qual)
            keep <- got_qual != "*"
            expect_identical(got_qual[keep], ref_qual[keep],
                             info = sprintf("%s | %s | qual", nm, md))
        }
    }
})

test_that("compact seq decodes an unmapped record and a record without SEQ", {
    # Named regression: with the stored width taken from `qwidth`, an unmapped
    # record decoded to NA however many bases it stored, and a record whose SEQ
    # is "*" raised "Compact `seq` entry is shorter than required by `qwidth`".
    corpus <- bs_corpus()
    for (nm in c("unmapped", "no_seq")) {
        bam <- corpus[[nm]]
        x <- BamScaleR::bam_read(bam, what = c("qwidth", "seq"),
                                 as = "data.frame", seqqual_mode = "compact")
        expect_true("seq_width" %in% names(x),
                    info = sprintf("%s | seq_width column present", nm))
        expect_identical(
            as.character(BamScaleR::decode_seqqual_compact(x)$seq),
            as.character(Rsamtools::scanBam(
                bam, param = Rsamtools::ScanBamParam(what = "seq"))[[1]]$seq),
            info = sprintf("%s | decoded seq", nm))
    }
})

test_that("GAlignmentPairs holds the same pairs as readGAlignmentPairs", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        ref <- suppressWarnings(GenomicAlignments::readGAlignmentPairs(
            corpus[[nm]], param = Rsamtools::ScanBamParam(what = GA_CORE)))
        got <- suppressWarnings(
            BamScaleR::bam_read(corpus[[nm]], what = GA_CORE,
                                as = "GAlignmentPairs"))
        expect_identical(ga_pairs_desc(got), ga_pairs_desc(ref), info = nm)
    }
})


# --- summaries --------------------------------------------------------------------

test_that("bam_coverage is identical to coverage(readGAlignments)", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        ref <- bs_reference_coverage(corpus[[nm]])
        for (th in TEST_THREADS) {
            expect_identical(BamScaleR::bam_coverage(corpus[[nm]], threads = th),
                             ref, info = sprintf("%s | threads %d", nm, th))
        }
    }
})

test_that("bam_count agrees with scanBam, with unmapped records under *", {
    # ?bam_count documents the "*" row: every unmapped record is counted there
    # rather than under the reference it may be placed on.
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        ref <- Rsamtools::scanBam(
            corpus[[nm]],
            param = Rsamtools::ScanBamParam(what = c("flag", "rname")))[[1]]
        got <- BamScaleR::bam_count(corpus[[nm]])
        grp <- ifelse(bitwAnd(ref$flag, 4L) != 0L, "*", as.character(ref$rname))
        tab <- table(factor(grp, levels = as.character(got$seqname)))
        expect_identical(as.integer(got$count), as.integer(tab), info = nm)
        expect_identical(sum(got$count), as.numeric(length(ref$flag)),
                         info = sprintf("%s | total", nm))
    }
})

test_that("fragment_sizes is identical to table(abs(scanBam isize))", {
    # scanBam reports isize as NA when the record or its mate is unmapped, and
    # table() drops NA; fragment_sizes(drop_mate_unmapped = TRUE) leaves out the
    # same records.
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        iz <- Rsamtools::scanBam(
            corpus[[nm]],
            param = Rsamtools::ScanBamParam(what = "isize"))[[1]]$isize
        tab <- table(abs(iz[!is.na(iz)]))
        for (th in TEST_THREADS) {
            got <- BamScaleR::fragment_sizes(corpus[[nm]], threads = th)
            expect_identical(as.integer(got$fragment_size),
                             as.integer(names(tab)),
                             info = sprintf("%s | sizes | threads %d", nm, th))
            expect_identical(as.integer(got$count), as.integer(tab),
                             info = sprintf("%s | counts | threads %d", nm, th))
        }
    }
})

test_that("mapq_dist is identical to table(scanBam mapq)", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        mq <- Rsamtools::scanBam(
            corpus[[nm]],
            param = Rsamtools::ScanBamParam(what = "mapq"))[[1]]$mapq
        tab <- table(mq[!is.na(mq)])
        for (th in TEST_THREADS) {
            got <- BamScaleR::mapq_dist(corpus[[nm]], threads = th)
            expect_identical(as.integer(got$mapq), as.integer(names(tab)),
                             info = sprintf("%s | mapq | threads %d", nm, th))
            expect_identical(as.integer(got$count), as.integer(tab),
                             info = sprintf("%s | counts | threads %d", nm, th))
        }
    }
})


# --- the result must not depend on the number of threads ---------------------------

test_that("reading is invariant to the number of threads", {
    corpus <- bs_corpus()
    for (nm in names(corpus)) {
        one <- BamScaleR::bam_read(corpus[[nm]], what = ALL_WHAT, threads = 1L)
        for (th in c(2L, 3L, 8L)) {
            expect_identical(
                BamScaleR::bam_read(corpus[[nm]], what = ALL_WHAT, threads = th),
                one, info = sprintf("%s | threads %d", nm, th))
        }
    }
})


# --- randomised records -------------------------------------------------------------

test_that("randomised records match scanBam, over several seeds", {
    # The corpus carries one seeded random BAM; these are further draws. A
    # failure names the seed, so it can be reproduced with bs_random_records().
    # Set BAMSCALER_FUZZ_SEEDS to run more.
    n_extra <- suppressWarnings(
        as.integer(Sys.getenv("BAMSCALER_FUZZ_SEEDS", "2")))
    if (is.na(n_extra) || n_extra < 1L) n_extra <- 2L
    dir <- withr::local_tempdir()
    for (k in seq_len(n_extra)) {
        seed <- 20261223L + k
        bam <- bs_write_bam(dir, sprintf("fuzz%d", k),
                            bs_random_records(800L, seed = seed),
                            sq = c(rchr1 = 50000L, rchr2 = 30000L))
        expect_scanbam_fields(bam, threads = 4L,
                              label = sprintf("random seed %d", seed))
        expect_identical(
            BamScaleR::bam_read(bam, what = GA_CORE, as = "GAlignments"),
            ref_galignments(bam, GA_CORE),
            info = sprintf("random seed %d | GAlignments", seed))
        expect_identical(
            BamScaleR::bam_coverage(bam), bs_reference_coverage(bam),
            info = sprintf("random seed %d | coverage", seed))
    }
})
