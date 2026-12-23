.bamscale_default_what <- c("qname", "flag", "rname", "pos", "mapq", "cigar")
.bamscale_supported_what <- c(
    "qname", "flag", "rname", "strand", "pos", "qwidth", "mapq", "cigar",
    "mrnm", "mpos", "isize", "seq", "qual"
)
.bamscale_tag_na_sentinel <- "__BAMSCALE_TAG_NA__"

# Fields of Rsamtools::scanBamWhat() that BamScaleR does not return. They are
# dropped with a warning rather than rejected, so that
# `ScanBamParam(what = scanBamWhat())` -- the whole set, which is what a caller
# writes to ask for everything -- is accepted instead of failing outright.
.bamscale_unsupported_what <- c("groupid", "mate_status")

# scanBam() returns the fields it was asked for in scanBamWhat() order however
# they were listed, so a caller may read them by position. Our own order must
# match in the scan-shaped outputs; see .bamscale_canonical_what().
.bamscale_canonical_what_order <- c(
    "qname", "flag", "rname", "strand", "pos", "qwidth", "mapq", "cigar",
    "mrnm", "mpos", "isize", "seq", "qual"
)

# Put `what` fields into the order scanBam() reports them in, keeping anything
# unrecognised (there is none by the time this is called) at the end.
.bamscale_canonical_what <- function(what) {
    known <- intersect(.bamscale_canonical_what_order, what)
    c(known, setdiff(what, known))
}

# SAM tag names are exactly two characters (SAM v1 section 1.5), and
# Rsamtools::ScanBamParam() refuses anything else outright. A name of any other
# length can match no tag, so it came back as a column of NA that looked like a
# tag the file does not carry. It also kept a name that collides with a `what`
# field from reaching the frame, where it replaced that field's values with NA:
# `tag = "flag"` returned an all-NA flag column. No `what` field is two
# characters long, so this one rule settles both.
.bamscale_check_tags <- function(tag) {
    bad <- tag[nchar(tag) != 2L]
    if (length(bad) > 0L) {
        stop(
            "`tag` entries must be two characters, as SAM requires: ",
            paste0("`", bad, "`", collapse = ", "),
            call. = FALSE
        )
    }
    invisible(NULL)
}

.bamscale_field_bits <- c(
    qname = bitwShiftL(1L, 0L),
    flag = bitwShiftL(1L, 1L),
    rname = bitwShiftL(1L, 2L),
    strand = bitwShiftL(1L, 3L),
    pos = bitwShiftL(1L, 4L),
    qwidth = bitwShiftL(1L, 5L),
    mapq = bitwShiftL(1L, 6L),
    cigar = bitwShiftL(1L, 7L),
    mrnm = bitwShiftL(1L, 8L),
    mpos = bitwShiftL(1L, 9L),
    isize = bitwShiftL(1L, 10L),
    seq = bitwShiftL(1L, 11L),
    qual = bitwShiftL(1L, 12L)
)

.bamscale_example_bam <- function(which = "Unsorted") {
    ompBAM::example_BAM(which)
}


#' Fast BAM reading with Bioconductor-compatible arguments
#'
#' `bam_read()` is a multithreaded sequential BAM reader built on top of
#' `ompBAM`. The interface is designed to be familiar to users of
#' `Rsamtools::scanBam()`, `GenomicAlignments::readGAlignments()`, and
#' `GenomicAlignments::readGAlignmentPairs()`.
#'
#' @param file A BAM input. Supported values are:
#' - a single BAM path (`character(1)`) or multiple BAM paths,
#' - a `Rsamtools::BamFile`,
#' - a `Rsamtools::BamFileList`.
#' @param param Optional `Rsamtools::ScanBamParam` (or a compatible list for
#'   lightweight use). The following fields are honored:
#'   `mapqFilter`, `flag`, `which`, `what`, and `tag`. `tagFilter`,
#'   `simpleCigar` and `reverseComplement` are not supported; setting them
#'   gives a warning and they are ignored.
#' @param what Character vector of fields to return, similar to
#'   `scanBam(what=...)`. Supported fields are
#'   `qname`, `flag`, `rname`, `strand`, `pos`, `qwidth`, `mapq`, `cigar`,
#'   `mrnm`, `mpos`, `isize`, `seq`, `qual`. The two remaining fields of
#'   `Rsamtools::scanBamWhat()`, `groupid` and `mate_status`, are products of
#'   `Rsamtools`' own mate pairing rather than of the records; asking for
#'   either gives a warning and it is dropped. With neither `what` nor
#'   `param$what` given, the default is
#'   `c("qname", "flag", "rname", "pos", "mapq", "cigar")`, where
#'   `scanBam()`'s default is all thirteen fields; `seq` and `qual` in
#'   particular cost far more to return than the rest, so they are asked for
#'   rather than assumed. Pass `Rsamtools::scanBamWhat()` for the full set. An
#'   explicitly empty `what` with no `tag` is most likely a mistake, so it
#'   warns and those same defaults are read, where `scanBam()` warns and
#'   returns nothing; omitting `what` asks for them and says nothing.
#' @param tag Character vector of 2-letter tag names to extract. A name of any
#'   other length is an error, as it is in `Rsamtools::ScanBamParam()`.
#' @param as Output format:
#' - `"DataFrame"`: returns `S4Vectors::DataFrame` (default),
#' - `"data.frame"`: returns base `data.frame`,
#' - `"GAlignments"`: returns `GenomicAlignments::GAlignments`,
#' - `"GAlignmentPairs"`: returns `GenomicAlignments::GAlignmentPairs`,
#' - `"scanBam"`: returns a `scanBam()`-shaped list-of-lists.
#' @param seqqual_mode Controls representation of `seq`/`qual` when those
#'   fields are requested:
#' - `"compatible"` (default): return `seq` and `qual` as
#'   `Biostrings::DNAStringSet` and `Biostrings::PhredQuality` objects,
#'   identical to those from `Rsamtools::scanBam()`. These are best held in a
#'   `DataFrame` (`as = "DataFrame"`); a base `data.frame` can carry them but
#'   cannot print them,
#' - `"compact"`: return lower-level raw list-columns for faster/lower-overhead
#'   extraction. In compact mode, `seq` is returned as one `raw` vector per read
#'   containing BAM-native packed sequence bytes (two bases per byte), and
#'   `qual` is returned as one `raw` vector per read containing per-base Phred
#'   bytes. These are not plain character strings, and `qual` values of `255`
#'   correspond to missing quality values. When `seq` is requested, the result
#'   gains a `seq_width` column holding the number of bases each record stores,
#'   which `decode_compact_seq()` and `decode_seqqual_compact()` need in order
#'   to decode the packed bytes back to base letters. It is a column rather
#'   than an attribute so that it survives subsetting and binding. The `qwidth`
#'   field is not that number: it is the query span of the CIGAR, which is `NA`
#'   for an unmapped record and non-zero for a record whose `SEQ` is `"*"`.
#'   This mode is currently supported for `as = "data.frame"` or
#'   `as = "DataFrame"`.
#' @param threads Requested number of OpenMP threads used for
#'   reading/decompression. May be capped when `auto_threads = TRUE`. Values
#'   above 1 require a build with OpenMP (see the Installation section of
#'   `vignette("BamScaleR-intro")`); without it a warning is issued once per
#'   session and each file is read on one thread.
#' @param BPPARAM `BiocParallel` parameter used when `file` contains
#'   more than one BAM. Defaults to `BiocParallel::bpparam()`. Set to `NULL`
#'   to force serial file processing. The object is used as supplied and is
#'   never modified, so it can be reused afterwards; an already-started
#'   cluster stays running with its configured number of workers.
#' @param auto_threads Logical; when `TRUE` and `BPPARAM` has multiple workers,
#'   BamScaleR adaptively avoids oversubscription by preserving higher
#'   per-file OpenMP thread counts when possible and reducing the number of
#'   concurrently active file workers before shrinking per-file threads.
#' @param use.names Passed to alignment object conversion. When `TRUE`, read names
#'   (`qname`) are used as object names (they are read for this even when
#'   `what` does not include `"qname"`).
#' @param with.which_label Logical; if `TRUE` and `param` includes `which`,
#'   an extra `which_label` column is returned, naming the range each record
#'   was selected by. For `as = "GAlignments"` and `as = "GAlignmentPairs"` it
#'   is a factor `Rle` whose levels are every range label in range order, as
#'   `readGAlignments()` returns it; the frame-shaped outputs carry a character
#'   column, which is what a `data.frame` holds. It is ignored, without a
#'   warning, when `param` has no `which`, matching this function's own
#'   documented wording; `readGAlignments()` warns that it is ignored and then
#'   fails anyway, which is a defect in `GenomicAlignments:::.bindExtraData`
#'   rather than a difference worth copying.
#' @param include_unmapped Logical; whether unmapped records are retained
#'   (subject to `param$flag` constraints).
#' @param strandMode Integer 0, 1 or 2, used only for
#'   `as = "GAlignmentPairs"`, with the meaning
#'   `GenomicAlignments::readGAlignmentPairs()` gives it: which mate's strand
#'   is taken as the pair's. Any other value is an error.
#'
#' @return
#' If `file` is length 1: one object in the format specified by `as`, and not
#' a list of one, including when it is a length-1 `Rsamtools::BamFileList`;
#' `Rsamtools::scanBam()` returns a list in that case. Wrap the result
#' yourself where code downstream expects one element per file.
#' If `file` has length > 1 (or is a `BamFileList` of more than one file): a
#' named list of outputs, one per BAM file.
#'
#' @details
#' `bam_read()` is intentionally column-compatible with common BAM fields used by
#' Bioconductor workflows and can be used in place of `Rsamtools::scanBam()`
#' for the supported fields and settings; the differences are listed below.
#'
#' Parallelism model:
#' - `BPPARAM` parallelizes across files (one file per BiocParallel worker).
#' - `threads` parallelizes within each file via OpenMP.
#' - Effective total concurrency is approximately
#'   `min(length(file), BiocParallel::bpnworkers(BPPARAM)) * threads`.
#' - If `auto_threads = TRUE` and `BPPARAM` has multiple workers, BamScaleR
#'   first limits the number of concurrently active workers to preserve the
#'   requested per-file thread count within the detected core budget, then
#'   caps per-file OpenMP threads only if a single file would still
#'   oversubscribe the machine. `BPPARAM` itself is never changed. A
#'   `MulticoreParam` that is not running is replaced by a copy with fewer
#'   workers; a `SnowParam` that is not running is started with only the
#'   workers needed (also when there are fewer files than workers) and
#'   stopped again afterwards. For a running cluster, or another kind of
#'   `BPPARAM`, the files are grouped into that many `bplapply()` tasks; an
#'   error then stops its whole group, and `BiocParallel::bptry()` returns
#'   one result per group rather than per file.
#' - GCC's OpenMP runtime (the usual one on Linux) cannot start threads in a
#'   process created by `fork()` once its parent has used OpenMP threads, and
#'   such a forked worker (`BiocParallel::MulticoreParam`) would wait forever.
#'   BamScaleR therefore releases the runtime's idle threads just before each
#'   `fork()` in the session, so forked workers can use `threads` as
#'   requested, whichever package used OpenMP first. (This may also discard
#'   other libraries' OpenMP thread-private data.) With an OpenMP runtime
#'   too old to support this (GCC's libgomp before version 9), a worker forked
#'   after BamScaleR has used several threads reads on one thread, and a
#'   worker forked after another package used OpenMP threads can still hang;
#'   use `BiocParallel::SnowParam()` (type `"SOCK"`) there.
#'
#' Compatibility notes:
#' - The file must be seekable. BamScaleR reads the BGZF blocks of one file
#'   across threads, so it cannot take a named pipe, a FIFO or a process
#'   substitution such as `<(samtools view -b in.bam)`; such an input stops
#'   with a header-read error naming the path, where `scanBam()` streams it.
#'   Every entry point behaves the same way.
#' - A `Rsamtools::BamFile` or `BamFileList` carrying a `yieldSize` is read in
#'   full, with a warning: BamScaleR reads each file in one pass and has no
#'   record-count limit, where `scanBam()` and `readGAlignments()` would return
#'   only that many records per call.
#' - A BAM whose header declares no reference sequence, which is what an
#'   aligner writes for an entirely unaligned read set, is read: every field is
#'   returned as `scanBam()` returns it, with `rname` and `mrnm` `NA`.
#'   `bam_coverage()` then returns an empty `RleList`, and `mapq_dist()` and
#'   `fragment_sizes()` return zero rows, since neither counts an unmapped
#'   record.
#' - A damaged file is reported rather than read past. A header that declares
#'   more reference sequences, or a longer header text, than the file holds; a
#'   duplicate `@SQ` `SN`; a reference longer than `.Machine$integer.max`; and
#'   a record naming a reference the header does not declare or carrying an
#'   empty read name are each an error naming the file. A file whose final
#'   BGZF end-of-file marker is absent, the mark of a truncated transfer, is
#'   read as far as it goes with a warning, as `samtools` and `scanBam()` read
#'   it. Damage that leaves the container intact and a record's fields
#'   self-consistent is not detected: BamScaleR verifies the BGZF block
#'   structure while decompressing, not every block's magic bytes.
#' - `rname`, `mrnm`, and `strand` are returned as `factor` columns, matching
#'   `Rsamtools::scanBam()`. `rname`/`mrnm` levels are the BAM header reference
#'   names, and are `NA` when the record stores no reference (not `"*"`); a
#'   record that is itself unmapped still reports the reference it is stored
#'   on, as `scanBam()` does. `strand` has levels `c("+", "-", "*")`.
#' - The fields `scanBam()` reports as `NA` for an incompletely mapped record
#'   are `NA` here too: `strand`, `pos`, `qwidth`, `mapq` and `cigar` when the
#'   record is unmapped; `mpos` when its mate is unmapped; and `isize` when
#'   either is unmapped.
#' - `qwidth` is the number of query bases the CIGAR accounts for, as in
#'   `scanBam()`, which is not the stored read length for a record whose `SEQ`
#'   is `"*"`.
#' - A CIGAR of more than 65,535 operations is held in the record as a
#'   `<l_seq>S<ref_len>N` placeholder with the real CIGAR in a `CG` tag.
#'   BamScaleR resolves it, as htslib does, so `cigar`, the `GAlignments`
#'   width and coverage are those of the real CIGAR. As in `scanBam()`, the
#'   `CG` tag itself is then not reported, since its contents have become the
#'   CIGAR.
#' - Region filtering via `param$which` is a sequential filter (the whole file
#'   is read; the BAM index is not used). As in `Rsamtools`, a record is kept
#'   when its alignment overlaps a range; a record that is unmapped but stored
#'   at a reference position -- what a writer does with the unmapped mate of a
#'   mapped read -- is selected on that stored position, so it is returned, as
#'   `scanBam()` and `samtools view` return it. Unlike `Rsamtools`, a record
#'   that overlaps several ranges is returned once, labelled with the first of
#'   them, and records come in file order rather than grouped by range. As in
#'   `Rsamtools`, a zero-width range selects nothing, and a range on a
#'   sequence that is not in the BAM header is an error. Repeated range labels
#'   are made unique with `make.unique()`, one batch per range; a range given
#'   twice therefore gets an empty second batch, where `scanBam()` repeats
#'   the records.
#' - Flag filtering uses `ScanBamFlag` semantics, reading the filter's
#'   `keep0`/`keep1` masks as integers and converting them into required-set
#'   and required-unset bit masks. A bit that the filter forbids both set and
#'   clear, which no record can satisfy, therefore selects nothing, as in
#'   `scanBam()`. A filter that contradicts the output mode itself is an error,
#'   not an empty result: `as = "GAlignments"` cannot hold an unmapped record,
#'   and `as = "GAlignmentPairs"` cannot hold an unpaired one or one whose mate
#'   is unmapped, so asking for `isUnmappedQuery = TRUE`, `isPaired = FALSE` or
#'   `hasUnmappedMate = TRUE` in those modes stops with a message naming the
#'   bit. `readGAlignments()` reports the same situation as "BAM flag filters
#'   to combine are incompatible".
#' - Tag values are returned with their native BAM-derived type, matching
#'   `scanBam()`: integer-valued tags (`c`, `C`, `s`, `S`, `i`, `I`) become
#'   integer columns (or double when a value exceeds the R integer range),
#'   floating-point (`f`) tags become double columns, and `A`/`Z`/`B` tags
#'   become character columns. `B` tags are comma-separated character values,
#'   where `scanBam()` returns a list of vectors; the values are the same,
#'   except that `scanBam()` applies the wrong sign to the `c`, `S` and `I`
#'   element types, which BamScaleR reads as the format defines them.
#'   A tag of type `H` (a hexadecimal byte array, deprecated in the SAM
#'   specification) is reported as `NA`, because ompBAM offers no accessor for
#'   its bytes, where `scanBam()` returns its bytes; in `as = "scanBam"` output
#'   it is `NULL` unless some record of the batch carries the same tag with a
#'   readable type. Absent tag values are `NA`. A tag that no record carries
#'   has no type to report, so its column is logical `NA`, as
#'   `GenomicAlignments::readGAlignments()` returns it; in `as = "scanBam"`
#'   output such a tag is `NULL`, as `scanBam()` returns it, while a tag that
#'   records do carry keeps its column and its type even where every value of
#'   a batch is `NA`. A `tag` name that is not two characters is an error, as
#'   it is in `Rsamtools::ScanBamParam()`. A tag named more than once is
#'   returned once per request in `as = "scanBam"` output, matching
#'   `scanBam()`; the data-frame outputs, which cannot hold two columns of one
#'   name, return it once.
#' - `seqqual_mode = "compact"` is optimized for throughput-oriented
#'   benchmarking and returns raw list-columns for `seq`/`qual`, not ordinary
#'   sequence or quality strings. In this representation, `seq` contains
#'   BAM-packed nucleotide bytes and `qual` contains raw Phred bytes. Compact
#'   output is intended for users who want to defer or avoid full
#'   string-materialization costs; use `decode_compact_seq()`,
#'   `decode_compact_qual()`, or `decode_seqqual_compact()` to decode compact
#'   output back to standard string form when needed. A decoded sequence is
#'   the one `scanBam()` reports, base for base, including the `-` that both
#'   give for the SAM "same as reference" base (`=` in the file, which has no
#'   letter in the `Biostrings` DNA alphabet).
#' - `"GAlignments"` and `"GAlignmentPairs"` output exclude unmapped records.
#' - Every field of `what` becomes a metadata column of a `GAlignments` or
#'   `GAlignmentPairs` result, including `rname`, `strand`, `pos` and `cigar`,
#'   which also fill slots, as
#'   `GenomicAlignments::readGAlignments()` returns them. Metadata columns
#'   keep the order `what` lists them in, again as the reference does, where
#'   `as = "scanBam"`, `"data.frame"` and `"DataFrame"` instead report the
#'   fields in `Rsamtools::scanBamWhat()` order, as `scanBam()` does. Given no
#'   `what` at all, these two outputs carry no metadata column, as the
#'   reference carries none.
#' - A `GAlignmentPairs` result carrying `seq` or `qual` can differ from
#'   `GenomicAlignments::readGAlignmentPairs()`'s under `identical()` while
#'   agreeing on every value, every name and the order of the pairs:
#'   `identical()` compares the internal layout of a `Biostrings` object, and
#'   the two reach the result by different routes. BamScaleR's holds the
#'   paired records' own bases; the reference's keeps the pool it read before
#'   pairing. Compare such results with `all.equal()`, or on `as.character()`
#'   of the column.
#' - For plain `as = "GAlignments"` requests (no `which`, tags, `seq` or
#'   `qual`), the object is assembled from slots built in C++. Every invariant
#'   checked by the `GAlignments` validity method holds by construction, except
#'   for two kinds of record that the reader counts: a CIGAR with an op code
#'   above 8 or a zero-length op (which the validity method may reject), and
#'   an alignment that extends outside its sequence. If either occurs,
#'   `methods::validObject()` is run on the result, so an invalid object is
#'   never returned and out-of-bound alignments give the same warning as
#'   `GenomicAlignments::readGAlignments()`. Set
#'   `options(BamScaleR.ga_fastpath = FALSE)` to always use the validating
#'   `GAlignments` constructor instead.
#' - For `as = "GAlignmentPairs"`, mates are matched by
#'   `GenomicAlignments::makeGAlignmentPairs()`, on the read name, each
#'   record's position against its mate's `mrnm`/`mpos`, the strand,
#'   first/last, proper-pair and secondary flags. Without `which`, the result contains the
#'   same pairs as `GenomicAlignments::readGAlignmentPairs()`, ordered by the
#'   position of the first mate (pairs whose first mates start at the same
#'   position may come in a different order). With `which`, records are
#'   filtered before pairing, so only pairs with both mates in the ranges are
#'   returned, each once. `readGAlignmentPairs()` differs twice over, because
#'   it opens the file with `asMates = TRUE`: htslib then fetches the mate of
#'   every selected record even when that mate lies outside the ranges, and the
#'   pairs are assembled one range at a time, so a pair is returned once per
#'   range that selected either mate. Both differences are substantial, not
#'   marginal: on `Rsamtools`' `ex1.bam` restricted to `seq1:1-1000`,
#'   `readGAlignmentPairs()` returns 493 pairs and this reader 381, and over
#'   the two ranges `seq1:1-1000` and `seq1:1200-2000` it returns 727 against
#'   this reader's 522. Use `readGAlignmentPairs()` where the rescued mates
#'   matter.
#'   Ambiguous mates are dropped, and
#'   `BamFile` read-name options (`qnamePrefixEnd`, `qnameSuffixStart`) are not
#'   used. The mates' mcols hold the requested `what` fields and tags that are
#'   not alignment slots, as for `as = "GAlignments"`.
#' - `as = "scanBam"` returns a strict scan-like list-of-lists:
#'   without `param$which`, it returns one unnamed batch; with `param$which`,
#'   it returns one batch per range label (including empty ranges), with
#'   requested `what` fields and `tag` values under `$tag`. A batch holds only
#'   what was asked for, `which_label` included when `with.which_label = TRUE`
#'   (`scanBam()` has no such argument, and names its batches by range
#'   instead): given `tag` and no `what`, it is `$tag` alone, as
#'   `scanBam()` returns it.
#'   In this output mode, `seq` and `qual` are returned as
#'   `Biostrings::DNAStringSet` and `Biostrings::PhredQuality` for closer
#'   `scanBam()` compatibility.
#'
#' @examples
#' bam <- ompBAM::example_BAM("Unsorted")
#'
#' # Familiar scanBam-like field selection
#' x <- bam_read(bam, what = c("qname", "flag", "rname", "pos", "cigar"))
#'
#' # Include sequence + quality
#' y <- bam_read(bam, what = c("qname", "seq", "qual"), threads = 2)
#'
#' # scanBam-shaped output
#' z <- bam_read(bam, what = c("qname", "flag"), tag = "NM", as = "scanBam")
#' @export
bam_read <- function(
    file,
    param = NULL,
    what = NULL,
    tag = NULL,
    as = c("DataFrame", "data.frame", "GAlignments", "GAlignmentPairs", "scanBam"),
    seqqual_mode = c("compatible", "compact"),
    threads = 1L,
    BPPARAM = BiocParallel::bpparam(),
    auto_threads = FALSE,
    use.names = FALSE,
    with.which_label = FALSE,
    include_unmapped = TRUE,
    strandMode = 1L
) {
    as <- match.arg(as)
    seqqual_mode <- match.arg(seqqual_mode)
    strandMode <- .bamscale_check_strand_mode(strandMode)

    files <- .bamscale_normalize_files(file)
    parallel_plan <- .bamscale_resolve_parallel_plan(
        threads = threads,
        BPPARAM = BPPARAM,
        auto_threads = auto_threads,
        n_files = length(files)
    )
    threads <- parallel_plan$threads
    parsed <- .bamscale_parse_param(param)

    what_final <- what
    if (is.null(what_final)) {
        what_final <- parsed$what
    }
    what_given <- length(what_final) > 0L
    what_final <- unique(as.character(what_final))

    tag_final <- tag
    if (is.null(tag_final)) {
        tag_final <- parsed$tag
    }
    # scanBam() reports one element per requested tag, repeats included, so a
    # caller may walk `bamTag(param)` and the result side by side. The reader
    # needs each tag only once, and a frame cannot hold two columns of the same
    # name, so the request is kept for the scan-shaped output and the reader
    # gets the unique set.
    tag_requested <- as.character(tag_final)
    tag_final <- unique(tag_requested)

    # Fields of scanBamWhat() that this reader does not return are dropped with
    # a warning, so that the whole set is usable as `what`.
    dropped <- intersect(what_final, .bamscale_unsupported_what)
    if (length(dropped) > 0L) {
        warning(
            "`what` field", if (length(dropped) > 1L) "s",
            " not supported here, and ignored: ",
            paste0("`", dropped, "`", collapse = ", "),
            call. = FALSE
        )
        what_final <- setdiff(what_final, dropped)
    }

    unsupported <- setdiff(what_final, .bamscale_supported_what)
    if (length(unsupported) > 0L) {
        stop(
            "Unsupported `what` fields: ",
            paste(unsupported, collapse = ", "),
            call. = FALSE
        )
    }

    .bamscale_check_tags(tag_final)

    # Nothing was asked for. An explicitly empty `what` is most likely a
    # mistake -- scanBam() warns and returns nothing for it -- so it is
    # reported before this reader's default fields are read instead. Omitting
    # `what` altogether is the documented way to ask for those defaults and
    # says nothing.
    if (!what_given && length(tag_final) == 0L) {
        if (!is.null(what)) {
            warning(
                "no BAM fields selected: `what` is empty and no `tag` was ",
                "given. Reading the default fields instead (",
                paste(.bamscale_default_what, collapse = ", "), ")",
                call. = FALSE
            )
        }
        what_final <- if (as %in% c("GAlignments", "GAlignmentPairs")) {
            # readGAlignments() and readGAlignmentPairs() return no metadata
            # column unless `what` asks for one: the alignment slots come from
            # fields they always read. Falling back to the frame defaults here
            # would attach qname, flag and mapq as metadata columns that the
            # caller never asked for and the reference does not return.
            character()
        } else {
            .bamscale_default_what
        }
    }

    # scanBam() reports its fields in scanBamWhat() order however they were
    # listed, so the three scan-shaped outputs must do the same or a caller
    # reading a field by position gets a different one.
    # readGAlignments() does not reorder: its metadata columns come back in the
    # order asked for, so those two modes keep the caller's order.
    if (!as %in% c("GAlignments", "GAlignmentPairs")) {
        what_final <- .bamscale_canonical_what(what_final)
    }

    split_scan_by_which <- identical(as, "scanBam") && nrow(parsed$which) > 0L
    internal_with_which_label <- (isTRUE(with.which_label) && nrow(parsed$which) > 0L) ||
        split_scan_by_which
    internal_include_unmapped <- isTRUE(include_unmapped) && !as %in% c("GAlignments", "GAlignmentPairs")

    # readGAlignments() and readGAlignmentPairs() combine the caller's flag with
    # the one their output shape requires -- no unmapped record for either, and
    # paired records with a mapped mate for pairs -- and abort when the two
    # contradict. Returning an empty object instead made "your filter asks for
    # records this mode cannot hold" indistinguishable from "the file has none
    # of those reads", so a port silently analysed nothing.
    .bamscale_check_flag_vs_mode(parsed$flag_set, parsed$flag_unset, as)

    needed_fields <- unique(what_final)
    if (as %in% c("GAlignments", "GAlignmentPairs")) {
        needed_fields <- unique(c(needed_fields, "rname", "pos", "cigar", "strand"))
    }
    if (as == "GAlignmentPairs") {
        needed_fields <- unique(c(needed_fields, "qname", "flag", "mrnm", "mpos"))
    }
    if (isTRUE(use.names) && as %in% c("GAlignments", "GAlignmentPairs")) {
        # Read names are needed for the names, even when `what` lacks "qname".
        needed_fields <- unique(c(needed_fields, "qname"))
    }

    include_seq <- "seq" %in% needed_fields
    include_qual <- "qual" %in% needed_fields
    compact_seqqual <- identical(seqqual_mode, "compact") && (include_seq || include_qual)

    if (isTRUE(compact_seqqual) && !as %in% c("data.frame", "DataFrame")) {
        warning(
            "`seqqual_mode='compact'` is currently supported only for `as='data.frame'` ",
            "or `as='DataFrame'`; falling back to `seqqual_mode='compatible'`."
        )
        compact_seqqual <- FALSE
    }

    field_mask <- .bamscale_make_field_mask(needed_fields)

    # Fast path: assemble the GAlignments slots in C++ (no data.frame
    # intermediate, no R-side Rle/subset work, CHARSXP-cached cigar). Taken for
    # plain GAlignments requests; `which`, which_label, tags and seq/qual fall
    # back to the generic path. Escape hatch: options(BamScaleR.ga_fastpath = FALSE).
    ga_fastpath <- identical(as, "GAlignments") &&
        nrow(parsed$which) == 0L &&
        !isTRUE(internal_with_which_label) &&
        length(tag_final) == 0L &&
        !include_seq && !include_qual &&
        # readGAlignments() returns a requested `rname`, `strand`, `pos` or
        # `cigar` as a metadata column as well as in the slot it fills. The
        # C++ fast path builds metadata columns only for the fields that are
        # not slots, so such a request takes the generic path, which has the
        # columns to hand.
        !any(what_final %in% c("rname", "pos", "cigar", "strand")) &&
        !identical(getOption("BamScaleR.ga_fastpath", TRUE), FALSE)

    worker <- function(path_one) {
        if (ga_fastpath) {
            payload <- .Call(
                `_BamScaleR_galignments_cpp`,
                path_one,
                threads,
                as.integer(parsed$min_mapq),
                as.integer(parsed$flag_set),
                as.integer(parsed$flag_unset),
                as.integer(field_mask)
            )
            return(.bamscale_ga_from_payload(payload, what_final, use.names))
        }
        raw_df <- .Call(
            `_BamScaleR_read_bam_cpp`,
            path_one,
            threads,
            as.integer(parsed$min_mapq),
            as.logical(internal_include_unmapped),
            as.logical(include_seq),
            as.logical(include_qual),
            as.logical(compact_seqqual),
            as.integer(parsed$flag_set),
            as.integer(parsed$flag_unset),
            as.character(tag_final),
            as.character(parsed$which$seqname),
            as.integer(parsed$which$start),
            as.integer(parsed$which$end),
            as.character(parsed$which$label),
            as.logical(internal_with_which_label),
            as.integer(field_mask)
        )

        raw_df <- .bamscale_decode_tag_sentinel(raw_df, tag_final)

        keep <- unique(c(what_final, tag_final))
        if (as %in% c("GAlignments", "GAlignmentPairs")) {
            keep <- unique(c(keep, "rname", "pos", "cigar", "strand"))
        }
        if (as == "GAlignmentPairs") {
            keep <- unique(c(keep, "qname", "flag", "mrnm", "mpos"))
        }
        if (isTRUE(internal_with_which_label)) {
            keep <- unique(c(keep, "which_label"))
        }
        # Compact `seq` is undecodable without the stored read length, so it
        # travels as a column of its own; see `seqqual_mode` in the docs.
        if (isTRUE(compact_seqqual) && isTRUE(include_seq)) {
            keep <- unique(c(keep, "seq_width"))
        }
        keep <- intersect(keep, colnames(raw_df))

        out <- if (as %in% c("GAlignments", "GAlignmentPairs")) {
            raw_df
        } else {
            .bamscale_select_output_df(raw_df, keep)
        }
        .bamscale_format_output(
            out,
            raw_df,
            as = as,
            use.names = use.names,
            selected_names = keep,
            what = what_final,
            tag = tag_final,
            tag_requested = tag_requested,
            with.which_label = with.which_label,
            split_scan_by_which = split_scan_by_which,
            which_df = parsed$which,
            strandMode = strandMode
        )
    }

    .bamscale_apply_files(
        files,
        worker,
        BPPARAM = BPPARAM,
        bp_workers = parallel_plan$bp_workers
    )
}

#' Count BAM records with Bioconductor-compatible filtering
#'
#' `bam_count()` provides a fast chromosome-level count summary, honoring key
#' filtering fields from `ScanBamParam` (`mapqFilter`, `flag`, and `which`).
#' With `which`, a record is counted once if its alignment overlaps any of the
#' ranges (`Rsamtools::countBam()` counts it once per overlapping range), and
#' unmapped records are not counted, so the `*` row is 0.
#'
#' @param file BAM input (`character`, `BamFile`, or `BamFileList`).
#' @param param Optional `Rsamtools::ScanBamParam` (or compatible list).
#' @param threads Requested number of OpenMP threads. May be capped when
#'   `auto_threads = TRUE`.
#' @param BPPARAM `BiocParallel` parameter for multi-file operation. Defaults
#'   to `BiocParallel::bpparam()`. Set to `NULL` to force serial file
#'   processing.
#' @param auto_threads Logical; when `TRUE` and `BPPARAM` has multiple workers,
#'   BamScaleR adaptively avoids oversubscription by preserving higher
#'   per-file OpenMP thread counts when possible and reducing the number of
#'   concurrently active file workers before shrinking per-file threads.
#' @param include_unmapped Whether to include an extra `*` row for unmapped
#'   records.
#'
#' @return
#' For one file: a `data.frame` with columns `seqname`, `seqlength`, `count`.
#' For multiple files: named list of such `data.frame`s.
#'
#' @details
#' Parallelism behavior matches `bam_read()`: `BPPARAM` distributes work across
#' BAM files, while `threads` controls OpenMP work within each file. If
#' `auto_threads = TRUE` and `BPPARAM` has multiple workers, BamScaleR first
#' limits the number of concurrently active workers to preserve the requested
#' per-file thread count within the detected core budget, then caps per-file
#' OpenMP threads only if a single file would still oversubscribe the machine.
#'
#' @examples
#' bam <- ompBAM::example_BAM("Unsorted")
#' bam_count(bam, threads = 2)
#' @export
bam_count <- function(
    file,
    param = NULL,
    threads = 1L,
    BPPARAM = BiocParallel::bpparam(),
    auto_threads = FALSE,
    include_unmapped = TRUE
) {
    files <- .bamscale_normalize_files(file)
    parallel_plan <- .bamscale_resolve_parallel_plan(
        threads = threads,
        BPPARAM = BPPARAM,
        auto_threads = auto_threads,
        n_files = length(files)
    )
    threads <- parallel_plan$threads
    parsed <- .bamscale_parse_param(param)

    worker <- function(path_one) {
        .Call(
            `_BamScaleR_count_bam_cpp`,
            path_one,
            threads,
            as.integer(parsed$min_mapq),
            as.logical(include_unmapped),
            as.integer(parsed$flag_set),
            as.integer(parsed$flag_unset),
            as.character(parsed$which$seqname),
            as.integer(parsed$which$start),
            as.integer(parsed$which$end)
        )
    }

    .bamscale_apply_files(
        files,
        worker,
        BPPARAM = BPPARAM,
        bp_workers = parallel_plan$bp_workers
    )
}

#' Fragment-size distribution, aggregated in C++
#'
#' Computes the paired-end fragment-size (insert-size) distribution -- a table of
#' `abs(TLEN)` counts -- by accumulating the histogram inside the multithreaded
#' C++ reader, without ever materialising the per-read insert sizes as an R
#' vector. This is the fast path for ATAC-seq / paired-end fragment-size QC on
#' large BAMs: the histogram is folded together inside the OpenMP threads and only
#' the compact `(fragment_size, count)` table crosses back into R (cf.
#' `scanBam(what = "isize")` followed by `table(abs(isize))`, which materialises
#' every insert size in R first).
#'
#' @param file A BAM file path, [Rsamtools::BamFile], or a vector / `BamFileList`
#'   of them.
#' @param param Optional [Rsamtools::ScanBamParam] (or a compatible list). Only
#'   its `flag` and `mapqFilter` are honoured, applied per read in C++ (other
#'   settings that would change the result, such as `which`, give a warning)
#'   -- e.g.
#'   `Rsamtools::ScanBamParam(flag = Rsamtools::scanBamFlag(
#'   isSecondaryAlignment = FALSE, isUnmappedQuery = FALSE,
#'   isNotPassingQualityControls = FALSE))` to reproduce the standard ATAC
#'   fragment-size filter.
#' @param threads Number of OpenMP threads for within-file decoding.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] for across-file parallelism
#'   when `file` has more than one element.
#' @param auto_threads Logical; if `TRUE`, balance the thread / worker split.
#' @param max_fragment Integer; fragment sizes up to this value are tallied in a
#'   dense histogram and larger ones in an overflow map. Every observed size is
#'   returned exactly regardless of this value (default `1e5`), so raising it
#'   changes only where each size is counted. The histogram is allocated once
#'   per thread before any record is read, at 8 bytes per size per thread, and
#'   a value asking for more than 1 GiB in total is an error naming the figure.
#' @param drop_mate_unmapped Logical; if `TRUE` (default), reads that are
#'   unmapped or whose mate is unmapped (SAM flags `0x4`, `0x8`) are excluded --
#'   matching `Rsamtools::scanBam`, which reports their `isize` as `NA` (no
#'   defined template length), so that `table(abs(isize))` drops them. Set
#'   `FALSE` to tally `abs(TLEN)` over all flag-passing reads.
#'
#' @return A `data.frame` with columns `fragment_size` (integer `abs(TLEN)`) and
#'   `count` (numeric), one row per observed fragment size in ascending order.
#'   For multiple input files, a named list of such data.frames.
#'
#' @seealso [bam_read()] for reading records, [bam_count()] for per-chromosome
#'   counts.
#' @examples
#' bam <- ompBAM::example_BAM("Unsorted")
#'
#' # Fragment-size (insert-size) distribution computed inside the reader
#' fs <- fragment_sizes(bam, threads = 2)
#' head(fs)
#'
#' @export
fragment_sizes <- function(
    file,
    param = NULL,
    threads = 1L,
    BPPARAM = BiocParallel::bpparam(),
    auto_threads = FALSE,
    max_fragment = 100000L,
    drop_mate_unmapped = TRUE
) {
    files <- .bamscale_normalize_files(file)
    parallel_plan <- .bamscale_resolve_parallel_plan(
        threads = threads,
        BPPARAM = BPPARAM,
        auto_threads = auto_threads,
        n_files = length(files)
    )
    threads <- parallel_plan$threads
    parsed <- .bamscale_parse_param(param, supports_which = FALSE)

    # The dense histogram is one 8-byte counter per fragment size from 0 to
    # `max_fragment`, zero-filled before any record is read and held once per
    # thread. Raising the knob -- which the help invites, for data whose
    # fragments are mostly longer than the default -- therefore costs memory
    # whatever the file contains: max_fragment = 1e8 over 4 threads asks for
    # 3.8 GB on a two-record BAM, and the largest value as.integer() accepts
    # over 8 threads asks for 154 GB and the process is killed with nothing to
    # explain why. The cost is stated and refused here instead.
    max_fragment <- as.integer(max_fragment)
    if (length(max_fragment) != 1L || is.na(max_fragment) || max_fragment < 1L) {
        stop("`max_fragment` must be a positive integer", call. = FALSE)
    }
    hist_bytes <- 8 * (as.numeric(max_fragment) + 1) * (threads + 1)
    hist_cap <- 1024^3   # 1 GiB
    if (hist_bytes > hist_cap) {
        stop(
            "`max_fragment` = ", max_fragment, " with `threads` = ", threads,
            " needs ", format(round(hist_bytes / 1024^3, 1), nsmall = 1),
            " GB for the fragment-size histogram, before any record is read. ",
            "Lower `max_fragment` (sizes above it are still counted exactly, ",
            "in an overflow map) or lower `threads`; the limit is 1 GB.",
            call. = FALSE
        )
    }

    worker <- function(path_one) {
        .Call(
            `_BamScaleR_fragment_sizes_cpp`,
            path_one,
            threads,
            as.integer(parsed$min_mapq),
            as.integer(parsed$flag_set),
            as.integer(parsed$flag_unset),
            as.integer(max_fragment),
            as.integer(drop_mate_unmapped)
        )
    }

    .bamscale_apply_files(
        files,
        worker,
        BPPARAM = BPPARAM,
        bp_workers = parallel_plan$bp_workers
    )
}

#' Mapping-quality (MAPQ) distribution, aggregated in C++
#'
#' Computes the MAPQ distribution -- a table of per-value alignment-count -- by
#' accumulating the histogram inside the multithreaded C++ reader, without ever
#' materialising the per-read MAPQ values as an R vector. This is the fast path
#' for mapping-quality QC on large BAMs: each thread tallies MAPQ into a private
#' 256-slot histogram inside the OpenMP region and only the compact
#' `(mapq, count)` table crosses back into R (cf. `scanBam(what = "mapq")`
#' followed by `table(mapq)`, which materialises every MAPQ in R first).
#'
#' @param file A BAM file path, [Rsamtools::BamFile], or a vector / `BamFileList`
#'   of them.
#' @param param Optional [Rsamtools::ScanBamParam] (or a compatible list). Only
#'   its `flag` and `mapqFilter` are honoured, applied per read in C++ (other
#'   settings that would change the result, such as `which`, give a warning).
#'   Note that a non-zero `mapqFilter` removes reads below that MAPQ from the
#'   distribution. Unmapped reads (SAM flag `0x4`) have no mapping quality --
#'   `Rsamtools::scanBam()` reports `NA` for them -- and are never counted.
#' @param threads Number of OpenMP threads for within-file decoding.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] for across-file parallelism
#'   when `file` has more than one element.
#' @param auto_threads Logical; if `TRUE`, balance the thread / worker split.
#'
#' @return A `data.frame` with columns `mapq` (integer, 0-255) and `count`
#'   (numeric), one row per observed MAPQ value in ascending order. For multiple
#'   input files, a named list of such data.frames.
#'
#' @seealso [fragment_sizes()] for the fragment-size distribution, [bam_count()]
#'   for per-chromosome counts.
#' @examples
#' bam <- ompBAM::example_BAM("Unsorted")
#'
#' # Mapping-quality distribution computed inside the reader
#' mq <- mapq_dist(bam, threads = 2)
#' head(mq)
#'
#' @export
mapq_dist <- function(
    file,
    param = NULL,
    threads = 1L,
    BPPARAM = BiocParallel::bpparam(),
    auto_threads = FALSE
) {
    files <- .bamscale_normalize_files(file)
    parallel_plan <- .bamscale_resolve_parallel_plan(
        threads = threads,
        BPPARAM = BPPARAM,
        auto_threads = auto_threads,
        n_files = length(files)
    )
    threads <- parallel_plan$threads
    parsed <- .bamscale_parse_param(param, supports_which = FALSE)

    worker <- function(path_one) {
        .Call(
            `_BamScaleR_mapq_dist_cpp`,
            path_one,
            threads,
            as.integer(parsed$min_mapq),
            as.integer(parsed$flag_set),
            as.integer(parsed$flag_unset)
        )
    }

    .bamscale_apply_files(
        files,
        worker,
        BPPARAM = BPPARAM,
        bp_workers = parallel_plan$bp_workers
    )
}

# Build a SimpleRleList byte-identical to GenomicAlignments::coverage(GAlignments)
# from the compact (seqnames, runValue, runLength) payload returned by the C++
# coverage aggregator. The exact recipe (uncompressed RleList, integer runs,
# header-order names, no mcols/metadata) was verified identical() to coverage().
.bamscale_coverage_to_rlelist <- function(raw) {
    elts <- mapply(
        function(v, l) {
            S4Vectors::Rle(values = as.integer(v), lengths = as.integer(l))
        },
        raw$runValue,
        raw$runLength,
        SIMPLIFY = FALSE
    )
    out <- IRanges::RleList(elts, compress = FALSE)
    names(out) <- as.character(raw$seqnames)
    out
}

#' Per-base coverage, aggregated in C++
#'
#' Computes per-base read coverage by folding a per-contig difference array inside
#' the multithreaded C++ reader and run-length encoding the result, without ever
#' materialising the alignments as an R `GAlignments` object. This is the fast path
#' for coverage / bigWig generation on large BAMs: the standard route
#' (`GenomicAlignments::coverage(readGAlignments(file))`) builds a full
#' `GAlignments` in R first, which is the dominant cost on 100M+-read files.
#'
#' The result is **byte-identical** (`identical()`) to
#' `GenomicAlignments::coverage(GenomicAlignments::readGAlignments(file))`: CIGAR
#' operations `M`, `=`, `X` and `D` contribute to coverage, `N` introduces a gap,
#' and `I`/`S`/`H`/`P` are ignored; only unmapped reads (SAM flag `0x4`) are
#' dropped by default -- secondary, supplementary, duplicate and QC-fail reads are
#' counted, exactly as `readGAlignments()` does.
#'
#' @param file A BAM file path, [Rsamtools::BamFile], or a vector / `BamFileList`
#'   of them.
#' @param param Optional [Rsamtools::ScanBamParam] (or a compatible list). Only its
#'   `flag` and `mapqFilter` are honoured, applied per read in C++. With the default
#'   `NULL` the filter matches `readGAlignments()` (drop only unmapped reads).
#'   `which` (region) restriction is not applied; setting it gives a warning.
#' @param threads Number of OpenMP threads for within-file decoding.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] for across-file parallelism
#'   when `file` has more than one element.
#' @param auto_threads Logical; if `TRUE`, balance the thread / worker split.
#'
#' @return An [IRanges::RleList] (`SimpleRleList`) of integer coverage, one element
#'   per BAM-header sequence in header order, each of length equal to the header
#'   sequence length (contigs with no reads are all-zero runs). For multiple input
#'   files, a named list of such `RleList`s.
#'
#' @seealso [fragment_sizes()], [mapq_dist()], [bam_read()].
#' @examples
#' bam <- ompBAM::example_BAM("Unsorted")
#'
#' # Per-base coverage as an RleList, with no alignments materialised in R
#' cov <- bam_coverage(bam, threads = 2)
#' cov[1]
#'
#' @export
bam_coverage <- function(
    file,
    param = NULL,
    threads = 1L,
    BPPARAM = BiocParallel::bpparam(),
    auto_threads = FALSE
) {
    files <- .bamscale_normalize_files(file)
    parallel_plan <- .bamscale_resolve_parallel_plan(
        threads = threads,
        BPPARAM = BPPARAM,
        auto_threads = auto_threads,
        n_files = length(files)
    )
    threads <- parallel_plan$threads
    parsed <- .bamscale_parse_param(param, supports_which = FALSE)

    worker <- function(path_one) {
        raw <- .Call(
            `_BamScaleR_bam_coverage_cpp`,
            path_one,
            threads,
            as.integer(parsed$min_mapq),
            as.integer(parsed$flag_set),
            as.integer(parsed$flag_unset)
        )
        .bamscale_coverage_to_rlelist(raw)
    }

    .bamscale_apply_files(
        files,
        worker,
        BPPARAM = BPPARAM,
        bp_workers = parallel_plan$bp_workers
    )
}

#' Write per-base coverage to a bigWig, computed in C++
#'
#' Computes per-base coverage (identical to [bam_coverage()]) and writes it
#' directly to a bigWig file entirely in C++ via the bundled libBigWig, without
#' ever materialising the coverage as an R object. This is the fast path for
#' generating coverage tracks from large BAMs: the usual route
#' (`rtracklayer::export.bw(bam_coverage(file), out)`) round-trips a large
#' `RleList` through R, and the serialisation dominates. Only non-zero coverage
#' runs are written (uncovered bases are implicitly zero, the bigWig convention);
#' importing the file reconstructs full-length coverage from the header lengths.
#'
#' The written values are identical to
#' `GenomicAlignments::coverage(GenomicAlignments::readGAlignments(file))`
#' (`M`/`=`/`X`/`D` contribute, `N` is a gap, `I`/`S`/`H`/`P` are ignored; only
#' unmapped reads are dropped by default). Coverage values are integers stored as
#' the bigWig `float` type, which is exact for depths up to `2^24`.
#'
#' @param file A BAM file path, [Rsamtools::BamFile], or a vector / `BamFileList`
#'   of them.
#' @param outfile Output bigWig path(s); must have the same length as `file`,
#'   with no path repeated.
#' @param param Optional [Rsamtools::ScanBamParam] (or a compatible list). Only its
#'   `flag` and `mapqFilter` are honoured, applied per read in C++. With the default
#'   `NULL` the filter matches `readGAlignments()` (drop only unmapped reads).
#'   `which` (region) restriction is not applied; setting it gives a warning.
#' @param threads Number of OpenMP threads for within-file decoding.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] for across-file parallelism
#'   when `file` has more than one element.
#' @param auto_threads Logical; if `TRUE`, balance the thread / worker split.
#' @param n_zooms Maximum number of bigWig zoom levels to generate (default
#'   `10`), between `0` and `1024`. It is a maximum: only the levels the data
#'   can fill are written, and the header records that smaller number. The
#'   upper bound exists because the bigWig header reserves 24 bytes for every
#'   level asked for and the unused slots are never reclaimed, so an
#'   unbounded value padded the file -- `n_zooms = 65535` turned a 626-byte
#'   track into 1.57 MB of mostly zeros.
#' @param compress_level Integer zlib deflate level for the bigWig blocks: `-1`
#'   (default) uses zlib's default (level 6, matching other bigWig writers); `1`
#'   to `9` trade file size for speed (`1` is the fastest write and gives the
#'   largest file). Coverage values are unaffected -- only file size and write
#'   time change.
#' @param parallel Logical; if `TRUE` (default), compress the bigWig data and zoom
#'   blocks across the OpenMP `threads` (deferred parallel compression). The output
#'   is byte-identical to serial compression. Set `FALSE` for the classic
#'   single-threaded write.
#' @param verbose Logical; if `TRUE`, print a per-phase timing breakdown
#'   (coverage compute / interval write / zoom + index finalize) to stderr.
#'
#' @details
#' `n_zooms` and `compress_level` must be single non-`NA` integers in range,
#' and `parallel` and `verbose` single non-`NA` logicals; anything else is an
#' error naming the argument, as `threads` has always been. `outfile` may be
#' neither one of the input BAMs nor an index of one (`.bai`, `.csi`,
#' `.crai`, or the `.bai` beside a `.bam`), since overwriting an index leaves
#' the BAM readable but every indexed query broken.
#'
#' @return The output path(s), invisibly: a character vector, named by file
#'   when more than one file was given, so that `file.exists()` can be applied
#'   to it directly.
#'
#' @seealso [bam_coverage()] for the in-memory `RleList`.
#' @examples
#' bam <- ompBAM::example_BAM("Unsorted")
#'
#' # Single pass from BAM to a finished bigWig track
#' out <- tempfile(fileext = ".bw")
#' bam_coverage_bigwig(bam, out, threads = 2)
#' file.exists(out)
#'
#' @export
bam_coverage_bigwig <- function(
    file,
    outfile,
    param = NULL,
    threads = 1L,
    BPPARAM = BiocParallel::bpparam(),
    auto_threads = FALSE,
    n_zooms = 10L,
    compress_level = -1L,
    parallel = TRUE,
    verbose = FALSE
) {
    files <- .bamscale_normalize_files(file)
    outfile <- as.character(outfile)
    if (length(outfile) != length(files)) {
        stop("`outfile` must have the same length as `file`", call. = FALSE)
    }
    if (anyNA(outfile) || any(!nzchar(outfile))) {
        stop("`outfile` must contain non-empty paths", call. = FALSE)
    }
    # A trailing separator names a directory, existing or not.
    ends_sep <- grepl("[/\\\\]$", outfile)
    if (any(ends_sep)) {
        stop("`outfile` is a directory: ",
             paste(outfile[ends_sep], collapse = ", "), call. = FALSE)
    }
    # Check the output paths before any work, on their full form: links
    # followed, '~' expanded, absolute. The workers write to the full paths, so
    # a worker in another working directory writes where the caller expects.
    out_full <- .bamscale_full_path(outfile)
    out_dir <- dirname(out_full)
    bad_dir <- !dir.exists(out_dir) | file.access(out_dir, 2L) != 0L
    if (any(bad_dir)) {
        stop("cannot write to the directory of `outfile`: ",
             paste(unique(out_dir[bad_dir]), collapse = ", "), call. = FALSE)
    }
    if (any(dir.exists(out_full))) {
        stop("`outfile` is a directory: ",
             paste(outfile[dir.exists(out_full)], collapse = ", "), call. = FALSE)
    }
    not_writable <- file.exists(out_full) & file.access(out_full, 2L) != 0L
    if (any(not_writable)) {
        stop("`outfile` cannot be overwritten: ",
             paste(outfile[not_writable], collapse = ", "), call. = FALSE)
    }
    if (anyDuplicated(out_full) > 0L) {
        stop("`outfile` paths must be unique", call. = FALSE)
    }
    if (any(out_full %in% .bamscale_full_path(unname(files)))) {
        stop("`outfile` must not be one of the input BAM files", call. = FALSE)
    }
    # A BAM's index is part of the caller's input too, and `paste0(bam, ".bai")`
    # for `paste0(bam, ".bw")` is exactly the slip the guard above exists to
    # catch: overwriting it leaves the BAM readable but every indexed query
    # broken.
    index_paths <- .bamscale_full_path(as.vector(outer(
        unname(files), c(".bai", ".csi", ".crai"), paste0
    )))
    bam_index_paths <- .bamscale_full_path(
        sub("\\.bam$", ".bai", unname(files), ignore.case = TRUE)
    )
    if (any(out_full %in% c(index_paths, bam_index_paths))) {
        stop("`outfile` must not be an index of the input BAM files", call. = FALSE)
    }
    n_zooms <- .bamscale_check_count(n_zooms, "n_zooms", min = 0L, max = 1024L)
    compress_level <- .bamscale_check_count(
        compress_level, "compress_level", min = -1L, max = 9L
    )
    parallel <- .bamscale_check_flag(parallel, "parallel")
    verbose <- .bamscale_check_flag(verbose, "verbose")
    parallel_plan <- .bamscale_resolve_parallel_plan(
        threads = threads,
        BPPARAM = BPPARAM,
        auto_threads = auto_threads,
        n_files = length(files)
    )
    threads <- parallel_plan$threads
    parsed <- .bamscale_parse_param(param, supports_which = FALSE)

    worker <- function(i) {
        .Call(
            `_BamScaleR_bam_coverage_bigwig_cpp`,
            files[[i]],
            out_full[[i]],
            threads,
            as.integer(parsed$min_mapq),
            as.integer(parsed$flag_set),
            as.integer(parsed$flag_unset),
            as.integer(n_zooms),
            as.integer(compress_level),
            as.integer(parallel),
            as.integer(verbose)
        )
    }

    idx <- seq_along(files)
    names(idx) <- names(files)
    paths <- .bamscale_apply_files(
        idx,
        worker,
        BPPARAM = BPPARAM,
        bp_workers = parallel_plan$bp_workers
    )
    # Return the paths as the caller gave them, as a character vector in both
    # cases: a list of length-1 character vectors made file.exists() on the
    # return value an error for more than one file and not for one.
    paths <- outfile
    names(paths) <- names(files)
    if (length(files) == 1L) {
        paths <- unname(paths)
    }
    invisible(paths)
}

# The flag bits each alignment output mode fixes, and so cannot have asked of
# it in the opposite polarity. `set` names a bit the mode clears; `unset` names
# one the mode sets.
.bamscale_mode_flag_conflicts <- list(
    GAlignments = list(
        set = c(isUnmappedQuery = 0x4),
        unset = integer()
    ),
    GAlignmentPairs = list(
        set = c(isUnmappedQuery = 0x4, hasUnmappedMate = 0x8),
        unset = c(isPaired = 0x1)
    )
)

.bamscale_check_flag_vs_mode <- function(flag_set, flag_unset, as) {
    rules <- .bamscale_mode_flag_conflicts[[as]]
    if (is.null(rules)) {
        return(invisible(NULL))
    }
    bad <- character()
    for (nm in names(rules$set)) {
        if (bitwAnd(flag_set, as.integer(rules$set[[nm]])) != 0L) {
            bad <- c(bad, sprintf("%s = TRUE", nm))
        }
    }
    for (nm in names(rules$unset)) {
        if (bitwAnd(flag_unset, as.integer(rules$unset[[nm]])) != 0L) {
            bad <- c(bad, sprintf("%s = FALSE", nm))
        }
    }
    if (length(bad) > 0L) {
        stop(
            sprintf(
                "`param`'s flag filter cannot be combined with `as = \"%s\"`: it asks for %s, and that output holds only %s. %s",
                as, paste(bad, collapse = " and "),
                if (identical(as, "GAlignmentPairs")) {
                    "paired records whose mate is mapped"
                } else {
                    "mapped records"
                },
                "readGAlignments() reports this as \"BAM flag filters to combine are incompatible\"."
            ),
            call. = FALSE
        )
    }
    invisible(NULL)
}

# readGAlignmentPairs() takes strandMode 0, 1 or 2; this reader hardcoded 1, so
# the pairs could not express the other two conventions without a second,
# after-the-fact `strandMode<-` call.
.bamscale_check_strand_mode <- function(x) {
    v <- suppressWarnings(as.integer(x))
    if (length(v) != 1L || is.na(v) || !v %in% c(0L, 1L, 2L)) {
        stop("`strandMode` must be 0, 1 or 2", call. = FALSE)
    }
    v
}

# `n_zooms` and `compress_level` reach C++ as plain ints, where NA_INTEGER is
# INT_MIN: the logicals then tested as TRUE and the counts were taken as a
# nonsensical level, with no error and no warning, while `threads` in the same
# signature already refused NA.
.bamscale_check_count <- function(x, name, min, max) {
    v <- suppressWarnings(as.integer(x))
    if (length(v) != 1L || is.na(v)) {
        stop(sprintf("`%s` must be a single integer, not NA", name), call. = FALSE)
    }
    if (v < min || v > max) {
        stop(
            sprintf("`%s` must be between %d and %d, not %d", name, min, max, v),
            call. = FALSE
        )
    }
    v
}

.bamscale_check_flag <- function(x, name) {
    if (!is.logical(x) || length(x) != 1L || is.na(x)) {
        stop(sprintf("`%s` must be TRUE or FALSE", name), call. = FALSE)
    }
    x
}

# Full form of a path for comparison and for workers: '~' expanded, symbolic
# links followed (also dangling ones, which normalizePath() leaves alone), and
# absolute.
.bamscale_full_path <- function(p) {
    vapply(path.expand(as.character(p)), function(q) {
        for (hop in seq_len(40L)) {
            link <- Sys.readlink(q)  # NA if q does not exist, "" if not a link
            if (is.na(link) || !nzchar(link)) break
            q <- if (grepl("^(/|[A-Za-z]:)", link)) link else file.path(dirname(q), link)
        }
        if (file.exists(q)) {
            normalizePath(q, winslash = "/", mustWork = FALSE)
        } else {
            file.path(normalizePath(dirname(q), winslash = "/", mustWork = FALSE), basename(q))
        }
    }, character(1), USE.NAMES = FALSE)
}

#' Decode compact BamScaleR sequence output
#'
#' Decodes `seq` values returned by `bam_read(..., seqqual_mode = "compact")`
#' back to ordinary character strings.
#'
#' @param seq A list (or list-column) of `raw` vectors produced by compact
#'   BamScaleR sequence extraction.
#' @param qwidth Integer vector giving the number of bases stored in each
#'   record, as `bam_read()` returns in its `seq_width` column. This is needed
#'   because compact sequence bytes use BAM's 4-bit packed encoding (two bases
#'   per byte), so the number of bytes leaves the width of an odd-length read
#'   ambiguous. Note that the `qwidth` *field* of `bam_read()` is the query
#'   span of the CIGAR, which is not the stored number of bases for an unmapped
#'   record (`NA`) or for one whose `SEQ` is `"*"`.
#'
#' @return A character vector containing decoded sequence strings. A width of
#'   `NA` is an error rather than an `NA` sequence, since the width is the only
#'   thing that makes the packed bytes readable. Each entry must hold exactly
#'   the `ceiling(qwidth / 2)` bytes the width calls for, which is what
#'   `bam_read()` always stores; a longer entry means `seq` and `seq_width`
#'   were paired up wrongly and is an error, where it used to decode to a
#'   silently truncated read. A non-`raw` entry is an error whatever its
#'   width.
#'
#' @seealso [decode_compact_qual()], [decode_seqqual_compact()], [bam_read()]
#'
#' @examples
#' decode_compact_seq(
#'   seq = list(as.raw(c(0x12, 0x48))),
#'   qwidth = 4L
#' )
#' @export
decode_compact_seq <- function(seq, qwidth) {
    if (!is.list(seq)) {
        stop("`seq` must be a list of raw vectors from compact BamScaleR output", call. = FALSE)
    }
    # as.integer() on a factor gives the level's index, not its label, so a
    # width of factor("4") silently became 1 and the sequence was decoded to its
    # first base. A logical width went the same way. Every other bad width here
    # raises an error, so this one does too rather than return a short read.
    if (!is.numeric(qwidth) && !is.logical(qwidth)) {
        stop("`qwidth` must be numeric; got ", class(qwidth)[[1L]], call. = FALSE)
    }
    if (is.logical(qwidth) && !all(is.na(qwidth))) {
        stop("`qwidth` must be numeric; got logical", call. = FALSE)
    }
    qwidth <- as.integer(qwidth)
    if (length(seq) != length(qwidth)) {
        stop("`seq` and `qwidth` must have the same length", call. = FALSE)
    }
    decode_compact_seq_cpp(seq, qwidth)
}

#' Decode compact BamScaleR quality output
#'
#' Decodes `qual` values returned by `bam_read(..., seqqual_mode = "compact")`
#' back to ASCII Phred-quality strings.
#'
#' @param qual A list (or list-column) of `raw` vectors produced by compact
#'   BamScaleR quality extraction.
#'
#' @return A character vector containing decoded quality strings. Entries with
#'   all-missing quality bytes (value 255) are returned as `"*"`, the SAM
#'   notation for a missing quality. (The compatible mode of `bam_read()`
#'   instead returns `Rsamtools::scanBam()`'s `PhredQuality` for such reads.)
#'
#' @seealso [decode_compact_seq()], [decode_seqqual_compact()], [bam_read()]
#'
#' @examples
#' decode_compact_qual(
#'   qual = list(as.raw(c(0L, 1L, 2L, 3L)))
#' )
#' @export
decode_compact_qual <- function(qual) {
    if (!is.list(qual)) {
        stop("`qual` must be a list of raw vectors from compact BamScaleR output", call. = FALSE)
    }
    decode_compact_qual_cpp(qual)
}

#' Decode compact `seq` and `qual` columns in BamScaleR output
#'
#' Convenience wrapper for converting a compact `bam_read()` result back to
#' ordinary sequence and quality strings.
#'
#' @param x A `data.frame`, `S4Vectors::DataFrame`, or list-like object
#'   containing compact BamScaleR `seq` and/or `qual` columns.
#' @param seq_col Name of the compact sequence column.
#' @param qual_col Name of the compact quality column.
#' @param width_col Name of the column holding the number of bases each record
#'   stores, which `bam_read()` returns alongside a compact `seq`.
#' @param qwidth_col Name of a fallback column to use when `width_col` is
#'   absent, for a frame assembled some other way. Note that `bam_read()`'s
#'   `qwidth` field is the CIGAR's query span, not the stored base count, so
#'   this fallback cannot decode an unmapped record or one whose `SEQ` is
#'   `"*"`.
#'
#' @return `x` with compact `seq` and/or `qual` columns replaced by decoded
#'   character vectors. The input class is preserved. This is a decoder, not a
#'   normaliser: a frame holding neither `seq_col` nor `qual_col`, and one
#'   whose columns have already been decoded, are both errors rather than
#'   no-ops, so the function is not idempotent and a loop over frames of mixed
#'   provenance must test before calling it.
#'
#' @seealso [decode_compact_seq()], [decode_compact_qual()], [bam_read()]
#'
#' @examples
#' x <- data.frame(qwidth = 4L)
#' x$seq <- I(list(as.raw(c(0x12, 0x48))))
#' x$qual <- I(list(as.raw(c(0L, 1L, 2L, 3L))))
#' decode_seqqual_compact(x)
#' @export
decode_seqqual_compact <- function(x, seq_col = "seq", qual_col = "qual",
                                  width_col = "seq_width", qwidth_col = "qwidth") {
    if (is.null(names(x))) {
        stop("`x` must be a named data.frame, DataFrame, or list-like object", call. = FALSE)
    }

    has_seq <- seq_col %in% names(x)
    has_qual <- qual_col %in% names(x)

    if (!has_seq && !has_qual) {
        stop("`x` must contain at least one of `seq_col` or `qual_col`", call. = FALSE)
    }

    out <- x

    if (has_seq) {
        # `bam_read()` returns the stored read length in `seq_width`. Fall back
        # to `qwidth_col` for a frame assembled some other way, noting that
        # `qwidth` is the CIGAR's query span and so is not the stored length of
        # an unmapped record or of one whose SEQ is "*".
        stored_width <- if (width_col %in% names(x)) {
            x[[width_col]]
        } else if (qwidth_col %in% names(x)) {
            x[[qwidth_col]]
        } else {
            stop(
                "Compact `seq` decoding requires a `", width_col, "` column ",
                "(as `bam_read()` returns) or a `", qwidth_col, "` column",
                call. = FALSE
            )
        }
        out[[seq_col]] <- decode_compact_seq(x[[seq_col]], stored_width)
    }

    if (has_qual) {
        out[[qual_col]] <- decode_compact_qual(x[[qual_col]])
    }

    out
}


.bamscale_parse_cpu_list <- function(x) {
    if (is.null(x) || !nzchar(x)) return(NA_integer_)

    parts <- strsplit(gsub("\\s+", "", x), ",", fixed = TRUE)[[1L]]
    total <- 0L

    for (p in parts) {
        if (!nzchar(p)) next

        if (grepl("-", p, fixed = TRUE)) {
            bounds <- strsplit(p, "-", fixed = TRUE)[[1L]]
            if (length(bounds) == 2L) {
                lo <- suppressWarnings(as.integer(bounds[[1L]]))
                hi <- suppressWarnings(as.integer(bounds[[2L]]))
                if (!is.na(lo) && !is.na(hi) && hi >= lo) {
                    total <- total + (hi - lo + 1L)
                }
            }
        } else {
            v <- suppressWarnings(as.integer(p))
            if (!is.na(v)) total <- total + 1L
        }
    }

    if (total > 0L) total else NA_integer_
}

.bamscale_detect_cores <- function() {
    # Honor Linux cpuset limits when available (containers, schedulers).
    if (.Platform$OS.type == "unix" && file.exists("/proc/self/status")) {
        status <- tryCatch(readLines("/proc/self/status", warn = FALSE), error = function(e) character())
        hit <- grep("^Cpus_allowed_list\\s*:", status, value = TRUE)
        if (length(hit) > 0L) {
            allowed <- sub("^Cpus_allowed_list\\s*:\\s*", "", hit[[1L]])
            n_allowed <- .bamscale_parse_cpu_list(allowed)
            if (!is.na(n_allowed) && n_allowed >= 1L) return(as.integer(n_allowed))
        }
    }

    physical <- suppressWarnings(as.integer(parallel::detectCores(logical = FALSE)))
    if (length(physical) == 1L && !is.na(physical) && physical >= 1L) {
        return(physical)
    }

    logical_cores <- suppressWarnings(as.integer(parallel::detectCores(logical = TRUE)))
    if (length(logical_cores) == 1L && !is.na(logical_cores) && logical_cores >= 1L) {
        return(logical_cores)
    }

    slurm <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "")))
    if (length(slurm) == 1L && !is.na(slurm) && slurm >= 1L) {
        return(slurm)
    }

    1L
}

.bamscale_bpparam_workers <- function(BPPARAM) {
    workers <- tryCatch(
        as.integer(BiocParallel::bpnworkers(BPPARAM)),
        error = function(e) NA_integer_
    )

    if (length(workers) != 1L || is.na(workers) || workers < 1L) {
        return(1L)
    }

    workers
}

.bamscale_state <- new.env(parent = emptyenv())

# Warn once per session when `threads` > 1 is requested but the package was
# built without OpenMP (see ./configure; typically a macOS toolchain without
# libomp), in which case every BAM is processed on a single thread.
.bamscale_warn_if_no_openmp <- function(threads) {
    if (threads > 1L && !isTRUE(.bamscale_state$warned_no_openmp) &&
        identical(openmp_max_threads_cpp(), 0L)) {
        .bamscale_state$warned_no_openmp <- TRUE
        warning(
            "BamScaleR was built without OpenMP, so `threads` > 1 has no ",
            "effect and each BAM is read on a single thread. See the ",
            "'Installation' section of vignette(\"BamScaleR-intro\") to enable ",
            "multithreading. (BPPARAM parallelism across files is unaffected.)",
            call. = FALSE
        )
    }
    invisible(NULL)
}

.bamscale_resolve_parallel_plan <- function(threads, BPPARAM = NULL, auto_threads = FALSE, n_files = 1L) {
    threads <- as.integer(threads)
    if (length(threads) != 1L || is.na(threads) || threads < 1L) {
        stop("`threads` must be a positive integer", call. = FALSE)
    }
    # The decision below is made with isTRUE(), so anything that is not a
    # logical -- `1`, `"TRUE"`, `"yes"` -- behaved as FALSE and the
    # oversubscription cap was quietly not applied, leaving, for example, 8
    # workers each asking for 24 threads on a 96-core host. Results were
    # unaffected; only the plan was.
    if (!is.logical(auto_threads) || length(auto_threads) != 1L ||
        is.na(auto_threads)) {
        stop("`auto_threads` must be TRUE or FALSE", call. = FALSE)
    }
    .bamscale_warn_if_no_openmp(threads)
    # Without OpenMP each file is read on one thread whatever `threads` says;
    # plan with that, so auto_threads does not give up BiocParallel workers to
    # make room for threads that will never run.
    if (identical(openmp_max_threads_cpp(), 0L)) {
        threads <- 1L
    }

    if (length(auto_threads) != 1L || is.na(auto_threads)) {
        stop("`auto_threads` must be TRUE or FALSE", call. = FALSE)
    }

    n_files <- as.integer(n_files)
    if (length(n_files) != 1L || is.na(n_files) || n_files < 1L) {
        n_files <- 1L
    }

    if (is.null(BPPARAM)) {
        return(list(threads = threads, bp_workers = 1L))
    }

    workers_eff <- min(.bamscale_bpparam_workers(BPPARAM), n_files)
    if (!isTRUE(auto_threads) || workers_eff <= 1L) {
        return(list(threads = threads, bp_workers = workers_eff))
    }

    available_cores <- .bamscale_detect_cores()
    threads_target <- max(1L, min(threads, available_cores))
    workers_target <- max(1L, min(workers_eff, floor(available_cores / threads_target)))
    threads_effective <- max(1L, min(threads_target, floor(available_cores / workers_target)))

    list(
        threads = as.integer(threads_effective),
        bp_workers = as.integer(workers_target)
    )
}


.bamscale_make_field_mask <- function(fields) {
    fields <- unique(as.character(fields))
    bad <- setdiff(fields, names(.bamscale_field_bits))
    if (length(bad) > 0L) {
        stop("Unsupported fields in internal mask: ", paste(bad, collapse = ", "), call. = FALSE)
    }

    mask <- 0L
    for (f in fields) {
        mask <- bitwOr(mask, unname(.bamscale_field_bits[[f]]))
    }
    as.integer(mask)
}

# Process the files selected by `idx` one after another inside one
# BiocParallel task. bplapply() reports only the index of the failing task,
# so an error is re-raised with the index and name of the file. (`file_fun`,
# not `FUN`, so the argument cannot be captured by bplapply's own `FUN`
# formal.)
.bamscale_run_file_group <- function(idx, files, file_fun) {
    lapply(idx, function(i) {
        tryCatch(
            file_fun(files[[i]]),
            error = function(e) {
                label <- names(files)[i]
                if (is.null(label) || is.na(label) || !nzchar(label)) {
                    label <- as.character(files[[i]])
                }
                stop(
                    sprintf("file %d (%s): %s", i, label, conditionMessage(e)),
                    call. = FALSE
                )
            }
        )
    })
}

# Apply FUN to each file, using at most `bp_workers` concurrent BiocParallel
# workers. The caller's BPPARAM is never modified: BiocParallelParam objects
# have reference semantics, so resizing it (bpworkers<-) would change the
# user's object for later calls and, for an already-started cluster, leave its
# reported worker count out of step with the running workers.
#
# The files are passed to bplapply() directly, so BiocParallel's own task
# settings apply, except under a cap (`bp_workers` below both the worker count
# and the number of files; auto_threads = TRUE can ask for one):
# - a MulticoreParam that is not running is replaced by a copy resized to
#   `bp_workers` workers;
# - a SnowParam that is not running is started with only the workers needed
#   (also without a cap, when there are fewer files than workers) and stopped
#   again on exit;
# - otherwise (a running cluster, or another kind of BPPARAM) the files are
#   split into `bp_workers` groups and each task processes its group in turn;
#   an error then stops its group, and bptry() returns per-group results.
.bamscale_apply_files <- function(files, FUN, BPPARAM = NULL, bp_workers = NULL) {
    n_files <- length(files)
    workers_target <- 1L
    n_bp <- 1L
    if (!is.null(BPPARAM)) {
        n_bp <- .bamscale_bpparam_workers(BPPARAM)
        workers_target <- suppressWarnings(as.integer(bp_workers))
        if (length(workers_target) != 1L || is.na(workers_target) || workers_target < 1L) {
            workers_target <- n_bp
        }
        workers_target <- min(workers_target, n_bp, n_files)
    }

    # Processed in this process when `BPPARAM` is NULL, and when there is only
    # one file: nothing can be spread across workers then, and reading it here
    # keeps the warnings the reader raises -- a missing end-of-file block, an
    # ignored `yieldSize` -- which a forked BiocParallel worker swallows, as
    # well as sparing a fork of the whole session.
    # With more than one file, a param that resolves to a single worker --
    # SerialParam(), MulticoreParam(1), or any param that auto_threads capped
    # to one -- still goes through bplapply(), because a caller who passed a
    # BPPARAM asked for BiocParallel's error contract: stop.on.error, logging,
    # and per-task results from bptry(). Short-circuiting to lapply() on the
    # worker count dropped all three, so one damaged file threw away every
    # other file's result, while the same call with two workers recovered them.
    if (is.null(BPPARAM) || n_files <= 1L) {
        out <- lapply(files, FUN)
    } else {
        cap_needed <- workers_target < min(n_bp, n_files)
        is_snow <- methods::is(BPPARAM, "SnowParam")
        is_multicore <- methods::is(BPPARAM, "MulticoreParam")
        # Use only `workers_target` workers of a param that is not running,
        # without changing the caller's object:
        # - a MulticoreParam (capped runs only) is replaced by a resized copy,
        #   so BiocParallel keeps its fork-per-task path (with the default
        #   bpfallback = TRUE), which needs no sockets and also works inside
        #   forked workers;
        # - a SnowParam would have every worker started by bplapply(), so start
        #   only the ones needed, and stop them again on exit.
        started_here <- FALSE
        bp_use <- BPPARAM
        if (is_snow && !BiocParallel::bpisup(BPPARAM) &&
            workers_target < n_bp && (cap_needed || !is_multicore)) {
            if (is_multicore) {
                bp_use <- BPPARAM$copy()
                BiocParallel::bpworkers(bp_use) <- workers_target
            } else {
                BiocParallel::bpstart(BPPARAM, lenX = workers_target)
                on.exit(BiocParallel::bpstop(BPPARAM), add = TRUE)
            }
            started_here <- TRUE
        }

        if (cap_needed && !started_here) {
            # Round-robin assignment keeps each task's share within one file
            # of the others; results are put back in input order below.
            groups <- split(seq_len(n_files), rep_len(seq_len(workers_target), n_files))
            res <- BiocParallel::bplapply(
                groups, .bamscale_run_file_group,
                files = files, file_fun = FUN,
                BPPARAM = BPPARAM
            )
            out <- vector("list", n_files)
            for (g in seq_along(groups)) {
                out[groups[[g]]] <- res[[g]]
            }
        } else {
            out <- BiocParallel::bplapply(files, FUN, BPPARAM = bp_use)
        }
    }

    if (length(files) == 1L) {
        return(out[[1L]])
    }

    names(out) <- names(files)
    out
}

# One naming rule for every input container: a name the caller gave is kept,
# and anything missing or empty falls back to the file's basename. The
# character and BamFileList paths used to disagree -- one kept an empty name,
# so the element could not be reached by name, and the other threw away every
# name as soon as one was empty.
.bamscale_file_names <- function(nm, paths) {
    base <- basename(paths)
    if (is.null(nm)) {
        return(base)
    }
    nm <- as.character(nm)
    length(nm) <- length(paths)
    blank <- is.na(nm) | !nzchar(nm)
    nm[blank] <- base[blank]
    nm
}

.bamscale_normalize_files <- function(file) {
    if (is.character(file)) {
        if (length(file) < 1L || any(!nzchar(file))) {
            stop("`file` must contain non-empty BAM paths", call. = FALSE)
        }
        if (any(!file.exists(file))) {
            missing <- file[!file.exists(file)]
            stop("BAM file(s) not found: ", paste(missing, collapse = ", "), call. = FALSE)
        }
        # The names are taken before .bamscale_abs_path(), whose as.character()
        # drops them.
        nm <- names(file)
        file <- .bamscale_abs_path(file)
        names(file) <- .bamscale_file_names(nm, file)
        return(file)
    }

    if (methods::is(file, "BamFile")) {
        .bamscale_warn_yield_size(Rsamtools::yieldSize(file))
        p <- as.character(BiocGenerics::path(file))
        nm <- if (!is.null(names(file)) && nzchar(names(file)[1L])) names(file)[1L] else basename(p)
        if (!file.exists(p)) stop("BAM file not found: ", p, call. = FALSE)
        p <- .bamscale_abs_path(p)
        names(p) <- nm
        return(p)
    }

    if (methods::is(file, "BamFileList")) {
        .bamscale_warn_yield_size(Rsamtools::yieldSize(file))
        if (length(file) < 1L) {
            stop("`file` must contain non-empty BAM paths", call. = FALSE)
        }
        p <- vapply(file, function(x) as.character(BiocGenerics::path(x)), FUN.VALUE = character(1))
        nm <- .bamscale_file_names(names(file), p)
        if (any(!file.exists(p))) {
            missing <- p[!file.exists(p)]
            stop("BAM file(s) not found: ", paste(missing, collapse = ", "), call. = FALSE)
        }
        p <- .bamscale_abs_path(p)
        names(p) <- nm
        return(p)
    }

    stop("`file` must be character, BamFile, or BamFileList", call. = FALSE)
}

# A BamFile's yieldSize asks scanBam() and readGAlignments() to return only
# that many records. This reader has no record-count limit -- it reads a file
# in parallel across threads, so there is no single cursor to stop at -- and
# returns every record. Ignoring that quietly would make a yieldSize call look
# like it had worked, so it is reported, as the unsupported `param` settings
# are.
.bamscale_warn_yield_size <- function(ys) {
    ys <- suppressWarnings(as.numeric(ys))
    ys <- ys[!is.na(ys)]
    if (length(ys) > 0L && any(ys > 0)) {
        warning(
            "`yieldSize` is not supported here, and ignored: every record is ",
            "read. Use `param`'s `which` to read part of a file.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# Absolute form of input paths: '~' expanded and relative paths prefixed with
# the working directory, without following symbolic links. The C reader does
# not expand '~', and a BiocParallel worker may run in another directory.
.bamscale_abs_path <- function(p) {
    p <- path.expand(as.character(p))
    # A leading drive letter or backslash is absolute on Windows only: on a
    # POSIX filesystem "p:q.bam" and "\\back.bam" are ordinary relative names,
    # and leaving them alone handed a worker with a different working directory
    # a path it could not open.
    pattern <- if (.Platform$OS.type == "windows") {
        "^(/|\\\\|[A-Za-z]:)"
    } else {
        "^/"
    }
    rel <- !grepl(pattern, p)
    p[rel] <- file.path(getwd(), sub("^(\\./)+", "", p[rel]))
    p
}
.bamscale_empty_which <- function() {
    data.frame(
        seqname = character(),
        start = integer(),
        end = integer(),
        label = character(),
        stringsAsFactors = FALSE
    )
}

# `supports_which = FALSE` for the summary functions, which cannot restrict
# to regions. Settings that would change the result but are not implemented
# give a warning instead of being dropped silently.
.bamscale_parse_param <- function(param, supports_which = TRUE) {
    out <- list(
        min_mapq = 0L,
        flag_set = 0L,
        flag_unset = 0L,
        which = .bamscale_empty_which(),
        what = character(),
        tag = character()
    )

    if (is.null(param)) {
        return(out)
    }

    if (is.list(param) && !methods::is(param, "ScanBamParam")) {
        # Exact matching: `$` would partially match, so an unknown name such
        # as `tagFilter` would be read as `tag`.
        get <- function(nm) param[[nm, exact = TRUE]]
        if (!is.null(get("mapqFilter"))) out$min_mapq <- as.integer(get("mapqFilter"))
        if (!is.null(get("min_mapq"))) out$min_mapq <- as.integer(get("min_mapq"))

        if (!is.null(get("flag_set"))) out$flag_set <- as.integer(get("flag_set"))
        if (!is.null(get("flag_unset"))) out$flag_unset <- as.integer(get("flag_unset"))
        if (!is.null(get("flag"))) {
            # As in ScanBamParam(flag = ): the value of Rsamtools::scanBamFlag().
            masks <- .bamscale_scan_flag_masks(
                Rsamtools::bamFlag(Rsamtools::ScanBamParam(flag = get("flag")))
            )
            # Combined with any flag_set / flag_unset given alongside.
            out$flag_set <- bitwOr(out$flag_set, masks$set)
            out$flag_unset <- bitwOr(out$flag_unset, masks$unset)
        }

        if (!is.null(get("what"))) out$what <- as.character(get("what"))
        if (!is.null(get("tag"))) out$tag <- as.character(get("tag"))
        if (!is.null(get("which"))) out$which <- .bamscale_which_to_df(get("which"))
        known <- c("mapqFilter", "min_mapq", "flag_set", "flag_unset", "flag",
                   "what", "tag", "which")
        nms <- names(param)
        if (is.null(nms)) nms <- rep("", length(param))
        nms[!nzchar(nms)] <- "(unnamed)"
        .bamscale_warn_ignored_param(setdiff(nms, known), out, supports_which)
        return(out)
    }

    if (!methods::is(param, "ScanBamParam")) {
        stop("`param` must be NULL, ScanBamParam, or a compatible list", call. = FALSE)
    }

    out$min_mapq <- as.integer(Rsamtools::bamMapqFilter(param))
    out$what <- as.character(Rsamtools::bamWhat(param))
    out$tag <- as.character(Rsamtools::bamTag(param))

    flag <- Rsamtools::bamFlag(param, asInteger = TRUE)
    masks <- .bamscale_scan_flag_masks(flag)
    out$flag_set <- masks$set
    out$flag_unset <- masks$unset

    out$which <- .bamscale_which_to_df(Rsamtools::bamWhich(param))

    ignored <- character()
    if (length(Rsamtools::bamTagFilter(param)) > 0L) {
        ignored <- c(ignored, "tagFilter")
    }
    if (isTRUE(Rsamtools::bamSimpleCigar(param))) {
        ignored <- c(ignored, "simpleCigar")
    }
    if (isTRUE(Rsamtools::bamReverseComplement(param))) {
        ignored <- c(ignored, "reverseComplement")
    }
    .bamscale_warn_ignored_param(ignored, out, supports_which)
    out
}

.bamscale_warn_ignored_param <- function(ignored, parsed, supports_which) {
    if (!isTRUE(supports_which) && nrow(parsed$which) > 0L) {
        ignored <- c(ignored, "which")
    }
    if (length(ignored) > 0L) {
        warning(
            "`param` setting", if (length(ignored) > 1L) "s",
            " not supported here, and ignored: ",
            paste0("`", ignored, "`", collapse = ", "),
            call. = FALSE
        )
    }
    invisible(NULL)
}

.bamscale_scan_flag_masks <- function(flag_obj) {
    # Rsamtools stores a flag filter as the pair (keep0, keep1): a record whose
    # FLAG is `f` is kept when every bit that is set in `f` is also set in
    # keep1, and every bit that is clear in `f` is set in keep0. Reading the
    # filter in its logical form instead -- TRUE / FALSE / NA per named bit --
    # cannot express all four keep0 x keep1 states: a bit that is forbidden
    # both set and clear, which no record can satisfy, looks the same as a bit
    # that must be clear. A filter built by hand that way kept every record
    # whose bit was clear, where scanBam() correctly returned none.
    #
    # Taken as integers the two masks translate exactly: a bit absent from
    # keep0 must be set, and a bit absent from keep1 must be clear. A bit
    # absent from both lands in both masks, and the reader's own tests --
    # (flag & set) == set and (flag & unset) == 0 -- then reject every record,
    # which is the right answer.
    keep <- NULL
    if (is.numeric(flag_obj) && length(flag_obj) == 2L) {
        keep <- as.integer(flag_obj)
    }
    if (!is.null(keep) && !anyNA(keep)) {
        bits <- 0xFFFL   # the twelve FLAG bits Rsamtools names
        return(list(
            set = bitwAnd(bitwNot(keep[[1L]]), bits),
            unset = bitwAnd(bitwNot(keep[[2L]]), bits)
        ))
    }

    # Fall back to the named-logical form for anything else.
    bit_map <- c(
        isPaired = 0x1L,
        isProperPair = 0x2L,
        isUnmappedQuery = 0x4L,
        hasUnmappedMate = 0x8L,
        isMinusStrand = 0x10L,
        isMateMinusStrand = 0x20L,
        isFirstMateRead = 0x40L,
        isSecondMateRead = 0x80L,
        isNotPrimaryRead = 0x100L,
        isSecondaryAlignment = 0x100L,
        isNotPassingQualityControls = 0x200L,
        isDuplicateRead = 0x400L,
        isDuplicate = 0x400L,
        isSupplementaryAlignment = 0x800L
    )

    set_mask <- 0L
    unset_mask <- 0L

    for (nm in intersect(names(flag_obj), names(bit_map))) {
        val <- flag_obj[[nm]]
        if (length(val) != 1L || is.na(val)) next

        if (isTRUE(val)) {
            set_mask <- bitwOr(set_mask, bit_map[[nm]])
        } else if (identical(val, FALSE)) {
            unset_mask <- bitwOr(unset_mask, bit_map[[nm]])
        }
    }

    list(set = as.integer(set_mask), unset = as.integer(unset_mask))
}

.bamscale_which_to_df <- function(which_obj) {
    if (is.null(which_obj) || length(which_obj) == 0L) {
        return(.bamscale_empty_which())
    }

    if (is.data.frame(which_obj)) {
        req <- c("seqname", "start", "end")
        if (!all(req %in% names(which_obj))) {
            stop("`which` data.frame must contain seqname/start/end columns", call. = FALSE)
        }
        # No ranges at all means no restriction, as in Rsamtools.
        if (nrow(which_obj) == 0L) {
            return(.bamscale_empty_which())
        }
        out <- data.frame(
            seqname = as.character(which_obj$seqname),
            start = as.integer(which_obj$start),
            end = as.integer(which_obj$end),
            label = if ("label" %in% names(which_obj)) as.character(which_obj$label) else NA_character_,
            stringsAsFactors = FALSE
        )
    } else if (methods::is(which_obj, "GenomicRanges")) {
        label <- names(which_obj)
        if (is.null(label)) label <- rep(NA_character_, length(which_obj))
        out <- data.frame(
            seqname = as.character(GenomicRanges::seqnames(which_obj)),
            start = as.integer(IRanges::start(which_obj)),
            end = as.integer(IRanges::end(which_obj)),
            label = as.character(label),
            stringsAsFactors = FALSE
        )
    } else if (methods::is(which_obj, "IntegerRangesList")) {
        n_per <- as.integer(IRanges::elementNROWS(which_obj))
        if (sum(n_per) == 0L) {
            return(.bamscale_empty_which())
        }
        nms <- names(which_obj)
        if (is.null(nms) || any(is.na(nms[n_per > 0L]) | !nzchar(nms[n_per > 0L]))) {
            stop("`which` ranges must be named by sequence (seqnames)", call. = FALSE)
        }
        unlisted <- BiocGenerics::unlist(which_obj, use.names = FALSE)
        out <- data.frame(
            seqname = rep(nms, times = n_per),
            start = as.integer(IRanges::start(unlisted)),
            end = as.integer(IRanges::end(unlisted)),
            label = NA_character_,
            stringsAsFactors = FALSE
        )
    } else {
        stop("Unsupported `which` type. Use GRanges, IntegerRangesList, or data.frame", call. = FALSE)
    }

    if (anyNA(out$seqname) || anyNA(out$start) || anyNA(out$end)) {
        stop("`which` contains ranges with a missing sequence, start or end", call. = FALSE)
    }
    # As in IRanges: end >= start - 1 (end == start - 1 is a zero-width range).
    if (any(out$end < out$start - 1L)) {
        stop("`which` contains ranges whose end is less than start - 1", call. = FALSE)
    }
    missing_label <- is.na(out$label) | !nzchar(out$label)
    out$label[missing_label] <- paste0(
        out$seqname[missing_label], ":", out$start[missing_label], "-", out$end[missing_label]
    )
    # One batch / label per range, as in Rsamtools, even for repeated labels.
    out$label <- make.unique(out$label)
    out
}

.bamscale_decode_tag_sentinel <- function(df, tag_names) {
    if (length(tag_names) == 0L) return(df)
    for (tg in intersect(tag_names, names(df))) {
        # Numeric tags (e.g. NM:i, an f tag) come back from the reader as native
        # integer/double columns and never carry the NA sentinel; only character
        # tag columns (A/Z/H/B) need sentinel-to-NA decoding.
        values <- df[[tg]]
        if (is.character(values)) {
            values[values == .bamscale_tag_na_sentinel] <- NA_character_
            df[[tg]] <- values
        }
    }
    df
}

# Attributes the C++ reader puts on its frame for this file's own use: the
# header's sequence names and lengths (needed to build a GAlignments seqinfo),
# the sentinel that marks an absent tag, and the path read. None of them belong
# to the result, and `bam_file` would hand the caller an absolute path they
# never asked for. `[` drops them, so only the whole-frame shortcut had to.
.bamscale_internal_attrs <- c(
    "seqnames_header", "seqlengths_header", "tag_na_sentinel", "bam_file"
)

.bamscale_drop_internal_attrs <- function(df) {
    for (a in .bamscale_internal_attrs) {
        if (!is.null(attr(df, a, exact = TRUE))) attr(df, a) <- NULL
    }
    df
}

.bamscale_select_output_df <- function(df, keep) {
    if (identical(keep, names(df))) {
        return(.bamscale_drop_internal_attrs(df))
    }
    df[, keep, drop = FALSE]
}

.bamscale_build_galignments_seqinfo <- function(seqlevels, raw_df) {
    if (length(seqlevels) == 0L) {
        return(methods::slot(GenomicAlignments::GAlignments(), "seqinfo"))
    }

    # Reuse the BAM-header sequence lengths the C++ reader attaches to `raw_df`
    # (`seqnames_header` / `seqlengths_header`). Without them the GAlignments
    # carries NA seqlengths, so coverage() extends each seqlevel only to its max
    # end (diverging from readGAlignments()) and export.bw() would write
    # truncated chromosome sizes.
    header_names <- attr(raw_df, "seqnames_header")
    header_lens <- attr(raw_df, "seqlengths_header")
    seqlen <- rep(NA_integer_, length(seqlevels))
    if (!is.null(header_names) && !is.null(header_lens)) {
        seqlen <- as.integer(header_lens[match(seqlevels, as.character(header_names))])
    }
    GenomeInfoDb::Seqinfo(seqnames = as.character(seqlevels), seqlengths = seqlen)
}

# `seq` and `qual` arrive as Biostrings objects whose letters all live in one
# shared pool, and subsetting one keeps the whole pool and records an offset
# into it. The letters are then right but the object is not identical() to the
# one scanBam() or readGAlignments() returns for the same records, because
# theirs was built from those records alone: a batch after the first starts at
# a non-zero offset, and comparing the two with identical() -- which compares
# the pool, not just the letters -- says they differ. XVector::compact() drops
# the unused part of the pool, which makes the subset identical to a freshly
# built object (verified for DNAStringSet, PhredQuality, the empty set, and
# named sets). Any other column is returned unchanged.
.bamscale_compact_xvector <- function(x) {
    if (methods::is(x, "XVectorList") || methods::is(x, "XVector")) {
        return(XVector::compact(x))
    }
    x
}

.bamscale_subset_metadata <- function(df, idx, cols) {
    if (length(cols) == 0L) {
        return(S4Vectors::make_zero_col_DFrame(length(idx)))
    }

    vals <- lapply(cols, function(nm) .bamscale_compact_xvector(df[[nm]][idx]))
    names(vals) <- cols
    out <- do.call(S4Vectors::DataFrame, c(vals, list(check.names = FALSE)))
    rownames(out) <- NULL
    out
}

.bamscale_format_output <- function(
    selected_df,
    raw_df,
    as = "DataFrame",
    use.names = FALSE,
    selected_names = names(selected_df),
    what = character(),
    tag = character(),
    tag_requested = tag,
    with.which_label = FALSE,
    split_scan_by_which = FALSE,
    which_df = .bamscale_empty_which(),
    strandMode = 1L
) {
    if (identical(as, "data.frame")) {
        return(selected_df)
    }

    if (identical(as, "DataFrame")) {
        return(S4Vectors::DataFrame(selected_df, check.names = FALSE))
    }

    if (identical(as, "GAlignments")) {
        return(.bamscale_as_galignments(
            selected_df,
            raw_df,
            use.names = use.names,
            selected_names = selected_names,
            mcol_names = unique(c(
                what, tag, if (isTRUE(with.which_label)) "which_label"
            )),
            which_labels = which_df$label
        ))
    }

    if (identical(as, "GAlignmentPairs")) {
        # The mcols of each mate hold the requested fields and tags that are
        # not alignment slots (as for as = "GAlignments").
        # As for as = "GAlignments": the slot fields stay as metadata columns
        # too, which is what readGAlignmentPairs() returns.
        mcol_names <- unique(c(
            what, tag, if (isTRUE(with.which_label)) "which_label"
        ))
        return(.bamscale_as_galignment_pairs(
            selected_df,
            raw_df,
            use.names = use.names,
            selected_names = selected_names,
            mcol_names = mcol_names,
            which_labels = which_df$label,
            strandMode = strandMode
        ))
    }

    if (identical(as, "scanBam")) {
        return(.bamscale_as_scanbam(
            selected_df,
            what = what,
            tag = tag_requested,
            split_by_which = split_scan_by_which,
            which_df = which_df,
            with.which_label = with.which_label
        ))
    }

    stop("Unsupported `as`: ", as, call. = FALSE)
}

.bamscale_as_scanbam <- function(selected_df, what, tag, split_by_which = FALSE, which_df = .bamscale_empty_which(), with.which_label = FALSE) {
    df <- as.data.frame(selected_df, stringsAsFactors = FALSE)

    if (isTRUE(split_by_which)) {
        labels <- as.character(which_df$label)
        if (length(labels) == 0L) {
            labels <- character()
        }

        if ("which_label" %in% names(df) && nrow(df) > 0L) {
            by_label <- split(seq_len(nrow(df)), df$which_label, drop = TRUE)
        } else {
            by_label <- list()
        }

        batches <- vector("list", length(labels))
        for (i in seq_along(labels)) {
            idx <- by_label[[labels[[i]]]]
            if (is.null(idx)) idx <- integer()
            batches[[i]] <- idx
        }
        names(batches) <- labels
    } else if (nrow(df) == 0L) {
        batches <- list(integer())
    } else {
        batches <- list(seq_len(nrow(df)))
    }

    fields <- unique(as.character(what))
    # with.which_label was honoured by the four other output modes and silently
    # dropped here, even though the column had been read: a batch holds what
    # was asked for, and which_label was asked for.
    if (isTRUE(with.which_label) && "which_label" %in% names(df)) {
        fields <- unique(c(fields, "which_label"))
    }
    # Repeats are kept: scanBam() returns one element per requested tag.
    tags <- as.character(tag)

    out <- vector("list", length(batches))
    nms <- names(batches)
    for (i in seq_along(batches)) {
        idx <- batches[[i]]
        rec <- list()

        for (field in fields) {
            if (field %in% names(df)) {
                # Each batch owns its letters, as scanBam()'s does; see
                # .bamscale_compact_xvector().
                rec[[field]] <- .bamscale_compact_xvector(df[[field]][idx])
            } else {
                rec[[field]] <- .bamscale_empty_field(field, length(idx))
            }
        }

        if (length(tags) > 0L) {
            tag_list <- stats::setNames(vector("list", length(tags)), tags)
            for (ti in seq_along(tags)) {
                tg <- tags[[ti]]
                values <- if (tg %in% names(df)) {
                    df[[tg]][idx]
                } else {
                    rep(NA, length(idx))
                }
                # Rsamtools::scanBam() returns NULL, not a column of NA, for a
                # tag no record carries. The reader reports such a tag as a
                # logical column, since an absent tag has no type (see
                # TagColumn::finalize in src/bamscale.cpp), so testing the type
                # distinguishes it from a tag that is present and whose values
                # happen all to be NA -- an `i` tag holding INT32_MIN, say --
                # which keeps its column and its type.
                if (is.logical(values) && all(is.na(values))) values <- NULL
                tag_list[ti] <- list(values)
            }
            rec$tag <- tag_list
        }

        rec <- .bamscale_scanbam_biostrings(rec)
        out[[i]] <- rec
    }

    if (is.null(nms)) {
        return(out)
    }
    names(out) <- nms
    out
}


.bamscale_scanbam_biostrings <- function(rec) {
    # On the compatible path the C++ reader now returns `seq`/`qual` already as
    # DNAStringSet/PhredQuality (built directly from the shared byte buffer), so
    # this conversion is a no-op there. It only fires as a fallback if a plain
    # character column reaches here (e.g. the ABI self-check demoted the reader).
    if ("seq" %in% names(rec) && !methods::is(rec$seq, "XStringSet")) {
        seq_vals <- as.character(rec$seq)
        seq_vals[is.na(seq_vals)] <- "N"
        rec$seq <- Biostrings::DNAStringSet(seq_vals)
    }

    if ("qual" %in% names(rec) && !methods::is(rec$qual, "XStringSet")) {
        qual_vals <- as.character(rec$qual)
        qual_vals[is.na(qual_vals)] <- "*"
        rec$qual <- Biostrings::PhredQuality(qual_vals)
    }

    rec
}

.bamscale_empty_field <- function(field, n) {
    char_fields <- c("qname", "rname", "strand", "cigar", "mrnm", "seq", "qual")
    int_fields <- c("flag", "pos", "qwidth", "mapq", "mpos", "isize")

    if (field %in% char_fields) {
        return(rep(NA_character_, n))
    }
    if (field %in% int_fields) {
        return(rep(NA_integer_, n))
    }
    rep(NA, n)
}

# Build a GAlignments from the compact slot payload returned by galignments_cpp.
# The C++ side already applied all filters (kept rows only, file order), computed
# maximal seqnames/strand runs (1-based codes into header order / c("+","-","*"))
# and materialised the cigar with a CHARSXP cache -- so this function only wraps
# slots: no which()/[idx] subsetting, no Rle() scan over n elements.
#
# Validity. GAlignments' validity method checks, per element: seqnames is an
# unnamed factor-Rle without NAs whose levels equal seqlevels(seqinfo); start is
# an unnamed integer without NAs; cigar is an unnamed character without NAs that
# parses as a CIGAR; strand is an unnamed factor-Rle without NAs and levels
# c("+", "-", "*"); names and mcols (like all slots) are parallel to the object;
# and (as a warning only) every alignment lies within its sequence.
# galignments_cpp() guarantees all of these by construction for every record it
# emits: seqnames codes come from a refID already checked to be in
# [0, n_targets), and the factor levels and the Seqinfo are built from the same
# header vector; start is BAM pos + 1 (NA only for a non-conforming pos that
# does not fit in an R integer, which is counted as out of bound); strand codes
# are 1 or 2; all columns get exactly one entry per kept record. What it cannot
# guarantee by construction -- a CIGAR with an op code above 8 or a zero-length
# op (which the validity method may reject), and an out-of-bound alignment -- it
# counts per record, and any non-zero count sends the object through
# validObject(), so an invalid object is never returned and out-of-bound
# alignments warn as with readGAlignments(). The O(n) R-side
# re-check (~13% of read time on a 47M-alignment BAM) is skipped only when the
# C++ pass has shown it would succeed. The object is assembled from a valid
# prototype by ordinary slot assignment, which checks each slot's class.
# options(BamScaleR.ga_fastpath = FALSE) selects the generic path, which uses
# the validating constructor unconditionally.
.bamscale_ga_from_payload <- function(payload, what_final, use.names = FALSE) {
    lv <- as.character(payload$seqnames_header)
    sq <- S4Vectors::Rle(
        values = structure(
            as.integer(payload$seqnames_runval),
            levels = lv,
            class = "factor"
        ),
        lengths = as.integer(payload$seqnames_runlen)
    )
    st <- S4Vectors::Rle(
        values = structure(
            as.integer(payload$strand_runval),
            levels = c("+", "-", "*"),
            class = "factor"
        ),
        lengths = as.integer(payload$strand_runlen)
    )
    si <- GenomeInfoDb::Seqinfo(
        seqnames = lv,
        seqlengths = as.integer(payload$seqlengths_header)
    )

    n <- as.integer(payload$n)
    mcn <- setdiff(what_final, c("rname", "pos", "cigar", "strand"))
    mc <- if (length(mcn) == 0L) {
        S4Vectors::make_zero_col_DFrame(n)
    } else {
        methods::new("DFrame", listData = payload$mcols[mcn], nrows = n)
    }

    nm <- if (isTRUE(use.names) && !is.null(payload$mcols$qname)) {
        as.character(payload$mcols$qname)
    } else {
        NULL
    }

    ga <- methods::new("GAlignments")
    ga@NAMES <- nm
    ga@seqnames <- sq
    ga@start <- as.integer(payload$start)
    ga@cigar <- as.character(payload$cigar)
    ga@strand <- st
    ga@elementMetadata <- mc
    ga@seqinfo <- si

    needs_check <- !identical(as.numeric(payload$n_nonstandard_cigar), 0) ||
        !identical(as.numeric(payload$n_out_of_bound), 0)
    if (needs_check) {
        methods::validObject(ga)
    }
    ga
}

# readGAlignments() returns which_label as a factor Rle whose levels are every
# range label, in range order, whether or not a range matched anything. The
# reader hands the labels up as a character vector, so the two alignment modes
# convert here; the frame-shaped outputs keep the character column, which is
# what a data.frame holds.
.bamscale_which_label_rle <- function(x, which_labels) {
    S4Vectors::Rle(factor(as.character(x), levels = as.character(which_labels)))
}

.bamscale_as_galignments <- function(selected_df, raw_df, use.names = FALSE, selected_names = names(selected_df), row_index = NULL, mcol_names = NULL, which_labels = character()) {
    required <- c("rname", "pos", "cigar", "strand")
    if (!all(required %in% selected_names)) {
        stop(
            "`as='GAlignments'` requires fields: ",
            paste(required, collapse = ", "),
            ". Add them to `what`.",
            call. = FALSE
        )
    }

    rname_col <- selected_df$rname
    idx <- if (is.null(row_index)) {
        which(!is.na(selected_df$pos) & !is.na(rname_col))
    } else {
        as.integer(row_index)
    }

    selected_names <- intersect(selected_names, names(selected_df))
    # readGAlignments() keeps every field of `what` as a metadata column, the
    # four that also fill slots included: `what = c("rname", "pos")` gives two
    # metadata columns there, where dropping them gave none here and
    # mcols(x)$pos was NULL. `mcol_names` is the caller's own request; without
    # one, fall back to the fields that are not slots, which is what the
    # internal callers that fill slots from added fields need.
    extra_names <- if (is.null(mcol_names)) {
        setdiff(selected_names, c("rname", "pos", "cigar", "strand"))
    } else {
        intersect(mcol_names, names(selected_df))
    }
    header_seqnames <- attr(raw_df, "seqnames_header")

    # `rname` arrives from the C++ reader as a factor whose levels are the BAM
    # header chromosome names; reuse those codes directly instead of rebuilding
    # the factor from a re-materialised character vector.
    rname_sub <- rname_col[idx]
    if (!is.null(header_seqnames)) {
        seqlevels <- as.character(header_seqnames)
    } else if (is.factor(rname_sub)) {
        seqlevels <- levels(rname_sub)
    } else {
        seqlevels <- unique(as.character(rname_sub))
    }
    if (is.factor(rname_sub) && identical(levels(rname_sub), seqlevels)) {
        seq_rle <- S4Vectors::Rle(rname_sub)
    } else {
        seq_rle <- S4Vectors::Rle(factor(as.character(rname_sub), levels = seqlevels))
    }

    # `strand` is likewise a factor with levels c("+", "-", "*") from the reader.
    strand_sub <- selected_df$strand[idx]
    if (is.factor(strand_sub) && identical(levels(strand_sub), c("+", "-", "*"))) {
        strand_rle <- S4Vectors::Rle(strand_sub)
    } else {
        strand_vals <- as.character(strand_sub)
        strand_vals[is.na(strand_vals) | !nzchar(strand_vals)] <- "*"
        strand_rle <- S4Vectors::Rle(factor(strand_vals, levels = c("+", "-", "*")))
    }

    ga_args <- list(
        Class = "GAlignments",
        seqnames = seq_rle,
        start = as.integer(selected_df$pos[idx]),
        cigar = as.character(selected_df$cigar[idx]),
        strand = strand_rle,
        NAMES = NULL,
        seqinfo = .bamscale_build_galignments_seqinfo(seqlevels, raw_df)
    )
    ga_args$elementMetadata <- .bamscale_subset_metadata(selected_df, idx, extra_names)
    if ("which_label" %in% colnames(ga_args$elementMetadata)) {
        ga_args$elementMetadata$which_label <- .bamscale_which_label_rle(
            ga_args$elementMetadata$which_label, which_labels
        )
    }
    ga <- do.call(methods::new, ga_args)

    if (isTRUE(use.names) && "qname" %in% names(selected_df)) {
        names(ga) <- as.character(selected_df$qname[idx])
    }

    ga
}

.bamscale_as_galignment_pairs <- function(selected_df, raw_df, use.names = FALSE,
                                          selected_names = names(selected_df),
                                          mcol_names = character(),
                                          which_labels = character(),
                                          strandMode = 1L) {
    required <- c("qname", "flag", "rname", "pos", "cigar", "strand", "mrnm", "mpos")
    if (!all(required %in% selected_names)) {
        stop(
            "`as='GAlignmentPairs'` requires fields: ",
            paste(required, collapse = ", "),
            ". Add them to `what`.",
            call. = FALSE
        )
    }

    # Single-end and unmapped records cannot be paired; they are dropped
    # silently, as readGAlignmentPairs() drops them.
    flag <- as.integer(selected_df$flag)
    mapped <- !is.na(selected_df$pos) & !is.na(selected_df$rname)
    paired <- bitwAnd(flag, 0x1L) != 0L
    idx_keep <- which(mapped & paired)

    # Mates are matched by GenomicAlignments::makeGAlignmentPairs() (through
    # findMateAlignment()): on the read name, each record's position against
    # its mate's mate reference and position (mrnm, mpos), the strand,
    # first/last, proper-pair and secondary flags. Records without a mate in
    # the input, and ambiguous ones, are dropped.
    mcol_names <- intersect(mcol_names, names(selected_df))
    ga <- .bamscale_as_galignments(
        selected_df,
        raw_df,
        use.names = FALSE,
        selected_names = unique(c(
            "rname", "pos", "cigar", "strand", "flag", "mrnm", "mpos", mcol_names
        )),
        row_index = idx_keep,
        # The pairing below needs flag, mrnm and mpos whether or not the caller
        # asked for them, so the intermediate carries them as metadata columns
        # and makeGAlignmentPairs()'s own `use.mcols` keeps only the requested
        # ones in the result.
        mcol_names = unique(c("flag", "mrnm", "mpos", mcol_names)),
        which_labels = which_labels
    )
    names(ga) <- as.character(selected_df$qname[idx_keep])

    pairs <- GenomicAlignments::makeGAlignmentPairs(
        ga,
        use.names = isTRUE(use.names),
        use.mcols = mcol_names,
        strandMode = strandMode
    )

    # Order the pairs as readGAlignmentPairs() does, by the position of the
    # first mate. (Pairs whose first mates start at the same position keep the
    # order makeGAlignmentPairs() gives them, which can differ from
    # readGAlignmentPairs().)
    f <- GenomicAlignments::first(pairs)
    o <- order(
        as.integer(GenomicAlignments::seqnames(f)),
        GenomicAlignments::start(f)
    )
    pairs <- pairs[o]

    # Reordering the pairs reorders each mate's metadata columns, and a
    # reordered Biostrings column keeps the whole shared pool behind it, so a
    # `seq` or `qual` column would hold the right letters in an object that is
    # not identical() to readGAlignmentPairs()'s. The mates are reached through
    # the slots because GAlignmentPairs offers no setter for them; see
    # .bamscale_compact_xvector().
    for (side in c("first", "last")) {
        mate <- methods::slot(pairs, side)
        mc <- S4Vectors::mcols(mate)
        if (ncol(mc) > 0L) {
            for (cn in names(mc)) mc[[cn]] <- .bamscale_compact_xvector(mc[[cn]])
            S4Vectors::mcols(mate) <- mc
            methods::slot(pairs, side) <- mate
        }
    }
    pairs
}
