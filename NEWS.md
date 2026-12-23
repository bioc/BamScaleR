# BamScaleR 0.99.8

This release is the result of enumerating the package's argument surface rather
than sampling it: every `what` field against every output mode, every tag type
at every offset in a record, every flag bit in both polarities, `which` ranges
against the records a range can select, and BAM headers and records damaged in
each of the ways the format allows. A second sweep then took the axes the first
had left alone -- parallelism across files, what counts as a file argument,
compound `param` settings, the bigWig writer's own arguments, `GAlignmentPairs`
in depth, the decoders called as functions, the summaries under a `param`, and
the metadata a value comparison does not see. Each defect below was found that
way, and each has a named regression test in
`tests/testthat/test-regression-fixes.R`.

## Bug fixes

A fourth defect in ompBAM 1.16.0, of the same kind as the three corrected in
0.99.7 -- a wrong answer with no error and no warning:

* A tag stored as a signed byte (`c`), which is how htslib stores a small
  integer, was read from the wrong place in any record over about 55 bases:
  `pbam1_t::tagVal_c()` holds the offset of the value in an `int8_t`, where
  every other type's getter holds it in a `uint32_t`, so the offset wrapped and
  the function returned whichever byte it then landed on. bowtie2 writes its
  alignment scores `AS` and `XS` as `c` for the usual magnitudes, so both were
  wrong for every read of ordinary length. BamScaleR now computes the address
  itself from `pbam1_t::p_tagVal()`, so no part of ompBAM had to be replaced.

Reading a damaged or unusual BAM. Each of these crashed the session, ran
without end, or returned records assembled from the wrong bytes:

* A header declaring more reference sequences, or a longer header text, than
  the file holds is now an error naming the file. A `l_text` of `0xFFFFFFF0`
  read off the end of the decompression buffer (`SIGSEGV`); an `n_ref` of
  `0xFFFFFFFF` allocated a name per declared sequence until the machine was out
  of memory (no end, past 6.7 GB resident); a header truncated inside the
  reference list returned no records and invented the missing names.
* A reference name of up to the 1,000 characters SAM allows no longer
  overflows a fixed buffer in the header reader, which aborted the session
  (`SIGABRT`).
* A header with a repeated `@SQ` `SN`, or a reference longer than
  `.Machine$integer.max`, is now an error naming the file and the reference.
* A record naming a reference the header does not declare, or carrying an empty
  read name, is now an error. The first was read as mapped, giving `NA` `rname`
  and `pos` beside a real `strand`, `mapq` and `cigar` -- a row `scanBam()`
  never produces -- while the `GAlignments` path dropped it, so the two
  disagreed on how many records the file holds. The second had every field
  after the name read one byte early, which produced a CIGAR of `"167773878?"`
  and a `GAlignments` whose end preceded its start.
* A BAM whose header declares no reference sequence, which is what an aligner
  writes for a read set in which nothing aligned, is now read. ompBAM rejected
  such a header, so the file could not be read at all. `bam_coverage()` returns
  an empty `RleList` for it, `mapq_dist()` and `fragment_sizes()` return no
  row, and `bam_coverage_bigwig()` is an error, since a bigWig declares its
  references in its header.
* A BAM with no BGZF end-of-file block, the mark of a truncated transfer, is
  now read as far as it goes with a warning naming the file, as `samtools` and
  `scanBam()` read it; it was a fatal error that returned nothing. The code
  that reported it also left the file descriptor open.

Fields, tags and filters, against `Rsamtools::scanBam()` and
`GenomicAlignments::readGAlignments()`:

* A `which` range now selects a record that is unmapped but stored at a
  reference position -- what a writer does with the unmapped mate of a mapped
  read. The interval test used the position the record reports, which is `NA`
  for such a record, so all of them were dropped: 17 of the 727 records that
  `samtools view -c` counts in Rsamtools' `ex1.bam` over `seq1:1-800`.
  `bam_count()` applied the same test. The note in `?bam_read` that said such
  records are not returned is corrected.
* The columns of `as = "scanBam"`, `"data.frame"` and `"DataFrame"` output now
  come in `Rsamtools::scanBamWhat()` order however `what` listed them, as
  `scanBam()` returns them. They followed the order of the request, so a result
  could not be bound to or compared with one from `scanBam()` without
  reordering, and a caller reading a field by position got a different one.
* A `GAlignments` or `GAlignmentPairs` result now carries every field of `what`
  as a metadata column, `rname`, `strand`, `pos` and `cigar` included, as
  `readGAlignments()` returns them for the same `what`. The four that also fill
  slots were dropped.
* A tag that no record carries is now a logical column of `NA`, as
  `readGAlignments()` returns it, rather than a character column: a tag's type
  no longer depends on whether the file happens to carry it.
* A tag asked for more than once is now returned once per request in
  `as = "scanBam"` output, as `scanBam()` returns it; `unique()` was applied to
  the request, so the result came back one element short of `bamTag(param)`.
* A `tag` name that is not two characters is now an error, as it is in
  `Rsamtools::ScanBamParam()`.
* Flag filtering now reads the filter's `keep0`/`keep1` masks as integers. They
  were read back through the named logical form, which cannot express a bit
  that is forbidden both set and clear, so a mask built by hand could be read
  as its opposite; a mask no record can satisfy now selects nothing, as in
  `scanBam()`.
* The compact `seq` decoder now gives `-` for SAM's "same as reference" base
  (`=` in the file, nt16 code 0), as `scanBam()` does and as the compatible
  mode already did.
* `seq` and `qual` in a result with more than one `which` range, and in a
  `GAlignments` result, now hold only the records returned. Each was a subset
  view of the whole file's pool, so a batch was not `identical()` to
  `scanBam()`'s even where every letter agreed.
* `groupid` and `mate_status`, the two `scanBamWhat()` fields that are products
  of `Rsamtools`' own mate pairing rather than of the records, are now dropped
  with a warning instead of being returned as `NA`, so the whole of
  `scanBamWhat()` can be passed as `what`.
* An explicitly empty `what` with no `tag` now warns before this reader's
  default fields are read; it read them without saying so. `scanBam()` warns
  and returns nothing.
* A `Rsamtools::BamFile` or `BamFileList` carrying a `yieldSize` now warns that
  it is ignored. BamScaleR reads each file in one pass, so a `yieldSize` call
  that looked as though it had worked returned the whole file.

The vendored libBigWig writer, in `src/libBigWig/bwWrite.c`. Each fix is marked
`BAMSCALER FIX` at the point of the change:

* The whole-file maximum was wrong whenever the highest value occurred only in
  the first interval written: the running minimum and maximum were updated in
  one `if`/`else if`, so a value that lowered the minimum was never offered to
  the maximum test. A file with a single interval reported `DBL_MIN`
  (2.2e-308), the initial value, which is the number a genome browser then
  autoscales the track to; the initial maximum is now `-DBL_MAX`.
* A zoom record's sum and sum-of-squares were written only when the next record
  replaced it, so the last record of every zoom buffer kept zeros. A mean read
  from a zoom level came back 0.
* The chromosome B+ tree's keys are now sorted by name, as a reader that
  binary-descends the tree requires, while each key keeps its own reference id.
  They were written in the BAM header's order, which is the aligner's. The tree
  holds at most 32,767 keys per node, so a file with more references than that
  gains a level and the order starts to matter: with names in descending order,
  a reader found 1 of 6 probe contigs. Files of up to 65,535 references are now
  read back whole.
* `writeChromList()` leaked its key buffer on every error path; its 25 early
  returns now run one cleanup.

A bigWig of a BAM with no covered base -- an empty BAM, one whose records are
all unmapped, or a `param` that removed every record -- was written without a
data block, and so without an R-tree index, while reporting success. No
kent-derived reader will open such a file ("not a chromosome id r-tree index
file"), `rtracklayer::import()` included. One zero-valued interval now gives it
an index, and it imports as all-zero coverage, which is what
`rtracklayer::export.bw(bam_coverage(file), out)` writes for the same input.

Two further defects of this package's own:

* A request for every column took a shortcut that returned the raw frame as it
  stood, so four of the reader's own attributes reached the caller --
  `seqnames_header`, `seqlengths_header`, `tag_na_sentinel`, and `bam_file`,
  the absolute path of the BAM.
* `fragment_sizes()` allocated its histogram per thread before reading any
  record, so `max_fragment = 1e8` over 4 threads asked for 3.7 GB without
  saying so. `max_fragment` is now checked, and a histogram over 1 GiB is an
  error naming the figure. `decode_compact_seq()` rejects a non-numeric
  `qwidth` rather than returning nonsense.

Output that differed from the standard readers, or that differed between this
package's own entry points:

* `which_label` is now a factor `Rle` for `as = "GAlignments"` and
  `as = "GAlignmentPairs"`, as `readGAlignments()` returns it, with every range
  label as a level in range order. It was a plain character metadata column, so
  `identical()` against `readGAlignments()` failed on the column's class alone
  even though every label agreed. The frame-shaped outputs keep a character
  column, which is what a `data.frame` holds.
* `as = "scanBam"` now returns `which_label` when `with.which_label = TRUE`.
  The four other output modes added it; the `scanBam` branch never passed the
  argument on, so the column it had already read was dropped before emission,
  with no warning.
* `bam_read()` gained `strandMode`, which `as = "GAlignmentPairs"` passes to
  `GenomicAlignments::makeGAlignmentPairs()`. It was hardcoded to `1`, so the
  other two conventions `readGAlignmentPairs()` accepts could only be had by
  assigning `strandMode()` after the fact.
* A `param` flag filter that contradicts the output mode is now an error naming
  the bit, where `readGAlignments()` and `readGAlignmentPairs()` report "BAM
  flag filters to combine are incompatible". `as = "GAlignments"` cannot hold an
  unmapped record and `as = "GAlignmentPairs"` cannot hold an unpaired one or
  one whose mate is unmapped, and the exclusion was applied without ever being
  reconciled against the caller's flag, so "your filter asks for records this
  mode cannot hold" and "the file has none of those reads" were
  indistinguishable: both returned a silent length-0 object.

Parallelism across files:

* A `BPPARAM` that resolves to a single worker -- `SerialParam()`,
  `MulticoreParam(1)`, or any param `auto_threads` capped to one worker -- now
  goes through `bplapply()` rather than `lapply()`. The short-circuit silently
  dropped BiocParallel's error contract: `BiocParallel::bptry()` returned
  nothing and `stop.on.error = FALSE` was inert, so one damaged file threw away
  every other file's result, while the identical call with two workers recovered
  them. `BPPARAM = NULL` remains the one documented serial path. This made
  `auto_threads = TRUE` change failure semantics, not just the thread/worker
  split, on any core budget where `threads >= cores`.

The bigWig writer's arguments:

* `n_zooms`, `compress_level`, `parallel` and `verbose` are now checked, as
  `threads` in the same signature already was. They reached C++ as plain ints
  with no validation, and `NA_INTEGER` is `INT_MIN`, so `NA` for either logical
  was taken as `TRUE` and an out-of-range compression level was silently
  discarded -- `compress_level` of `0`, `10`, `42` or `NA` all wrote
  byte-for-byte the default.
* `n_zooms` is now capped at 1,024. The bigWig header reserves 24 bytes for
  every level asked for, and `writeZoomLevels()` records only the levels the
  data can fill without reclaiming the rest, so an unbounded value padded the
  file: `n_zooms = 65535` turned a 626-byte track into 1.57 MB of mostly zeros,
  while 65536 -- above libBigWig's own cap, and so remapped to 10 -- gave the
  small file back.
* `outfile` may no longer be an index of an input BAM. The guard compared it
  against the input BAM paths only, so `paste0(bam, ".bai")` for
  `paste0(bam, ".bw")` silently overwrote a 208-byte index with a bigWig: the
  BAM still read, and every indexed query stopped working.
* `bam_coverage_bigwig()` returns a character vector for any number of files.
  Multi-file input returned a list of length-1 character vectors, so
  `file.exists()` on the function's own return value was an error for two files
  and worked for one.

What counts as a file argument:

* An empty `BamFileList` is refused, as `character(0)` already was. The
  character branch's length check had no counterpart in the `BamFileList`
  branch, so the same "no files" input errored from one container and returned
  a silent empty list from the other.
* A partially named input keeps the names given and fills the rest with the
  basename. A character vector kept the empty name, leaving an element that
  could not be reached by name, and a `BamFileList` discarded every name as
  soon as one was empty.
* A relative path whose first component looks like a Windows drive, such as
  `p:q.bam`, is made absolute on a POSIX filesystem, where it is an ordinary
  relative filename. The drive-letter branch of the regex classified it as
  absolute, so a worker running in another directory was handed a path it could
  not open -- the one thing the function exists to prevent.

The compact decoders, called as functions:

* `decode_compact_seq()` no longer overflows on `qwidth = .Machine$integer.max`.
  `(width + 1) / 2` is signed-integer overflow there: the byte count came out
  negative, the length guard passed, a 2 GB string was allocated, the decode
  loop ran zero times, and `Rf_mkCharLen()` failed about a minute later with an
  empty message, where every neighbouring width errored at once.
* `decode_compact_seq()` now requires exactly the `ceiling(qwidth / 2)` bytes
  the width calls for. A width smaller than the bytes stored returned a silent
  prefix -- the only input in the whole surface that gave unflagged
  wrong-length output -- so a frame whose `seq` and `seq_width` columns had been
  paired up wrongly decoded to truncated reads instead of failing.
* `decode_compact_seq()` checks that an element is `raw` whatever its width. The
  zero-width shortcut returned `""` before the type check, so a malformed list
  was only partly diagnosed: `list("x", "y")` with widths `c(0L, 4L)` reported
  the second element and silently accepted the first.

## Testing

* New `tests/testthat/test-regression-fixes.R`, with
  `tests/testthat/helper-damaged.R` and `tests/testthat/helper-bigwig.R`: one
  test per defect above. As in `test-correctness-vs-standard.R`, the expected
  value is whatever `Rsamtools` or `GenomicAlignments` returns for the same file
  and the same settings wherever a reference exists.
* The two documented departures that a reader is most likely to be caught by --
  `as = "GAlignmentPairs"` under a `which`, and a non-seekable input -- are
  pinned by tests of their own, with the numbers quoted in `?bam_read`, so that
  changing either behaviour fails a test rather than leaving the documentation
  behind.
* The damaged BAMs are built by reading a valid BAM's uncompressed byte stream,
  patching one field and recompressing with `Rsamtools::bgzip()`, so the suite
  still needs no external program.
* `helper-bigwig.R` reads a bigWig's own header -- its magic, its index offset
  and magic, its block count and its whole-file summary -- since several of the
  writer's defects were in the header and the index rather than in the
  intervals.
* `test-correctness-vs-standard.R` now compares `GAlignments` output over four
  further `what` orderings per file, and gives `readGAlignments()` the same
  `what` BamScaleR was given: several of its comparisons had asked the two
  readers for different fields, which is what hid the metadata-column defect
  above.

## Documentation

* `?bam_read` states: that `which` returns a record stored at a position
  whether or not it is mapped; that the scan-shaped outputs report fields in
  `scanBamWhat()` order while `GAlignments` metadata columns keep the order
  they were asked in; that every field of `what` becomes a metadata column;
  that `groupid` and `mate_status` are dropped; what the default `what` is and
  how it differs from `scanBam()`'s; that a tag name must be two characters and
  that a repeated tag is returned repeatedly; that an absent tag is a logical
  column; that a `yieldSize` is ignored; that a BAM with no `@SQ` line is read;
  what is reported for a damaged header or record and for a missing
  end-of-file block; which damage is not detected; that the compact decoder
  gives `-` for the `=` base; and why a `GAlignmentPairs` result carrying `seq`
  may not be `identical()` to `readGAlignmentPairs()`' while agreeing on every
  value.
* `?bam_read` records that a length-1 input returns one object rather than a
  list of one, where `scanBam()` returns a list.
* `?fragment_sizes` states how much memory `max_fragment` asks for.
* `?bam_read` now quantifies the `as = "GAlignmentPairs"` departure under a
  `which` and names its mechanism: `readGAlignmentPairs()` opens the file with
  `asMates = TRUE`, so htslib fetches the mate of every selected record even
  when that mate lies outside the ranges, and assembles the pairs one range at
  a time, returning a pair once per range that selected either mate. On
  `ex1.bam` restricted to `seq1:1-1000` it returns 493 pairs against this
  reader's 381. Mate rescue is not implemented here; the documentation now says
  so with the figures and points at `readGAlignmentPairs()` for work that needs
  it.
* `?bam_read` states that the file must be seekable, so a FIFO or a process
  substitution is refused, where `scanBam()` streams it.
* `?bam_read` states that `with.which_label` is ignored without a `which`,
  which matches this function's documented wording;
  `readGAlignments()` warns that it is ignored and then fails anyway, which is a
  defect in `GenomicAlignments:::.bindExtraData` rather than a difference worth
  copying.
* `?decode_seqqual_compact` states that it is a decoder and not a normaliser: a
  frame holding no compact column, and one already decoded, are both errors
  rather than no-ops, so it is not idempotent.
* `?bam_coverage_bigwig` documents the argument checks, the `n_zooms` cap and
  the reason for it, that `outfile` may not be an index of an input BAM, and
  that the return value is a character vector.

## Known differences from the standard readers

* `as = "GAlignmentPairs"` with `param$which` returns only pairs with both
  mates in the ranges, each once. See the `?bam_read` note above for the
  mechanism and the figures. This is the one place where output still differs
  from `GenomicAlignments` on ordinary data; everything else this release
  touched now agrees under `identical()`.
* `rtracklayer::export.bw()` 1.72.0 writes a `totalSummary` whose `validCount`
  exceeds the chromosome length and whose `sumData` exceeds the true total
  signal (152,424 covered bases on a 100,000-base chromosome; 166,895 against a
  true 156,016). BamScaleR's own figures match its coverage exactly in every
  combination tested, so the whole-file summary cannot be compared field for
  field between the two writers. The defect is in `rtracklayer`.

# BamScaleR 0.99.7

## Bug fixes

Three defects in ompBAM 1.16.0 made a BamScaleR result differ from
`Rsamtools::scanBam()` and `GenomicAlignments::readGAlignments()`, in each case
without an error or a warning. All three are corrected in
`src/ompbam_patch.hpp`, which supplies corrected definitions for the affected
ompBAM functions, and in `bs_cigar()` in `src/bamscale.cpp`. Each is documented
at the point of the fix, and `tests/testthat/test-correctness-vs-standard.R`
has a named regression test for each.

* A BAM whose alignment records all fit in the decompression budget of the
  header read -- about 64 kB uncompressed, so a file of a few hundred short
  reads or fewer -- returned **no records at all**. `pbam_in::fillReads()`
  reported end of file whenever nothing further could be decompressed, which
  discarded the records an earlier call had already decompressed into the
  buffer. Every reader in the package was affected, for every small BAM,
  whichever tool wrote it.
* A CIGAR of more than 65,535 operations came back as the
  `<l_seq>S<ref_len>N` placeholder the format stores in its place, two
  operations long and with the wrong reference span, rather than the real CIGAR
  from the record's `CG` tag. `pbam1_t::cigar_size()` passed the packed
  `op_len<<4|op` element to a function that takes the 4-bit operation code, so
  it never recognised the placeholder. This affected `cigar`, the `GAlignments`
  width and `njunc`, coverage, and `which` overlap, for every record with a
  long CIGAR -- the records long-read alignment produces. As htslib does, the
  `CG` tag is no longer reported once its contents have become the CIGAR. A
  CIGAR that merely has the placeholder's shape and no `CG` tag, such as
  `100S50N` on a 100-base read, is left as it stands.
* One tag of type `H` (a hexadecimal byte array, deprecated in the SAM
  specification but still legal) made **every tag after it in the same record**
  report as absent -- every other tag of the record when the `H` tag came
  first. `pbam1_t::build_tag_index()` abandoned the walk on reaching a type it
  did not handle, having written a message to the console. The remaining tags
  of such a record are now read normally and the message is gone. The `H` tag's
  own value is reported as `NA`, as ompBAM offers no accessor for its bytes;
  this is now documented in `?bam_read` rather than claimed to be a character
  column.

Five further places where the output differed from `Rsamtools::scanBam()` are
corrected:

* `rname` reported `NA` for any unmapped record. `scanBam()` reports the
  reference a record is stored on whether or not the record is mapped, and
  reports `NA` only when the record stores no reference; an unmapped record
  placed with its mate therefore has a reference name. `mrnm` behaved
  correctly already.
* `strand`, `qwidth`, `mapq` and `cigar` carried values for unmapped records,
  where `scanBam()` reports `NA`; `mpos` carried a value when the mate was
  unmapped, and `isize` when either the record or its mate was unmapped. All
  now report `NA` in those cases, in every output mode, the `GAlignments`
  metadata columns included. `strand` gains `NA` as a value; its levels are
  unchanged.
* `qwidth` was the stored read length. `scanBam()` reports the number of query
  bases the CIGAR accounts for, which differs for a record whose `SEQ` is
  `"*"`. This affects the `qwidth` column and the `GAlignments` metadata
  column of that name. Because `qwidth` is therefore no longer the number of
  bases a record stores, and that is what compact `seq` needs in order to be
  decoded, `bam_read(seqqual_mode = "compact")` now carries the stored read
  length on the `seq` column as its `stored_width` attribute, and
  `decode_compact_seq()` and `decode_seqqual_compact()` take it from there.
  Decoding a compact `seq` through the `qwidth` column alone would return `NA`
  for an unmapped record and fail for a record whose `SEQ` is `"*"`.
* `seq` and `qual` for a result with no records held a shared pool with one
  zero-length buffer, where `scanBam()`'s holds none, so an empty result was
  not `identical()` to `scanBam()`'s.
* In `as = "scanBam"` output, a tag that no record of a batch carries is now
  `NULL`, as `scanBam()` returns it, rather than a column of `NA`.

One defect of this package's own, found by the same tests:

* A `B` array tag with 32-bit integer elements (`B:i` or `B:I`) was formatted
  through `double` at the default stream precision, so an element needing more
  than six significant digits was written in exponential notation -- an
  unsigned element of `4000000000` as `4e+09`. Integer element types are now
  written as integers.

## Testing

* New `tests/testthat/test-correctness-vs-standard.R`, with
  `tests/testthat/helper-corpus.R`: 23 tests and about 4,700 assertions, each
  comparing a BamScaleR result with `Rsamtools` or `GenomicAlignments` on the
  same file with the same settings, using `identical()`. Almost nothing is
  asserted against a value written into the test, so a wrong answer fails
  whether or not it was anticipated -- which is what the three defects above
  required, since each was a silent wrong answer that the expectation-based
  tests could not see.
* The corpus is 22 BAM files. Twenty are written from SAM text with
  `Rsamtools::asBam()`, so the suite needs no external program: an empty BAM, a
  one-record BAM, records either side of the BGZF block boundary, CIGARs above
  the 16-bit operation field, every CIGAR operation code, unmapped records,
  records without `SEQ`, the `MAPQ` edge cases including 0, 254 and 255, the
  flag combinations, pairs of every kind, alignments at and past a sequence's
  end, several sequences with one of them empty, every tag type, read names at
  the format's limit, junctions, repeated positions, and records drawn at
  random from a fixed seed. The other two are the example BAMs shipped by
  ompBAM and Rsamtools, as full-size real data.
* Covered for every file in the corpus: all 13 `scanBam` fields, the
  `DataFrame`, `data.frame` and `scanBam` output modes, the flag and
  mapping-quality filters, `GAlignments` with and without metadata columns and
  with `use.names`, the `GAlignments` fast and validating paths against each
  other, `GAlignmentPairs`, the compact `seq` and `qual` round-trip,
  `bam_coverage`, `bam_count`, `fragment_sizes`, `mapq_dist`, and invariance of
  the `bam_read` fields to the number of threads.
* Covered for the files that bear on them: tags of every type, `which` ranges
  both single and several, and a named regression for each defect above.

## Documentation

* `?bam_read` states the `NA` conventions for incompletely mapped records, how
  `qwidth` is derived, the handling of CIGARs above 65,535 operations and of
  the `CG` tag, that `H` tags are reported as `NA`, that an absent tag is
  `NULL` in `scanBam` output mode, and that `Rsamtools` applies the wrong sign
  to the `c`, `S` and `I` element types of `B` array tags, which BamScaleR
  reads as the format defines them.
* `?decode_compact_seq` and `?decode_seqqual_compact` state that the width they
  need is the number of bases a record stores, that it is taken from the
  compact column's `stored_width` attribute, and that it is not the `qwidth`
  field.

# BamScaleR 0.99.6

## Build

* Only C++ code now uses OpenMP. The parallel block compression of the
  vendored libBigWig writer moved from C (`bwWrite.c`) to C++
  (`src/bw_compress.cpp`), so `src/Makevars` and `src/Makevars.win` no longer
  put `$(SHLIB_OPENMP_CFLAGS)` in `PKG_CFLAGS`. This removes the
  `R CMD check --as-cran` NOTE "SHLIB_OPENMP_CFLAGS is included in PKG_CFLAGS
  but not in PKG_LIBS", and follows Writing R Extensions (section 1.2.1.1),
  which notes that using OpenMP from more than one of C, C++ and Fortran in a
  package is not portable. bigWig output is unchanged (byte-identical).
* `configure` (macOS) no longer probes C OpenMP flags, and
  `BAMSCALER_OPENMP_CFLAGS` is no longer read. OpenMP flags that a user's own
  configuration applies to C code (for example `CFLAGS += -Xclang -fopenmp`)
  no longer stop the installation.

# BamScaleR 0.99.5

* No code changes. Version bump so the Bioconductor submission bot
  reports the build of this version (its report labelled 0.99.4 showed
  the 0.99.3 build).

# BamScaleR 0.99.4

## Bug fixes

* A test of `bam_coverage_bigwig()` failed on Windows: it built an output
  path ending in a separator with `file.path(x, "")`, which drops the
  trailing separator on Windows. The package code is unchanged.

# BamScaleR 0.99.3

Changes in response to the Bioconductor review (BiocContributions#226).

## Bug fixes

* macOS: BamScaleR could fail to load with `symbol not found in flat namespace
  '___kmpc_critical'`. CRAN's R for macOS does not enable OpenMP itself; when
  it is enabled locally with `-Xclang -fopenmp` (for example in
  `~/.R/Makevars`), OpenMP code is generated but the OpenMP runtime (`libomp`)
  is not linked. A new `configure` script now tests candidate compile/link
  flags by building and `dyn.load()`ing a small library that uses the same
  OpenMP constructs as the package (including dynamic loop schedules), and
  falls back to a build without OpenMP (one thread per file, otherwise fully
  functional) when none works. With CRAN's R the runtime linked is always the
  `libomp` that ships with R; an OpenMP install from mac.r-project.org or
  Homebrew supplies the header. If R's runtime is too old for the compiler
  (Apple clang 17 needs LLVM 19 or later), the installation log says so. If
  the user's own flags switch OpenMP on for every package, so that a build
  without OpenMP is impossible, `configure` stops with a message saying so.
  Linux and Windows builds are unchanged. Flags can be set by hand with both
  `BAMSCALER_OPENMP_CXXFLAGS` and `BAMSCALER_OPENMP_LIBS`.
* Multi-file calls no longer modify the supplied `BPPARAM`. Previously the
  worker count could be reduced in place with `bpworkers<-`; because
  `BiocParallelParam` objects have reference semantics this changed the
  caller's object for later use and, for an already-started cluster, left its
  reported worker count out of step with the running workers. The files are
  passed to `bplapply()` directly, as before, except that a `SnowParam` that
  is not running is started with only the workers needed (no more than the
  files, or than an `auto_threads` plan allows) and stopped again afterwards;
  that under an `auto_threads` cap a `MulticoreParam` that is not running is
  replaced by a copy with fewer workers; and that under a cap the files of a
  running cluster, or of another kind of `BPPARAM`, are grouped into that many
  tasks (an error then names the file, and `bptry()` returns per-group
  results).
* Linux: once OpenMP threads had been used in the R session (by BamScaleR or
  another package, such as data.table), a multi-file call with
  `MulticoreParam` and `threads > 1` could hang forever, because GCC's OpenMP
  runtime cannot start threads in a forked process once its parent has used
  them. BamScaleR now releases the runtime's idle threads before each `fork()`
  (with libgomp 9 or later, looked up at run time), so forked workers use the
  requested threads. This applies to every `fork()` in the session and may
  discard other libraries' OpenMP thread-private data. With an older libgomp,
  a worker forked after BamScaleR has used threads reads on one thread, and
  one forked after another package used OpenMP threads can still hang; use
  `SnowParam(type = "SOCK")` there.
* `param$which` kept only records whose start position lay in a range, so
  alignments that start before a range and extend into it were missing. It now
  keeps every alignment that overlaps a range, as `Rsamtools` does (each
  record once, under the first range it overlaps). As in `Rsamtools`, a
  zero-width range now selects nothing and a range on a sequence that is not
  in the BAM header is an error (it silently matched nothing). An empty
  `which` now means no restriction instead of an error; ranges with missing
  values, or with an end less than start - 1, are an error; repeated range
  labels are made unique (so a range given twice gets an empty second batch).
* `bam_coverage_bigwig()`:
  - compressed blocks on every available core whatever `threads` was; it now
    uses `threads`;
  - a failure while finishing the file (for example a full disk) left a
    truncated bigWig and returned normally; it is now an error and the partial
    file is removed;
  - opened the output in text mode on Windows (the vendored libBigWig ignored
    the binary mode it was given), which would corrupt the file;
  - with `parallel = FALSE`, a write failure while writing the data (for
    example a full disk) overran the vendored libBigWig's write buffer, which
    could crash R; it is now an error and the partial file is removed;
  - crashed R for an `outfile` in a directory that does not exist or cannot be
    written. That, an `outfile` that is a directory (or ends in a path
    separator) or cannot be overwritten,
    repeated `outfile` paths (also through symbolic links) and an `outfile`
    that is one of the input BAMs are now errors before any work. Output paths
    are made absolute (and `~` expanded) before they reach the workers.
* `bam_read(as = "GAlignmentPairs")` paired the i-th first mate with the i-th
  last mate of each read name, which mismatched mates when a read had
  secondary or supplementary alignments. Mates are now matched by
  `GenomicAlignments::makeGAlignmentPairs()` (read name, mate position,
  strand, first/last, proper-pair and secondary flags); without `which` this gives the
  same pairs as `readGAlignmentPairs()`, ordered by first-mate position. When
  nothing can be paired, an empty `GAlignmentPairs` is returned instead of an
  error.
* `mapq_dist()` no longer counts unmapped reads (at MAPQ 0), and
  `fragment_sizes()` with `drop_mate_unmapped = TRUE` now also drops unmapped
  reads, as `scanBam()` reports `NA` for both.
* Settings of `ScanBamParam` that are not supported (`tagFilter`,
  `simpleCigar`, `reverseComplement`, and `which` in the summary functions),
  and unknown entries of a list-form `param`, now give a warning instead of
  being ignored silently. A list-form `param` now applies `flag`
  (a `scanBamFlag()` value, which was silently dropped) and matches entry
  names exactly.
* `use.names = TRUE` now names `GAlignments` output even when `what` does
  not include `"qname"`, and `with.which_label = TRUE` adds a column only
  when `which` is set. Input paths starting with `~` are now expanded, and
  relative input paths (also of `BamFile` and `BamFileList` inputs) are made
  absolute, so `SnowParam` workers started in another directory read the
  intended files.

## Improvements

* The `GAlignments` fast path no longer calls the non-exported
  `S4Vectors:::new2()`. The object is assembled by slot assignment on a valid
  prototype, and the C++ reader counts the records whose validity it cannot
  guarantee by construction (a CIGAR with an op code above 8 or a zero-length
  op, and an alignment outside its sequence); if there are any,
  `validObject()` is run, so an invalid object is never returned and
  out-of-bound alignments warn as with `readGAlignments()`.
* Requesting `threads` > 1 on a build without OpenMP now warns once per
  session instead of silently running single-threaded, and `auto_threads`
  then keeps all `BPPARAM` workers.

## Documentation

* The main vignette has a new section with evaluated examples of
  `fragment_sizes()`, `mapq_dist()`, `bam_coverage()` and
  `bam_coverage_bigwig()`, each compared with the standard Bioconductor
  route; an installation section covering OpenMP on macOS; and a section on
  what BamScaleR adds to ompBAM.
* The benchmark vignette now computes every table and number from CSV files
  shipped in `inst/extdata/` (canonical run of 2026-10-08), with their
  provenance documented in `inst/scripts/make_benchmark_extdata.R` and a table of
  the ENCODE accessions used. Two thread-scaling statements that had been
  carried over from an earlier, smaller run were corrected.
* Expanded the DESCRIPTION `Description` field.

## Dependencies

* `parallel` is now declared in `Imports`; `testthat` (>= 3.1.7) and `withr`
  (used by the test setup) in `Suggests`.
* Removed unused `Suggests`: `chipseqDBData`, `dplyr`, `ExperimentHub`,
  `readr`, `tibble`, `tidyr`. Packages needed only by the benchmark scripts in
  `inst/benchmarks/` (including `chipseqDBData` and `ATACseqQC`) are listed in
  `inst/benchmarks/README.md` and are intentionally not declared in
  DESCRIPTION.

# BamScaleR 0.99.2

## Documentation

* README and the benchmark vignette now report the canonical benchmark run of
  2026-10-08, measured on the full 25-file public ENCODE ATAC-seq corpus
  (single-file target ENCFF191LNL, 151,057,932 alignments). The previous tables
  came from a much smaller early run and overstated some results: the
  `GAlignments` read speedup was shown as 4.03x against a measured 2.50x, and
  coverage to an in-memory `RleList` as 3.29x against 2.49x. Read-pattern
  speedups are 1.94-2.50x, ATAC fragment-size QC 4.39x end-to-end, and coverage
  to bigWig 1.52x.
* Added the measured in-reader aggregation results to the README
  (5.47-7.06x over the standard Bioconductor routes; 3.45x over megadepth at
  matched core counts) and the memory characteristic of `bam_coverage()`.
* Documented the rename from BamScale and the distinction from the unrelated
  NCBI command-line tool BAMscale.
* Installation instructions no longer advertise a Bioconductor install that
  does not yet work; BamScaleR is still under review.
* Recorded two further limitations: sublinear intra-file thread scaling, and
  that object-free command-line decoders reach higher raw throughput.

# BamScaleR 0.99.1

## Bug fixes

* `bam_coverage()` and `bam_coverage_bigwig()` no longer allocate memory
  proportional to the genome declared in the BAM header. The coverage core
  previously built a dense per-base difference array for every header sequence
  before reading a single alignment, so a BAM carrying few alignments still cost
  several GB whenever its header declared a whole genome -- 12.6 GB for a 1.4 MB
  file with a GRCh38 header -- and the collapse pass then walked every base of
  every contig. Coverage is now accumulated as per-thread interval endpoints and
  swept per contig, so memory and time scale with the alignments actually
  present rather than with the reference. Contigs without alignments cost
  nothing and still emit the correct full-length zero run.

  Measured on a 2.5 GB ATAC-seq BAM (195 contigs): peak RSS 14.2 GB -> 2.5 GB
  and 71.0 s -> 14.9 s at 24 threads. On a 1.4 MB BAM with a whole-genome
  header: 12.6 GB -> 0.55 GB (R's baseline) and 17.6 s -> 7.8 s. Output is
  unchanged and remains `identical()` to `coverage(readGAlignments())` at every
  thread count.

  Removing the shared difference array also removes the atomic updates from the
  read loop, which is where most of the speedup comes from.

# BamScaleR 0.99.0

## Package rename

* The package has been renamed from **BamScale** to **BamScaleR**. The former
  name collided with the existing NCBI command-line tool BAMscale
  (<https://github.com/ncbi/BAMscale>; Pongor et al., *Epigenetics & Chromatin*
  2020, doi:10.1186/s13072-020-00343-x), which performs a different task:
  normalised ("scaled") coverage-track generation and peak quantification. The
  rename removes that ambiguity.
* No user-facing functionality changed. All exported functions keep their names,
  arguments and behaviour.
* The option `BamScale.ga_fastpath` is now `BamScaleR.ga_fastpath`.
* BamScale was accepted into Bioconductor devel on 4 May 2026 and was never part
  of a numbered Bioconductor release, so no deprecation cycle applies. BamScaleR
  is submitted as its renamed continuation and version numbering restarts at
  0.99.0, as required for a new submission. The entries below document this
  package's history under its former name.

## Earlier history (as BamScale)

The entries below document this package's development under its former name,
**BamScale**, before the rename described above. Those version numbers belong to
the former name's series: BamScale was accepted into Bioconductor devel on
4 May 2026 and never shipped in a numbered release, so version numbering
restarts at 0.99.0 under the new name. The code described below is carried
forward into BamScaleR unchanged.

### BamScale 0.99.14

#### New features

* Four new exported functions compute common BAM summaries entirely inside the
  multithreaded C++ reader (per-thread accumulators folded in the OpenMP region;
  only the compact result crosses into R -- no per-read R objects are ever
  materialised), each verified byte-identical to its standard Bioconductor
  equivalent:
  - `fragment_sizes()`: paired-end fragment-size (insert-size) distribution;
    identical to `table(abs(scanBam(isize)))`. `drop_mate_unmapped = TRUE`
    (default) replicates `scanBam`'s `isize = NA` rule for mate-unmapped reads.
  - `mapq_dist()`: mapping-quality distribution; identical to
    `table(scanBam(mapq))` (MAPQ 255 reported as 255, where scanBam uses `NA`).
  - `bam_coverage()`: per-base coverage as a `SimpleRleList`; `identical()` to
    `GenomicAlignments::coverage(readGAlignments(...))`, including the CIGAR
    conventions (`M/=/X/D` cover, `N` gaps, `drop.D.ranges = FALSE`) and the
    readGAlignments record filter (only unmapped reads dropped).
  - `bam_coverage_bigwig()`: single-pass BAM -> coverage bigWig written natively
    via the bundled libBigWig -- no R-side coverage object, no
    `rtracklayer::export.bw` round-trip. Data and zoom blocks are compressed
    across the OpenMP threads (`parallel = TRUE`, default); the parallel output
    is bit-for-bit identical to the serial writer. A `compress_level` argument
    exposes the zlib deflate level, and `verbose = TRUE` prints a per-phase
    timing breakdown.
* `bam_read(as = "GAlignments")` now uses a dedicated fast path that assembles
  the `GAlignments` slots in C++: seqnames/strand accumulated as run-length
  pairs inside the parallel region, the cigar column materialised through a
  CHARSXP cache that exploits CIGAR-string redundancy, and qname decoded only
  when actually requested. Output is `identical()` to
  `GenomicAlignments::readGAlignments()` (verified at 226M-read scale) and to
  the previous construction path. `options(BamScale.ga_fastpath = FALSE)`
  restores the old path.
* Vendored libBigWig 0.4.8 (MIT, Devon Ryan) under `src/libBigWig/` (built with
  `-DNOCURL`, local files only). Local modifications, each commented in
  `bwWrite.c`: a tunable zlib deflate level, deferred parallel block
  compression, and zoom-level construction from in-memory coverage runs instead
  of re-reading the just-written data section.

#### Performance

* Fixed a quadratic reallocation pattern in the reader's batch merge: per-batch
  exact-capacity `reserve()` calls copied all accumulated data on every batch.
  Buffers now grow geometrically. This affects every read path -- e.g. on a
  229M-read BAM at 48 threads, `as = "GAlignments"` dropped from ~300 s to
  ~56 s, and plain data-frame reads improved 2.8-4.4x.
* CIGAR strings are formatted with an allocation-free digit writer instead of
  per-op `std::to_string`.
* Representative large-file results (229M-read ATAC BAM, 48 threads, warm
  cache): `bam_coverage()` 7.2x vs `coverage(readGAlignments())`;
  `bam_coverage_bigwig()` 2.6x vs megadepth at equal compression;
  `fragment_sizes()` 5.4x vs `scanBam` + `table()`; `as = "GAlignments"` 4.8x
  vs `readGAlignments()` (and faster even single-threaded).

#### Bug fixes

* `bam_coverage_bigwig()` now works on Windows: the output stream is opened in
  binary mode (`"w+b"`; text mode corrupted the bigWig), and zoom levels are
  always built from the in-memory coverage runs instead of re-reading the
  just-written stream (Windows' C runtime is strict about write-to-read
  transitions on update streams; the in-memory path is byte-identical to the
  re-read path, verified at 226M-read scale). Vendored libBigWig diagnostics now
  go through `REprintf()`, clearing the compiled-code check NOTE.
* Removed a long-standing `^src/Makevars$` entry from `.Rbuildignore` (dating to
  the pkgdown setup): built tarballs -- including the Bioconductor builds --
  shipped without `src/Makevars` and therefore compiled WITHOUT OpenMP (and
  without the explicit `-lz`), silently running single-threaded when installed
  from a tarball. In-place `R CMD INSTALL .` was unaffected, which is why local
  installs always threaded. Tarball builds now carry the full build
  configuration (OpenMP, zlib, `-DNOCURL`, and the bundled libBigWig objects).

#### Benchmarks

* `run_workflow_benchmark.R` gains first-class arms for the four new functions
  (`--include-fastcov/-bigwig/-fragsize/-mapq`), each behind an `identical()`
  correctness gate, with an optional megadepth context arm (`--megadepth-bin`).
* `run_server_benchmark.R`: BiocParallel PSOCK clusters are now started and
  their namespaces pre-loaded outside the timed region in all multi-file arms
  (previously cluster spin-up was charged to every iteration, diluting
  comparator ratios at high worker counts); added `--include-single` so single
  and multi scenarios can run in separate stages.
* New reproducible manuscript-benchmark tooling: `select_encode_atac.R`
  (ENCODE portal selection -> accession/md5 manifest), manifest-driven
  `download_atac_data.R` with md5 verification, `samtools_reference.sh`,
  `merge_runs.R`, and the staged `run_manuscript_final.sh` orchestrator.

#### Tests

* New testthat gates: byte-identity of `fragment_sizes()` / `mapq_dist()` /
  `bam_coverage()` against their Rsamtools/GenomicAlignments equivalents;
  `bam_coverage_bigwig()` value-identity after re-import plus bit-for-bit
  parallel-vs-serial output; six `GAlignments` fast-path identity gates
  (threads 1/4, mcols order, `use.names`, flag/mapq filters, fast == slow,
  `gctorture`).

### BamScale 0.99.13

#### New features

* On the compatible read path, `seq` and `qual` are now built directly in C as
  `DNAStringSet` / `PhredQuality` objects from the packed BAM byte buffer (via the
  IRanges/XVector C-callable constructors), avoiding a character round-trip. Output
  remains byte-identical to `Rsamtools::scanBam`.
* Added an end-to-end workflow benchmark harness under `inst/benchmarks/`
  (coverage → bigWig and ATAC fragment-size QC) and a self-contained
  `benchmark-results` vignette.

#### Bug fixes

* `GAlignments` output now carries the BAM-header sequence lengths in its `Seqinfo`.
  Previously the seqlengths were `NA`, so `coverage()` extended each seqlevel only to
  its maximum end and `export.bw()` wrote truncated chromosome sizes, diverging from
  `GenomicAlignments::readGAlignments`.
* Force-load the C-callable providers (`S4Vectors`, `IRanges`, `XVector`, `Biostrings`)
  and `GenomicAlignments` in `.onLoad`, so the compatible seq/qual and `GAlignments`
  paths resolve their constructors and classes on fresh `SnowParam` SOCK workers.

#### Documentation

* Refreshed the README with the latest benchmark results (read-pattern and end-to-end
  workflow speedups) and Bioconductor installation instructions.
