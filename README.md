# BamScaleR <a href="https://cparsania.github.io/BamScaleR"><img src="man/figures/logo.png" align="right" height="240" alt="BamScaleR website" /></a>

> Bioconductor-friendly multithreaded BAM processing

<!-- versions -->
[![GitHub version](https://img.shields.io/github/r-package/v/cparsania/BamScaleR?label=GitHub&logo=github&color=blue)](https://github.com/cparsania/BamScaleR)
[![Bioc devel version](https://bioc.r-universe.dev/badges/BamScaleR?label=Bioc%20devel)](https://bioconductor.org/packages/3.24/bioc/html/BamScaleR.html)
[![Bioc release](https://img.shields.io/badge/Bioc%20release-upcoming%20(3.24)-orange)](https://bioconductor.org/packages/3.24/bioc/html/BamScaleR.html)
<!-- checks -->
[![R-CMD-check](https://github.com/cparsania/BamScaleR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/cparsania/BamScaleR/actions/workflows/R-CMD-check.yaml)
[![Bioc build](https://bioconductor.org/shields/build/devel/bioc/BamScaleR.svg)](https://bioconductor.org/checkResults/devel/bioc-LATEST/BamScaleR/)
[![pkgdown](https://github.com/cparsania/BamScaleR/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/cparsania/BamScaleR/actions/workflows/pkgdown.yaml)
<!-- status -->
[![Bioconductor availability](https://bioconductor.org/shields/availability/devel/BamScaleR.svg)](https://bioconductor.org/packages/3.24/bioc/html/BamScaleR.html)
[![Bioc downloads](https://bioconductor.org/shields/downloads/devel/BamScaleR.svg)](https://bioconductor.org/packages/stats/bioc/BamScaleR/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**BamScaleR** is a multithreaded BAM reader for R, built on the [`ompBAM`](https://bioconductor.org/packages/ompBAM) OpenMP engine. It returns the Bioconductor objects you already use — checked with `identical()` against `Rsamtools` and `GenomicAlignments` for the supported settings — but decodes each file across many cores, taking the read step off the critical path in alignment-centric workflows.

- **1.9–2.5× faster** single-file reads than `scanBam` / `readGAlignments`, and never slower — it matches or beats them even on a single thread
- **Familiar interface**: the same objects, `ScanBamParam` filtering (`flag`, `mapqFilter`, `which`) and `BiocParallel` model; see *Current limitations* for the differences
- **In-reader aggregation**: `fragment_sizes()`, `mapq_dist()`, `bam_coverage()`, and single-pass `bam_coverage_bigwig()` fold the computation inside the reader — results identical to the standard route, without materialising per-read objects
- **Two parallel axes**: OpenMP `threads` *within* a file, `BiocParallel` *across* files
- **Verified correct**: the test suite compares each result with `Rsamtools` or `GenomicAlignments` on the same file with the same settings, using `identical()`, over a corpus that covers the format's corners and over the argument combinations rather than a sample of them; `?bam_read` lists the few places where the output differs by design and says why

> **A note on the name.** This package was formerly called **BamScale** and was renamed to BamScaleR to avoid confusion with [BAMscale](https://github.com/ncbi/BAMscale) (Pongor *et al.*, *Epigenetics & Chromatin* 2020), an unrelated NCBI command-line tool that generates normalised coverage tracks and quantifies peaks. The R suffix marks this as the R/Bioconductor implementation; the two projects are not related.

## Benchmarks

Measured on a deeply sequenced public ENCODE ATAC-seq BAM (ENCFF191LNL, 151,057,932 alignments, 7.3 GB). Intel Xeon Gold 6252 (96 logical cores), warm page cache, median of 5 iterations. Full methodology, figures, and fair-comparison details are in the [benchmark article](https://cparsania.github.io/BamScaleR/articles/benchmark-results.html).

**Single-file read throughput** — best BamScaleR configuration vs the single-threaded standard reader:

| Read pattern | Comparator | Standard | BamScaleR | Threads | Speedup |
| --- | --- | ---: | ---: | :---: | :---: |
| Core alignment fields | `Rsamtools::scanBam` | 263.3 s | 136.0 s | 36 | **1.94×** |
| `GAlignments` object | `GenomicAlignments::readGAlignments` | 290.1 s | 115.9 s | 72 | **2.50×** |
| Sequence + base quality | `Rsamtools::scanBam` | 409.8 s | 179.3 s | 24 | **2.29×** |

**End-to-end workflows** — BamScaleR swapped in for the read step only, every other step identical on both sides. The gain tracks how read-bound the workflow is (Amdahl's law):

| Workflow | Read fraction | End-to-end speedup |
| --- | :---: | :---: |
| ATAC fragment-size QC | 94% | **4.39×** |
| Coverage → `RleList` | 72% | **2.49×** |
| Coverage → bigWig | 41% | **1.52×** |

Before timing, the coverage `RleList` and the ATAC fragment-size table were checked `identical()` to the standard tools' output on the full files (the fragment-size table against `ATACseqQC::fragSizeDist` across all 151,057,932 alignments), and the read-pattern outputs on a 1-kb window; the unit tests repeat these comparisons on the example BAM.

**In-reader aggregation** — the reduction is folded into the multithreaded decoder, so no per-read R objects are built at all. (These figures and the megadepth comparison come from the API stages of the same benchmark run; they are not part of the benchmark data shipped in `inst/extdata`.)

| Endpoint | Standard Bioconductor route | Standard | BamScaleR | Speedup |
| --- | --- | ---: | ---: | :---: |
| Fragment sizes | `table(abs(scanBam(isize)))` | 129.8 s | 20.9 s | **6.21×** |
| MAPQ distribution | `table(scanBam(mapq))` | 130.7 s | 23.9 s | **5.47×** |
| Coverage `RleList` | `coverage(readGAlignments())` | 234.2 s | 33.2 s | **7.06×** |
| BAM → bigWig | `export.bw(coverage(readGAlignments()))` | 410.2 s | 69.0 s | **5.95×** |

`bam_coverage_bigwig()` also outperforms [`megadepth`](https://github.com/ChristopherWilks/megadepth), a dedicated C++ coverage engine, by **3.45×** at matched core counts (69.0 s vs 238.0 s at 72 threads) while leaving the track on disk and control in the R session.

Memory scales with the alignments present, not with the genome the BAM header declares: `bam_coverage()` on a 1.4 MB BAM carrying a whole-genome header needs **0.55 GB**, not the 12.6 GB a header-sized allocation would require (measured for the 0.99.1 fix; see NEWS).

> BamScaleR is not a raw-decode replacement for command-line `samtools`. Its job is fast, object-faithful decoding *inside* R — putting the cores a single-threaded reader leaves idle to work, and handing back the precise Bioconductor objects your analysis depends on.

## Installation

Requires R with a C++17 toolchain; `ompBAM` and the other dependencies are pulled in automatically. OpenMP enables multithreaded reading within each file and is supported out of the box on Linux and Windows. On macOS, BamScaleR's `configure` script tests which OpenMP setup actually builds and loads (it needs the OpenMP header, from mac.r-project.org or Homebrew); without one the package still works but reads each file on a single thread (unless your own compiler flags switch OpenMP on for every package, e.g. `CPPFLAGS += -Xclang -fopenmp` in `~/.R/Makevars`; `configure` then stops and says so). The *Installation* section of `vignette("BamScaleR-intro")` gives the one-time macOS steps.

Install from GitHub:

```r
remotes::install_github("cparsania/BamScaleR")
# reinstalling the same version (for example after setting up OpenMP on macOS)
# needs force = TRUE
```

BamScaleR is under Bioconductor review ([BiocContributions#226](https://github.com/Bioconductor/BiocContributions/issues/226)). Once it is accepted it will install with:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(version = "devel")
BiocManager::install("BamScaleR")
```

## Quick start

```r
library(BamScaleR)

bam <- ompBAM::example_BAM("Unsorted")

# Core alignment fields (scanBam-style extraction)
x <- bam_read(
  bam,
  what    = c("qname", "flag", "rname", "pos", "mapq", "cigar"),
  threads = 4
)

# A GAlignments object, as from readGAlignments()
ga <- bam_read(
  bam,
  what    = c("rname", "pos", "cigar", "strand"),
  as      = "GAlignments",
  threads = 4
)

# Sequence + base quality, in standard-compatible objects
sq <- bam_read(
  bam,
  what         = c("qname", "seq", "qual"),
  seqqual_mode = "compatible",
  threads      = 4
)

# Fast chromosome-level counts
cnt <- bam_count(bam, threads = 4)

# In-reader aggregation: summaries computed inside the C++ reader,
# identical to the scanBam/coverage equivalents (bigWig: same values after import)
fs  <- fragment_sizes(bam, threads = 4)   # paired-end fragment-size distribution
mq  <- mapq_dist(bam, threads = 4)        # mapping-quality distribution
cov <- bam_coverage(bam, threads = 4)     # per-base coverage RleList
bam_coverage_bigwig(bam, "coverage.bw", threads = 4)  # single-pass BAM -> bigWig
```

## Output modes & compatibility

BamScaleR fits where `Rsamtools` and `GenomicAlignments` already fit, adding a within-file threading axis on top:

- **Field extraction** via `what = c("qname", "flag", "rname", "pos", "mapq", "cigar", ...)` — the metadata pattern behind most QC, filtering, and fragment-level summaries.
- **Alignment objects** via `as = "GAlignments"` or `as = "GAlignmentPairs"`.
- **`scanBam`-shaped lists** via `as = "scanBam"`, or a `data.frame` / `S4Vectors::DataFrame`.
- **`ScanBamParam`-style filtering**: `mapqFilter`, `flag`, `which`, `what`, `tag`.
- **File-level parallelism** via `BiocParallel` (`BPPARAM`), exactly as in a standard workflow.

## Parallelism model

BamScaleR parallelizes on two axes — across files via `BPPARAM` workers, and within each file via OpenMP `threads`. Approximate effective concurrency:

```
min(length(files), bpnworkers(BPPARAM)) * threads
```

With `auto_threads = TRUE`, BamScaleR keeps per-file thread counts high when possible — reducing the number of concurrently active file workers before it shrinks per-file threads. Within-file threading is the key difference from the baseline model, and the reason BamScaleR removes the read bottleneck when there are fewer files than cores.

## Sequence/quality: `compatible` vs `compact`

`seqqual_mode = "compatible"` (default for equivalence) returns ordinary `DNAStringSet` / `PhredQuality`-style output, byte-identical to `scanBam`.

`seqqual_mode = "compact"` is a lower-level, deferred-decoding representation for when extraction throughput matters more than immediate string materialization:

- `seq` — a list-column of `raw` vectors holding BAM-native packed bytes (two bases per byte)
- `qual` — a list-column of `raw` vectors holding per-base Phred bytes (`255` = missing)
- `qwidth` is required to decode compact `seq` back to base letters

Decode it explicitly when needed:

```r
sq_compact <- bam_read(
  bam,
  what         = c("qname", "qwidth", "seq", "qual"),
  seqqual_mode = "compact",
  threads      = 4
)
decoded <- decode_seqqual_compact(sq_compact)
```

## Current limitations

- `param$which` is implemented as sequential filtering, not indexed random-access jumps. As in `Rsamtools`, an alignment is kept when it overlaps a range, and a record that is unmapped but stored at a reference position is selected on that position and returned, as `scanBam()` returns it; unlike `Rsamtools`, one that overlaps several ranges is returned once (under the first) and records come in file order rather than grouped by range.
- With `as = "GAlignmentPairs"` and a `which`, only pairs with both mates in the ranges are returned, each once. `readGAlignmentPairs()` opens the file with `asMates = TRUE`, so htslib fetches the mate of every selected record even when it lies outside the ranges, and assembles the pairs one range at a time; on `ex1.bam` restricted to `seq1:1-1000` it returns 493 pairs against this reader's 381. Use `readGAlignmentPairs()` where the rescued mates matter. This is the one place where output differs from `GenomicAlignments` on ordinary data.
- The file must be seekable, because one file's BGZF blocks are read across threads: a named pipe or a process substitution such as `<(samtools view -b in.bam)` is refused, where `scanBam()` streams it.
- `ScanBamParam` settings `tagFilter`, `simpleCigar` and `reverseComplement` are not supported; setting them gives a warning.
- `seqqual_mode = "compact"` is optimization-oriented and not intended for strict cross-package output equivalence.
- `GAlignments` / `GAlignmentPairs` outputs exclude unmapped records by design.
- Intra-file thread scaling is strongly sublinear and saturates well below the full core count; the benefit is putting otherwise-idle cores to work on a single large file, not near-linear speedup.
- Object-free command-line decoders such as `samtools` reach several-fold higher raw throughput, because they never construct the Bioconductor objects an analysis needs.

## Reproducing the benchmarks

Benchmark drivers and reporting assets ship under [inst/benchmarks/](inst/benchmarks/) — see its [README](inst/benchmarks/README.md). Reported results come from `run_server_benchmark.R` (read patterns) and `run_workflow_benchmark.R` (end-to-end coverage, ATAC QC and the in-reader aggregation endpoints). The numbers above are from the run of 2026-10-08 on the 25-file ENCODE corpus, which is reconstructible from the MD5-verified manifest via `download_atac_data.R`.

## Citation

```r
citation("BamScaleR")
```

If BamScaleR contributes to a performance claim, please also cite `ompBAM`.

## Contributing

Pull requests are welcome — please include a short motivation, tests for behavior changes, and benchmark evidence for performance claims. Before opening a PR:

```bash
R CMD build .
R CMD check --as-cran BamScaleR_*.tar.gz
Rscript -e "BiocCheck::BiocCheck('.')"
```

## Community & support

- User questions: [Bioconductor support site](https://support.bioconductor.org)
- Bugs & feature requests: [GitHub issues](https://github.com/cparsania/BamScaleR/issues)

## License

MIT — see [`LICENSE`](LICENSE).
