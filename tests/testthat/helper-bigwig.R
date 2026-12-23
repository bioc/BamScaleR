# Reading a bigWig's own header, for the regression tests in
# test-regression-fixes.R.
#
# rtracklayer reads a bigWig's data, but several of the writer's defects were in
# the header and the index rather than in the intervals: a maximum that was
# never recorded, a zoom record whose sums stayed zero, and a file with no
# index at all, which no kent-derived reader will open. Those are checked here
# by reading the fields directly.
#
# Layout (bbiFile.h): magic(4) version(2) zoomLevels(2) chromosomeTreeOffset(8)
# fullDataOffset(8) fullIndexOffset(8) fieldCount(2) definedFieldCount(2)
# autoSqlOffset(8) totalSummaryOffset(8) uncompressBufSize(4) reserved(8).

# As readBin() returns them: a signed 32-bit integer, so the bigWig magic is
# negative.
BIGWIG_MAGIC <- readBin(as.raw(c(0x26, 0xFC, 0x8F, 0x88)), "integer", 1L, 4L)
BIGWIG_IDX_MAGIC <- readBin(as.raw(c(0xE0, 0xAC, 0x68, 0x24)), "integer", 1L, 4L)

# uint64 from raw bytes, through numeric: an offset can exceed the R integer
# range, and these must not become NA.
.bs_u64 <- function(b) sum(as.numeric(as.integer(b)) * 256^(0:7))

bs_bw_header <- function(path) {
    con <- file(path, "rb")
    on.exit(close(con), add = TRUE)
    h <- readBin(con, "raw", 64L)
    hdr <- list(
        magic = readBin(h[1:4], "integer", 1L, 4L),
        version = readBin(h[5:6], "integer", 1L, 2L),
        zoomLevels = readBin(h[7:8], "integer", 1L, 2L),
        chromTreeOffset = .bs_u64(h[9:16]),
        fullDataOffset = .bs_u64(h[17:24]),
        fullIndexOffset = .bs_u64(h[25:32]),
        totalSummaryOffset = .bs_u64(h[45:52]))
    # The number of data blocks is the uint64 the data section opens with.
    seek(con, hdr$fullDataOffset)
    hdr$nBlocks <- .bs_u64(readBin(con, "raw", 8L))
    # The index must open with the R-tree magic; a reader checks it before
    # anything else, and reports "not a chromosome id r-tree index file" when a
    # writer has left fullIndexOffset at zero.
    hdr$indexMagic <- if (hdr$fullIndexOffset == 0) NA_integer_ else {
        seek(con, hdr$fullIndexOffset)
        readBin(readBin(con, "raw", 4L), "integer", 1L, 4L)
    }
    hdr
}

# The whole-file summary: the values a genome browser autoscales a track to.
bs_bw_summary <- function(path) {
    hdr <- bs_bw_header(path)
    if (hdr$totalSummaryOffset == 0) return(NULL)
    con <- file(path, "rb")
    on.exit(close(con), add = TRUE)
    seek(con, hdr$totalSummaryOffset)
    list(validCount = .bs_u64(readBin(con, "raw", 8L)),
         minVal = readBin(con, "double", 1L, 8L),
         maxVal = readBin(con, "double", 1L, 8L),
         sumData = readBin(con, "double", 1L, 8L),
         sumSquares = readBin(con, "double", 1L, 8L))
}

# The same five numbers, computed from an RleList, so the file can be checked
# against the coverage it was written from rather than against a literal.
bs_coverage_summary <- function(cov) {
    vals <- numeric(0)
    lens <- numeric(0)
    for (nm in names(cov)) {
        v <- as.numeric(S4Vectors::runValue(cov[[nm]]))
        l <- as.numeric(S4Vectors::runLength(cov[[nm]]))
        keep <- v > 0
        vals <- c(vals, v[keep])
        lens <- c(lens, l[keep])
    }
    if (!length(vals)) {
        return(list(validCount = 0, minVal = 0, maxVal = 0, sumData = 0,
                    sumSquares = 0))
    }
    list(validCount = sum(lens),
         minVal = min(vals),
         maxVal = max(vals),
         sumData = sum(vals * lens),
         sumSquares = sum(vals * vals * lens))
}
