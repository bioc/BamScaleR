#include <Rcpp.h>
using namespace Rcpp;

// Required to print ompBAM logging to the R console.
#define cout Rcpp::Rcout

// ompBAM, with corrected definitions for the functions of it that return wrong
// results or end the session; ompbam_patch.hpp includes <ompBAM.hpp> and
// documents every defect it works around.
#include "ompbam_patch.hpp"

#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <sstream>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#if !defined(_WIN32)
#include <dlfcn.h>
#include <pthread.h>
#endif

// Vendored libBigWig (MIT, Devon Ryan) for native bigWig writing. Built with
// -DNOCURL (local files only); the header is guarded with extern "C".
#include "libBigWig/bigWig.h"

// libBigWig zlib deflate level (local addition in bwWrite.c). -1 == zlib default
// (level 6); lower values trade file size for a faster write.
extern "C" { extern int bwCompressLevel; }
// Enable/disable deferred parallel block compression in the vendored writer.
extern "C" { void bwsBeginParallel(int on); }
// Finish a bigWig being written (flush, index, zoom levels); non-zero on error.
extern "C" { int bwFinalize(bigWigFile_t *fp); }
// When != 0, the vendored writer prints bwFinalize phase timings to stderr.
extern "C" { extern int bwsVerbose; }
// OpenMP threads the vendored writer may use for parallel block compression.
extern "C" { extern int bwsThreads; }
// Register in-memory coverage runs so zoom levels are built without re-reading the
// just-written data (NULL to clear). Runs are the RLE (values, lengths) per contig.
extern "C" { void bwsSetRuns(const int** rv, const int** rl, const long* n); }

// Defined in xstringset_build.c: construct Biostrings XStringSet objects
// (DNAStringSet / PhredQuality) directly from a shared byte buffer via the
// R_GetCCallable-exported XVector/IRanges constructors.
extern "C" {
SEXP bs_new_xrawlist_single(const char* classname, const char* element_type,
                            SEXP tag, SEXP start, SEXP width);
SEXP bs_new_xrawlist(const char* classname, const char* element_type,
                     SEXP tags, SEXP start, SEXP width, SEXP group);
}

namespace {

static const std::string TAG_NA_SENTINEL = "__BAMSCALE_TAG_NA__";

// GCC's OpenMP runtime (libgomp) is not fork-safe. Once a thread has run a
// parallel region with more than one thread, it keeps a pool of worker
// threads; a child created by fork() (for example a
// BiocParallel::MulticoreParam worker) inherits the pool's bookkeeping but not
// its threads, and its next multithreaded region waits for them forever. The
// pool belongs to the process, so it may have been created by any package
// (data.table, for example), not only by this one. LLVM's libomp (clang,
// macOS) re-initialises itself in the child and is not affected.
//
// So with libgomp, a fork handler releases the forking thread's pool just
// before every fork() with omp_pause_resource_all() (OpenMP 5.0; libgomp 9 or
// later). The parent re-creates its pool on its next parallel region, and the
// child starts with no pool and can use threads normally. The release applies
// to every fork() in the session, and, as OpenMP allows, it may discard other
// libraries' threadprivate data held by the idle threads. The function is
// looked up at run time (dlsym), so the package also loads, and still
// releases the pool, when the runtime provides it under another symbol version
// or the compiler's headers predate it. If the runtime lacks it, a child
// forked after this package has used threads runs its OpenMP regions on one
// thread; a pool created by other code then still blocks the child.
// glibc removes the handlers if the shared object is unloaded.
#if defined(_OPENMP) && defined(__GNUC__) && !defined(__clang__) && !defined(_WIN32)
#define BAMSCALER_LIBGOMP_FORK_GUARD 1
typedef int (*bamscale_pause_fn_t)(int);
bamscale_pause_fn_t g_pause_fn = NULL;  // omp_pause_resource_all, if available
volatile int g_omp_threads_used = 0;  // a region with > 1 thread may have run
volatile int g_forked_after_omp = 0;  // forked without the pool released
volatile int g_pool_released = 0;     // set by the prepare handler

extern "C" void bamscale_atfork_prepare(void) {
  // 1 == omp_pause_soft
  if (g_pause_fn != NULL && g_pause_fn(1) == 0) {
    g_pool_released = 1;
    // The pool is gone until the next multithreaded region (clamp_threads()
    // sets the flag again). LLVM's and Intel's runtimes, when they serve as
    // libgomp, return non-zero for a second pause with no region in between;
    // clearing the flag keeps such a fork from being treated as unsafe.
    g_omp_threads_used = 0;
  } else {
    g_pool_released = 0;
  }
}

extern "C" void bamscale_atfork_child(void) {
  if (g_pool_released == 0 && g_omp_threads_used != 0) g_forked_after_omp = 1;
}

struct AtforkRegistrar {
  AtforkRegistrar() {
    void* sym = dlsym(RTLD_DEFAULT, "omp_pause_resource_all");
    if (sym == NULL) {
      // R loads package libraries with local scope, so look in the OpenMP
      // runtime this library actually uses (the one providing
      // omp_get_max_threads).
      Dl_info info;
      if (dladdr(reinterpret_cast<void*>(&omp_get_max_threads), &info) != 0 &&
          info.dli_fname != NULL) {
        void* h = dlopen(info.dli_fname, RTLD_LAZY | RTLD_NOLOAD);
        if (h != NULL) {
          sym = dlsym(h, "omp_pause_resource_all");
          dlclose(h);
        }
      }
    }
    g_pause_fn = reinterpret_cast<bamscale_pause_fn_t>(sym);
    pthread_atfork(&bamscale_atfork_prepare, NULL, &bamscale_atfork_child);
  }
};
AtforkRegistrar g_atfork_registrar;
#endif

unsigned int clamp_threads(const int requested) {
#ifdef _OPENMP
  if (requested <= 1) return 1U;
#ifdef BAMSCALER_LIBGOMP_FORK_GUARD
  if (g_forked_after_omp != 0) return 1U;
#endif
  const unsigned int max_threads = static_cast<unsigned int>(omp_get_max_threads());
  const unsigned int n = static_cast<unsigned int>(requested) > max_threads ?
    max_threads : static_cast<unsigned int>(requested);
#ifdef BAMSCALER_LIBGOMP_FORK_GUARD
  if (n > 1U) g_omp_threads_used = 1;
#endif
  return n;
#else
  (void)requested;
  return 1U;
#endif
}

struct PackedStringColumn;

inline void append_decoded_seq_encoded(PackedStringColumn& out, const uint8_t* packed_seq, const uint32_t n_bases);
inline void append_encoded_qual_native(PackedStringColumn& out, const uint8_t* qual_ptr, const uint32_t n_bases);

// Comma-separated values of a B array tag. Integer element types are written as
// integers: routing them through double and the default stream precision loses
// digits above a million, so a B:I element of 4000000000 came out as "4e+09".
// The int8 and uint8 types are cast so that they are written as numbers and not
// as characters.
template <typename T>
std::string join_numeric_vector(const std::vector<T>& x) {
  std::ostringstream oss;
  for (size_t i = 0; i < x.size(); ++i) {
    if (i > 0) oss << ',';
    if (std::is_integral<T>::value) {
      if (std::is_signed<T>::value) {
        oss << static_cast<long long>(x[i]);
      } else {
        oss << static_cast<unsigned long long>(x[i]);
      }
    } else {
      oss << static_cast<double>(x[i]);
    }
  }
  return oss.str();
}

// Defined below, with the CIGAR accessors: true when the record's CIGAR field
// holds the long-CIGAR placeholder and the real CIGAR is in its CG tag.
struct BsCigar;
static inline BsCigar bs_cigar(pbam1_t& read);
static bool bs_cigar_came_from_cg(pbam1_t& read);

// BAMSCALER FIX for an ompBAM 1.16.0 defect: pbam1_t::tagVal_c() declares the
// tag's byte offset within the record as `int8_t tag_pos`, where every other
// accessor of the same file declares it `uint32_t`. An offset of 128 or more
// therefore wraps negative and the value is read from up to 128 bytes before
// the tag, returning an arbitrary byte of the record. That offset is reached
// by any record longer than about 54 bases, so every `c`-typed tag of an
// ordinary sequencing run is affected -- bowtie2 writes its alignment scores
// AS and XS as `c` whenever they fit in a signed byte, which for a negative
// score is most of the time.
//
// p_tagVal() computes the same address with the correct width and has a 'c'
// branch, so reading the byte through it needs no patched copy of the file:
// one line of our own replaces the two call sites. If upstream ever drops the
// 'c' branch from p_tagVal() this returns NULL and the read below would fault,
// so the assertion is kept explicit rather than implied.
static inline int8_t bs_tag_val_c(pbam1_t& read, const std::string& tag) {
  const char* p = read.p_tagVal(tag);
  if (p == NULL) return 0;  // as tagVal_c() reports a tag it cannot read
  int8_t v;
  std::memcpy(&v, p, sizeof(v));
  return v;
}

// Open a BAM and read its header, reporting a failure the way R expects.
//
// ompBAM writes the reason an open or a header read failed to the console (its
// `cout` is Rcpp::Rcout, see the top of this file). That reaches the user as
// bare output, which no handler around the calling code can catch and which
// prints even when the caller goes on to handle the error, while the condition
// R does raise says only that something failed and does not name the file. The
// stream is redirected for the duration of the call so that the reason travels
// in the R condition instead, with the file named.
//
// Returns the number of reference sequences, which is zero for an unaligned
// BAM. Callers must accept zero; only a negative return is a failure, and this
// function has raised an R error by then.
static int bs_open_bam(pbam_in& inbam,
                       const std::string& bam_file,
                       const int threads,
                       std::vector<std::string>& chr_names,
                       std::vector<uint32_t>& chr_lens) {
  std::ostringstream captured;
  std::streambuf* const previous = Rcpp::Rcout.rdbuf(captured.rdbuf());
  bs_ompbam_clear_missing_eof();
  int open_rc;
  try {
    open_rc = inbam.openFile(bam_file, threads);
  } catch (...) {
    Rcpp::Rcout.rdbuf(previous);
    throw;
  }
  const int chrom_count =
    (open_rc == 0) ? inbam.obtainChrs(chr_names, chr_lens) : -1;
  const bool missing_eof = bs_ompbam_missing_eof();
  Rcpp::Rcout.rdbuf(previous);

  if (open_rc != 0 || chrom_count < 0) {
    std::string reason = captured.str();
    while (!reason.empty() &&
           (reason[reason.size() - 1] == '\n' ||
            reason[reason.size() - 1] == '\r')) {
      reason.erase(reason.size() - 1);
    }
    if (reason.empty()) {
      reason = (open_rc != 0) ? "the file could not be opened"
                              : "the header could not be read";
    }
    stop("Failed to read '%s': %s", bam_file, reason);
  }

  if (missing_eof) {
    // As Rsamtools does for the same file: read it, and say so.
    Rf_warning(
      "'%s' has no BGZF end-of-file block, so it may be truncated; "
      "reading it anyway, as samtools and Rsamtools::scanBam() do",
      bam_file.c_str()
    );
  }

  // The header's own consistency, checked once here so that every entry point
  // gets the same answer. Both of these are out of spec, and both reached the
  // caller as fact: a duplicated name became a factor with a repeated level
  // (which validObject() rejects) and an RleList with two elements of the same
  // name, and a length above the signed range became a negative seqlength.
  // samtools and the standard readers refuse such a file.
  std::unordered_set<std::string> seen;
  seen.reserve(static_cast<size_t>(chrom_count) * 2U + 1U);
  for (int c = 0; c < chrom_count; ++c) {
    const std::string& nm = chr_names[static_cast<size_t>(c)];
    if (!seen.insert(nm).second) {
      stop("'%s' has a corrupt header: reference name '%s' appears more than "
           "once, and SAM requires @SQ SN to be unique", bam_file, nm);
    }
    // SAM v1 bounds @SQ LN to [1, 2^31-1]; R has no wider integer for it.
    if (chr_lens[static_cast<size_t>(c)] > static_cast<uint32_t>(INT_MAX)) {
      stop("'%s' has a corrupt header: reference '%s' declares a length of "
           "%s, above the %d that SAM allows",
           bam_file, nm,
           std::to_string(
             static_cast<unsigned long>(chr_lens[static_cast<size_t>(c)])),
           INT_MAX);
    }
  }
  return chrom_count;
}

// Why a record cannot be trusted, or 0 when it can. ompBAM's own validate()
// checks the record's block size and the arithmetic of its tag region, which
// leaves two ways for a corrupt record to be parsed as if it were real.
enum BsRecordFault {
  BS_FAULT_NONE = 0,
  BS_FAULT_REF_ID = 1,   // names a reference the header does not have
  BS_FAULT_NAME_LEN = 2  // read name length of zero
};

static inline int bs_record_fault(pbam1_t& read, const int chrom_count) {
  // A read name is stored with its terminating NUL, so its length is at least
  // one. At zero, every field after the name is read one byte early: the probe
  // suite saw a CIGAR of "167773878?" and a GAlignments whose end preceded its
  // start, with njunc -1, which GAlignments' own validity method accepts.
  if (read.l_read_name() == 0) return BS_FAULT_NAME_LEN;
  // A reference id at or above the header's count is a reference that is not
  // in the file. It was treated as mapped, so rname and pos came back NA while
  // strand, mapq, qwidth and cigar kept real values -- a half-NA row that
  // scanBam() never produces, and which the GAlignments path dropped instead,
  // so the two disagreed on how many records the file holds.
  const int32_t ref_id = read.refID();
  if (ref_id >= chrom_count) return BS_FAULT_REF_ID;
  return BS_FAULT_NONE;
}

// True once any thread has found a corrupt record. The read loops test this
// before asking ompBAM for the next batch: a thread that found a fault stopped
// consuming its reads, and ompBAM refuses to refill a buffer that still holds
// some ("Thread 0 has reads remaining"), which would turn a precise complaint
// about the record into a generic decompression failure.
static inline bool bs_any_record_fault(const std::vector<int>& faults) {
  for (size_t i = 0; i < faults.size(); ++i) {
    if (faults[i] != BS_FAULT_NONE) return true;
  }
  return false;
}

// Raise the R error for whatever the threads found. Called after the parallel
// region, never inside one.
static void bs_stop_on_record_fault(const std::vector<int>& faults,
                                    const std::string& bam_file) {
  for (size_t i = 0; i < faults.size(); ++i) {
    if (faults[i] == BS_FAULT_NAME_LEN) {
      stop("'%s' has a corrupt record: its read name is of length zero, so "
           "every field after the name would be read from the wrong offset",
           bam_file);
    }
    if (faults[i] == BS_FAULT_REF_ID) {
      stop("'%s' has a corrupt record: it names a reference sequence that is "
           "not in the header", bam_file);
    }
  }
}

std::string extract_tag_as_string(pbam1_t& read, const std::string& tag) {
  // htslib moves a long CIGAR out of the CG tag into the CIGAR field and then
  // deletes the tag, so Rsamtools::scanBam() reports no CG value for such a
  // record. Report none either, rather than the raw operation array.
  if (tag.size() == 2U && tag[0] == 'C' && tag[1] == 'G' &&
      bs_cigar_came_from_cg(read)) {
    return TAG_NA_SENTINEL;
  }
  const char type = read.Tag_Type(tag);
  switch (type) {
    case 'A': {
      const char v = read.tagVal_A(tag);
      if (v == '\0') return TAG_NA_SENTINEL;
      return std::string(1, v);
    }
    case 'c':
      // BAMSCALER FIX, as bs_tag_val_c() above: not read.tagVal_c().
      return std::to_string(static_cast<int>(bs_tag_val_c(read, tag)));
    case 'C':
      return std::to_string(static_cast<unsigned int>(read.tagVal_C(tag)));
    case 's':
      return std::to_string(static_cast<int>(read.tagVal_s(tag)));
    case 'S':
      return std::to_string(static_cast<unsigned int>(read.tagVal_S(tag)));
    case 'i':
      return std::to_string(read.tagVal_i(tag));
    case 'I':
      return std::to_string(read.tagVal_I(tag));
    case 'f': {
      std::ostringstream oss;
      oss << read.tagVal_f(tag);
      return oss.str();
    }
    case 'Z': {
      std::string out;
      const int ret = read.tagVal_Z(tag, out);
      if (ret < 0) return TAG_NA_SENTINEL;
      if (!out.empty() && out.back() == '\0') out.pop_back();
      return out;
    }
    case 'H':
      // A hexadecimal byte array, deprecated in the SAM specification. ompBAM
      // offers no accessor that returns its bytes -- p_tagVal() has no branch
      // for the type -- so the value is reported as NA. src/ompbam_patch.hpp
      // corrects the separate ompBAM defect that made one H tag void every
      // other tag of the same record; the rest of a record's tags are
      // therefore read normally. Documented in ?bam_read.
      return TAG_NA_SENTINEL;
    case 'B': {
      const char subtype = read.Tag_Subtype(tag);
      switch (subtype) {
        case 'c': {
          std::vector<int8_t> out;
          if (read.tagVal_B(tag, out) < 0) return TAG_NA_SENTINEL;
          return join_numeric_vector(out);
        }
        case 'C': {
          std::vector<uint8_t> out;
          if (read.tagVal_B(tag, out) < 0) return TAG_NA_SENTINEL;
          return join_numeric_vector(out);
        }
        case 's': {
          std::vector<int16_t> out;
          if (read.tagVal_B(tag, out) < 0) return TAG_NA_SENTINEL;
          return join_numeric_vector(out);
        }
        case 'S': {
          std::vector<uint16_t> out;
          if (read.tagVal_B(tag, out) < 0) return TAG_NA_SENTINEL;
          return join_numeric_vector(out);
        }
        case 'i': {
          std::vector<int32_t> out;
          if (read.tagVal_B(tag, out) < 0) return TAG_NA_SENTINEL;
          return join_numeric_vector(out);
        }
        case 'I': {
          std::vector<uint32_t> out;
          if (read.tagVal_B(tag, out) < 0) return TAG_NA_SENTINEL;
          return join_numeric_vector(out);
        }
        case 'f': {
          std::vector<float> out;
          if (read.tagVal_B(tag, out) < 0) return TAG_NA_SENTINEL;
          return join_numeric_vector(out);
        }
        default:
          return TAG_NA_SENTINEL;
      }
    }
    default:
      return TAG_NA_SENTINEL;
  }
}

List raw_list_from_bytes(const std::vector<std::vector<uint8_t> >& buffers) {
  const R_xlen_t n = static_cast<R_xlen_t>(buffers.size());
  List out(n);
  for (R_xlen_t i = 0; i < n; ++i) {
    const std::vector<uint8_t>& src = buffers[static_cast<size_t>(i)];
    RawVector dst(static_cast<R_xlen_t>(src.size()));
    if (!src.empty()) {
      std::copy(src.begin(), src.end(), dst.begin());
    }
    out[i] = dst;
  }
  return out;
}

// Reserve with geometric growth: only reallocate when capacity is insufficient,
// and then grow to at least 2x the current capacity. A plain reserve(target)
// with a per-batch increasing target reallocates to exactly `target` every
// batch, copying ALL accumulated data each time -- O(batches x total) copying
// that dominated the read loop's serial merge (~163s on a 229M-read file).
template <typename T>
static inline void bs_grow_reserve(std::vector<T>& v, const size_t target) {
  if (target > v.capacity()) {
    v.reserve(std::max(target, v.capacity() * 2U));
  }
}

struct PackedStringColumn {
  std::vector<size_t> offsets;
  std::vector<size_t> lengths;
  std::vector<char> bytes;

  void clear() {
    offsets.clear();
    lengths.clear();
    bytes.clear();
  }

  void reserve(const size_t n_strings, const size_t n_bytes) {
    if (n_strings > 0U) {
      bs_grow_reserve(offsets, n_strings);
      bs_grow_reserve(lengths, n_strings);
    }
    if (n_bytes > 0U) {
      bs_grow_reserve(bytes, n_bytes);
    }
  }

  size_t size() const {
    return offsets.size();
  }

  size_t bytes_size() const {
    return bytes.size();
  }

  void append(const char* ptr, const size_t len) {
    const size_t offset = bytes.size();
    offsets.push_back(offset);
    lengths.push_back(len);
    if (ptr != NULL && len > 0U) {
      bytes.resize(offset + len);
      std::memcpy(bytes.data() + offset, ptr, len);
    }
  }

  void append(const std::string& value) {
    append(value.data(), value.size());
  }

  void append_from(const PackedStringColumn& other) {
    const size_t base = bytes.size();
    bs_grow_reserve(offsets, offsets.size() + other.offsets.size());
    bs_grow_reserve(lengths, lengths.size() + other.lengths.size());
    bs_grow_reserve(bytes, bytes.size() + other.bytes.size());

    for (size_t i = 0; i < other.offsets.size(); ++i) {
      offsets.push_back(base + other.offsets[i]);
      lengths.push_back(other.lengths[i]);
    }
    bytes.insert(bytes.end(), other.bytes.begin(), other.bytes.end());
  }
};

// Fill `out` with DNAString *internal* encoding: BAM nt16 codes 1-15 map to
// themselves and code 0 ('=') maps to 16, exactly matching the byte layout a
// DNAStringSet's shared pool holds (verified against Rsamtools::scanBam). This
// skips the ASCII intermediate entirely — the nibble becomes the pool byte.
inline void append_decoded_seq_encoded(PackedStringColumn& out, const uint8_t* packed_seq, const uint32_t n_bases) {
  static const char enc[16] = {
    16, 1, 2, 3,
    4, 5, 6, 7,
    8, 9, 10, 11,
    12, 13, 14, 15
  };

  const size_t offset = out.bytes.size();
  const size_t len = static_cast<size_t>(n_bases);
  out.offsets.push_back(offset);
  out.lengths.push_back(len);

  if (len == 0U || packed_seq == NULL) return;

  out.bytes.resize(offset + len);
  char* dst = out.bytes.data() + offset;

  const uint32_t n_pairs = n_bases >> 1;
  uint32_t j = 0U;
  for (uint32_t i = 0; i < n_pairs; ++i) {
    const uint8_t byte = packed_seq[i];
    dst[j++] = enc[static_cast<uint8_t>((byte >> 4) & 0x0FU)];
    dst[j++] = enc[static_cast<uint8_t>(byte & 0x0FU)];
  }

  if ((n_bases & 1U) != 0U) {
    const uint8_t byte = packed_seq[n_pairs];
    dst[j] = enc[static_cast<uint8_t>((byte >> 4) & 0x0FU)];
  }
}

// Fill `out` with PhredQuality bytes exactly as Rsamtools::scanBam does: full
// read width, each byte (q + 33) & 0xFF. A missing quality string (ompBAM fills
// it with 0xFF to l_seq) therefore becomes width-many 0x20 (space) bytes, NOT a
// width-1 "*". This matches scanBam byte-for-byte.
inline void append_encoded_qual_native(PackedStringColumn& out, const uint8_t* qual_ptr, const uint32_t n_bases) {
  const size_t offset = out.bytes.size();
  const size_t len = static_cast<size_t>(n_bases);
  out.offsets.push_back(offset);
  out.lengths.push_back(len);

  if (len == 0U || qual_ptr == NULL) return;

  out.bytes.resize(offset + len);
  char* dst = out.bytes.data() + offset;
  for (uint32_t i = 0; i < n_bases; ++i) {
    dst[static_cast<size_t>(i)] =
        static_cast<char>((static_cast<unsigned int>(qual_ptr[i]) + 33U) & 0xFFU);
  }
}

CharacterVector packed_strings_to_character(const PackedStringColumn& packed) {
  const R_xlen_t n = static_cast<R_xlen_t>(packed.size());
  SEXP out = PROTECT(Rf_allocVector(STRSXP, n));
  SEXP empty = Rf_mkCharLen("", 0);

  for (R_xlen_t i = 0; i < n; ++i) {
    const size_t idx = static_cast<size_t>(i);
    const size_t offset = packed.offsets[idx];
    const size_t len = packed.lengths[idx];
    if (len == 0U) {
      SET_STRING_ELT(out, i, empty);
    } else {
      SET_STRING_ELT(
        out,
        i,
        Rf_mkCharLen(packed.bytes.data() + offset, static_cast<int>(len))
      );
    }
  }

  UNPROTECT(1);
  return CharacterVector(out);
}

// Like packed_strings_to_character, but with a small direct-mapped CHARSXP cache
// in front of Rf_mkCharLen. Intended for highly repetitive columns (CIGAR: a few
// distinct strings cover almost all reads), where it replaces R's global
// string-cache hash probe with a local table hit. Correctness never depends on
// the cache: mkCharLen interns via R's global CHARSXP cache, so hit, miss and
// collision all yield identical CHARSXPs.
// GC safety: `out` is PROTECTed for the cache's whole lifetime and every cached
// SEXP is installed into `out` via SET_STRING_ELT *before* it is cached, so each
// cached CHARSXP stays reachable from `out` (STRSXP elements are strong
// references and are never cleared). The cache is call-local (never static) and
// runs on the main thread only.
CharacterVector packed_strings_to_character_cached(const PackedStringColumn& packed) {
  const R_xlen_t n = static_cast<R_xlen_t>(packed.size());
  SEXP out = PROTECT(Rf_allocVector(STRSXP, n));
  SEXP empty = Rf_mkCharLen("", 0);

  struct Entry { uint32_t len; char str[24]; SEXP cs; };
  // 2^20 slots (~32 MB, transient): comfortably above the distinct-value count of
  // real CIGAR columns (e.g. 667k distinct in a 226M-read ATAC BAM), so the
  // direct-mapped table does not thrash.
  std::vector<Entry> cache(static_cast<size_t>(1) << 20);  // len==0 -> empty slot

  for (R_xlen_t i = 0; i < n; ++i) {
    const size_t idx = static_cast<size_t>(i);
    const char* p = packed.bytes.data() + packed.offsets[idx];
    const size_t len = packed.lengths[idx];
    if (len == 0U) {
      SET_STRING_ELT(out, i, empty);
      continue;
    }
    if (len <= 23U) {
      uint32_t h = 2166136261u;  // FNV-1a over (bytes, len)
      for (size_t k = 0; k < len; ++k) {
        h ^= static_cast<uint8_t>(p[k]);
        h *= 16777619u;
      }
      Entry& e = cache[h & 0xFFFFFu];
      if (e.len == static_cast<uint32_t>(len) && std::memcmp(e.str, p, len) == 0) {
        SET_STRING_ELT(out, i, e.cs);  // hit: no R API call at all
        continue;
      }
      SEXP cs = Rf_mkCharLen(p, static_cast<int>(len));
      SET_STRING_ELT(out, i, cs);      // root in `out` BEFORE caching
      e.len = static_cast<uint32_t>(len);
      std::memcpy(e.str, p, len);
      e.cs = cs;                        // direct-mapped overwrite
    } else {
      // Long CIGARs (exotic / long-read) fall back to the plain path.
      SET_STRING_ELT(out, i, Rf_mkCharLen(p, static_cast<int>(len)));
    }
  }

  UNPROTECT(1);
  return CharacterVector(out);
}

// Split threshold for the shared pool. A DNAStringSet/PhredQuality pool buffer,
// like R's SharedRaw and the IRanges start/width, is indexed by int, so a single
// buffer can hold up to INT_MAX bytes. Rsamtools::scanBam uses exactly this
// limit, so matching it means any result scanBam can produce (< INT_MAX bytes)
// takes our single-buffer path and is byte-for-byte identical() to scanBam;
// only a > INT_MAX result (which scanBam cannot return either) splits into
// multiple buffers. `total < BS_TAG_CAP` keeps every start+1 within int.
static const size_t BS_TAG_CAP = 2147483647U;  // INT_MAX

// Build a DNAStringSet / PhredQuality from a merged PackedStringColumn, sharing
// its `bytes` buffer as the XStringSet pool (one memcpy, no per-element CHARSXP).
// `classname`/`element_type` select the S4 type: ("DNAStringSet","DNAString")
// or ("PhredQuality","BString"). Single buffer when total < BS_TAG_CAP (the
// whole benchmark, identical() to scanBam); multi-buffer only above that.
Rcpp::RObject xstringset_from_packed(const PackedStringColumn& col,
                                     const char* classname,
                                     const char* element_type) {
  const R_xlen_t n = static_cast<R_xlen_t>(col.size());
  const size_t total = col.bytes.size();

  if (n == 0) {
    // No records: scanBam returns an object whose shared pool holds no buffer
    // at all, so build it from an empty list of tags rather than from one
    // zero-length buffer, which would leave the pool holding an element and
    // make the result differ from scanBam's by that slot alone.
    SEXP tags = PROTECT(Rf_allocVector(VECSXP, 0));
    SEXP st = PROTECT(Rf_allocVector(INTSXP, 0));
    SEXP wd = PROTECT(Rf_allocVector(INTSXP, 0));
    SEXP grp = PROTECT(Rf_allocVector(INTSXP, 0));
    SEXP ans = PROTECT(bs_new_xrawlist(classname, element_type, tags, st, wd, grp));
    Rcpp::RObject result(ans);
    UNPROTECT(5);
    return result;
  }

  SEXP st = PROTECT(Rf_allocVector(INTSXP, n));
  SEXP wd = PROTECT(Rf_allocVector(INTSXP, n));
  int* stp = INTEGER(st);
  int* wdp = INTEGER(wd);

  if (total < BS_TAG_CAP) {
    // Single shared buffer — identical() to Rsamtools::scanBam.
    SEXP tag = PROTECT(Rf_allocVector(RAWSXP, static_cast<R_xlen_t>(total)));
    if (total > 0U) std::memcpy(RAW(tag), col.bytes.data(), total);  // the only copy
    for (R_xlen_t i = 0; i < n; ++i) {
      const size_t idx = static_cast<size_t>(i);
      stp[i] = static_cast<int>(col.offsets[idx]) + 1;  // 1-based within the tag
      wdp[i] = static_cast<int>(col.lengths[idx]);
    }
    SEXP ans = PROTECT(bs_new_xrawlist_single(classname, element_type, tag, st, wd));
    Rcpp::RObject result(ans);
    UNPROTECT(4);  // st, wd, tag, ans
    return result;
  }

  // Multi-buffer: total decoded bytes exceed BS_TAG_CAP (> ~2 GB). Split at read
  // boundaries into pool buffers each < BS_TAG_CAP. Content-correct; no single-
  // buffer identical() reference exists (scanBam cannot return > 2 GB either).
  SEXP grp = PROTECT(Rf_allocVector(INTSXP, n));
  int* gp = INTEGER(grp);
  std::vector<size_t> tag_first_read;  // first read index of each pool buffer
  tag_first_read.push_back(0U);
  size_t cur = 0U;       // bytes accumulated in the current tag
  int gcur = 1;          // 1-based current tag index
  size_t tag_base = 0U;  // byte offset (in col.bytes) where the current tag starts
  for (R_xlen_t i = 0; i < n; ++i) {
    const size_t idx = static_cast<size_t>(i);
    const size_t w = col.lengths[idx];
    if (cur > 0U && cur + w > BS_TAG_CAP) {  // start a new tag at read i
      ++gcur;
      tag_base = col.offsets[idx];
      cur = 0U;
      tag_first_read.push_back(idx);
    }
    stp[i] = static_cast<int>(col.offsets[idx] - tag_base) + 1;  // within-tag 1-based
    wdp[i] = static_cast<int>(w);
    gp[i] = gcur;
    cur += w;
  }
  const int ntags = gcur;
  SEXP tags = PROTECT(Rf_allocVector(VECSXP, ntags));
  for (int t = 0; t < ntags; ++t) {
    const size_t r0 = tag_first_read[static_cast<size_t>(t)];
    const size_t b0 = col.offsets[r0];
    const size_t b1 = (static_cast<size_t>(t) + 1U < tag_first_read.size())
                          ? col.offsets[tag_first_read[static_cast<size_t>(t) + 1U]]
                          : total;
    const size_t sz = b1 - b0;
    SEXP tag = Rf_allocVector(RAWSXP, static_cast<R_xlen_t>(sz));
    SET_VECTOR_ELT(tags, t, tag);
    if (sz > 0U) std::memcpy(RAW(tag), col.bytes.data() + b0, sz);
  }
  SEXP ans = PROTECT(bs_new_xrawlist(classname, element_type, tags, st, wd, grp));
  Rcpp::RObject result(ans);
  UNPROTECT(5);  // st, wd, grp, tags, ans
  return result;
}

// ---------------------------------------------------------------------------
// Typed tag accumulation.
//
// Rsamtools::scanBam returns numeric SAM tags with their native R type (e.g.
// NM:i as an integer vector, a float tag as a numeric vector), reserving
// character output for A/Z/H/B tags. BamScaleR mirrors that here: each tag column
// is accumulated as the widest type it needs, so a homogeneous numeric tag never
// pays for per-value string formatting or per-value CHARSXP allocation. Columns
// only fall back to character when a genuinely non-numeric value appears.
// ---------------------------------------------------------------------------

enum TagKind : uint8_t {
  TAG_EMPTY = 0,  // no concrete value observed yet (only absent/NA)
  TAG_INT   = 1,  // integer-valued numeric tag
  TAG_DBL   = 2,  // real-valued numeric tag (float seen, or int out of R range)
  TAG_STR   = 3   // character tag (A/Z/H/B), or numeric promoted after a string
};

// One probed value from a single read.
struct TagValue {
  uint8_t kind;       // 0 = absent/NA, 1 = numeric, 2 = string
  double num;         // valid when kind == 1
  bool is_integer;    // numeric came from an integer BAM type
  bool int_safe;      // numeric fits in an R integer
  std::string str;    // valid when kind == 2
};

inline std::string format_tag_num(const double v, const bool as_integer) {
  if (as_integer) {
    return std::to_string(static_cast<long long>(v));
  }
  std::ostringstream oss;
  oss << static_cast<float>(v);
  return oss.str();
}

TagValue probe_tag(pbam1_t& read, const std::string& tag) {
  TagValue tv;
  tv.kind = 0;
  tv.num = NA_REAL;
  tv.is_integer = true;
  tv.int_safe = true;

  const char type = read.Tag_Type(tag);
  switch (type) {
    // BAMSCALER FIX, as bs_tag_val_c() above: not read.tagVal_c().
    case 'c': tv.kind = 1; tv.num = static_cast<double>(static_cast<int>(bs_tag_val_c(read, tag))); break;
    case 'C': tv.kind = 1; tv.num = static_cast<double>(static_cast<unsigned int>(read.tagVal_C(tag))); break;
    case 's': tv.kind = 1; tv.num = static_cast<double>(static_cast<int>(read.tagVal_s(tag))); break;
    case 'S': tv.kind = 1; tv.num = static_cast<double>(static_cast<unsigned int>(read.tagVal_S(tag))); break;
    case 'i': tv.kind = 1; tv.num = static_cast<double>(read.tagVal_i(tag)); break;
    case 'I': {
      const uint32_t v = read.tagVal_I(tag);
      tv.kind = 1;
      tv.num = static_cast<double>(v);
      if (v > 2147483647u) tv.int_safe = false;
      break;
    }
    case 'f':
      tv.kind = 1;
      tv.is_integer = false;
      tv.int_safe = false;
      tv.num = static_cast<double>(read.tagVal_f(tag));
      break;
    case 'A':
    case 'Z':
    case 'H':
    case 'B':
      tv.str = extract_tag_as_string(read, tag);
      // extract_tag_as_string() returns the absent-value sentinel for a tag it
      // reports as having no value -- the CG tag of a record whose long CIGAR
      // htslib would have moved into the CIGAR field, which scanBam() reports
      // no value for. Such a record has no value of this tag, so report it as
      // absent rather than as a string that happens to decode to NA: a column
      // that is absent for every record then comes back as the logical NA
      // column TagColumn::finalize() gives, which is what the reference
      // readers return.
      tv.kind = (tv.str == TAG_NA_SENTINEL) ? 0 : 2;
      break;
    default:
      tv.kind = 0;  // tag absent / unknown type -> NA
      break;
  }
  return tv;
}

struct TagColumn {
  uint8_t kind = TAG_EMPTY;
  size_t n = 0U;          // records represented (num/str size once kind is known)
  bool int_safe = true;   // all integer values fit in an R integer
  std::vector<double> num;
  PackedStringColumn str;

  void clear() {
    kind = TAG_EMPTY;
    n = 0U;
    int_safe = true;
    num.clear();
    str.clear();
  }

  void reserve(const size_t hint) {
    if (hint == 0U) return;
    if (kind == TAG_STR) {
      str.reserve(hint, 0U);
    } else {
      bs_grow_reserve(num, hint);
    }
  }

  // Convert already-accumulated entries to string form (numeric -> formatted,
  // deferred absents -> NA sentinel). Only hit on the rare mixed-type column.
  void promote_to_str() {
    if (kind == TAG_STR) return;
    PackedStringColumn s;
    s.reserve(n, 0U);
    if (kind == TAG_EMPTY) {
      for (size_t i = 0; i < n; ++i) s.append(TAG_NA_SENTINEL);
    } else {
      const bool as_integer = (kind == TAG_INT);
      for (size_t i = 0; i < num.size(); ++i) {
        if (R_IsNA(num[i])) {
          s.append(TAG_NA_SENTINEL);
        } else {
          s.append(format_tag_num(num[i], as_integer));
        }
      }
    }
    str = std::move(s);
    num.clear();
    num.shrink_to_fit();
    kind = TAG_STR;
  }

  // Bring the column up to a numeric kind, materializing deferred absents.
  void ensure_numeric(const uint8_t target) {
    if (kind == TAG_EMPTY) {
      num.assign(n, NA_REAL);
      kind = target;
    } else {
      kind = target;  // INT -> DBL widening; stored values are already double
    }
  }

  void append(const TagValue& tv) {
    if (tv.kind == 1) {           // numeric value
      if (kind == TAG_STR) {
        str.append(format_tag_num(tv.num, tv.is_integer));
      } else {
        const uint8_t want = tv.is_integer ? TAG_INT : TAG_DBL;
        if (kind == TAG_EMPTY) {
          ensure_numeric(want);
        } else if (want == TAG_DBL && kind == TAG_INT) {
          kind = TAG_DBL;         // widen INT -> DBL, never narrow
        }
        if (!tv.int_safe) int_safe = false;
        num.push_back(tv.num);
      }
    } else if (tv.kind == 2) {    // string value
      if (kind != TAG_STR) promote_to_str();
      str.append(tv.str);
    } else {                      // absent / NA
      if (kind == TAG_STR) {
        str.append(TAG_NA_SENTINEL);
      } else if (kind != TAG_EMPTY) {
        num.push_back(NA_REAL);
      }
      // TAG_EMPTY: defer; materialized when the kind is decided.
    }
    ++n;
  }

  // Concatenate another thread's column onto this one, widening as needed.
  void merge(TagColumn& other) {
    const uint8_t target = std::max(kind, other.kind);
    if (target == TAG_EMPTY) {
      n += other.n;
      return;
    }
    if (target == TAG_STR) {
      promote_to_str();
      other.promote_to_str();
      str.append_from(other.str);
    } else {
      // target is TAG_INT or TAG_DBL
      if (kind == TAG_EMPTY) ensure_numeric(target); else kind = target;
      if (other.kind == TAG_EMPTY) other.ensure_numeric(target);
      if (!other.int_safe) int_safe = false;
      num.insert(num.end(), other.num.begin(), other.num.end());
    }
    n += other.n;
  }

  RObject finalize() const {
    if (kind == TAG_STR) {
      return packed_strings_to_character(str);
    }
    if (kind == TAG_INT && int_safe) {
      IntegerVector v(static_cast<R_xlen_t>(n));
      for (size_t i = 0; i < n; ++i) {
        v[static_cast<R_xlen_t>(i)] = R_IsNA(num[i]) ? NA_INTEGER : static_cast<int>(num[i]);
      }
      return v;
    }
    if (kind == TAG_INT || kind == TAG_DBL) {
      return NumericVector(num.begin(), num.end());
    }
    // TAG_EMPTY: no record of the file carried this tag, so the tag has no
    // type here and the column is logical NA -- what
    // GenomicAlignments::readGAlignments() returns for the same request. A
    // character column of NAs, as this returned before, instead says the tag
    // was found and held text, and makes the column's type depend on which
    // file was read.
    return LogicalVector(static_cast<R_xlen_t>(n), NA_LOGICAL);
  }
};

// Build an R factor directly from BAM reference ids. Levels are the header
// chromosome names, so the integer ref id (+1) is already the factor code.
// Unmapped / unset references (id < 0) become <NA>, matching Rsamtools::scanBam
// (which returns rname/mrnm as factors with NA for absent references).
IntegerVector factor_from_ids(
    const std::vector<int>& ref_ids,
    const std::vector<std::string>& chr_names
) {
  const R_xlen_t n = static_cast<R_xlen_t>(ref_ids.size());
  const int n_levels = static_cast<int>(chr_names.size());
  IntegerVector out(n);

  for (R_xlen_t i = 0; i < n; ++i) {
    const int ref_id = ref_ids[static_cast<size_t>(i)];
    out[i] = (ref_id >= 0 && ref_id < n_levels) ? (ref_id + 1) : NA_INTEGER;
  }

  out.attr("levels") = wrap(chr_names);
  out.attr("class") = "factor";
  return out;
}

// Build an R factor from strand codes (0 = "+", 1 = "-", 2 = "*", 3 = NA),
// matching the strand factor levels used by Rsamtools::scanBam /
// GenomicAlignments. scanBam() reports NA, not "*", for an unmapped record.
IntegerVector strand_factor_from_codes(const std::vector<int>& strand_codes) {
  const R_xlen_t n = static_cast<R_xlen_t>(strand_codes.size());
  IntegerVector out(n);

  for (R_xlen_t i = 0; i < n; ++i) {
    switch (strand_codes[static_cast<size_t>(i)]) {
      case 1:  out[i] = 2; break;           // "-"
      case 2:  out[i] = 3; break;           // "*"
      case 3:  out[i] = NA_INTEGER; break;  // unmapped: NA, as scanBam reports
      default: out[i] = 1; break;           // "+"
    }
  }

  out.attr("levels") = CharacterVector::create("+", "-", "*");
  out.attr("class") = "factor";
  return out;
}

// --- Long CIGARs: the CG tag -------------------------------------------------
//
// A BAM record holds its operation count in a 16-bit field, so a CIGAR of more
// than 65,535 operations cannot be stored there. The format writes a
// two-operation placeholder <l_seq>S<ref_len>N into the CIGAR field instead and
// carries the real CIGAR in a CG tag of type B, subtype I (SAM specification
// v1, section 4.2.2). Long-read alignments produce such records.
//
// htslib resolves the placeholder inside bam_read1(), so Rsamtools::scanBam()
// and GenomicAlignments::readGAlignments() return the real CIGAR. ompBAM
// 1.16.0 attempts the same in pbam1_t::cigar_size() but passes the packed
// op_len<<4|op element to cigar_op_to_char(), which takes the 4-bit operation
// code and returns '\0' for anything above 8; for an 80,000-operation read the
// packed value is (80000 << 4) | 4, the test fails, and ompBAM returns the
// placeholder itself -- two operations and the wrong reference span, with no
// warning. bs_cigar() resolves the record here, so that the three places this
// package reads a CIGAR (the cigar column, the `which` overlap span and
// coverage) agree with the standard readers.
//
// The conditions match htslib's bam_tag2cigar(), so that a record htslib leaves
// alone is left alone here too: the operation count is 2, the first operation
// is a soft clip of l_seq bases, a CG tag of type B subtype I is present, and
// its element count is at least 2 and below 2^29. A record whose CIGAR
// genuinely begins with a soft clip of every base -- 100S50N on a 100-base
// read -- therefore keeps its own CIGAR when it carries no CG tag.
//
// An ompBAM that resolves the tag itself reports an operation count above the
// 16-bit field's range from cigar_size() and returns a pointer into the tag
// from cigar(). bs_cigar() recognises that and passes it through, so this
// package stays correct against a fixed ompBAM as well as a broken one.
struct BsCigar {
  const char* raw;  // packed operations, little-endian, possibly unaligned
  uint32_t n;       // number of operations
  bool from_cg;     // the real CIGAR was taken from the record's CG tag

  // A record's CIGAR field begins at an offset set by the read-name length, and
  // a CG tag's payload at one set by every tag before it, so neither is
  // reliably 4-byte aligned. A memcpy of a constant size compiles to a single
  // load and keeps the access defined.
  inline uint32_t operator[](uint32_t k) const {
    uint32_t v;
    std::memcpy(&v, raw + static_cast<size_t>(k) * 4U, sizeof(v));
    return v;
  }
};

static inline BsCigar bs_cigar(pbam1_t& read) {
  BsCigar out;
  out.raw = NULL;
  out.n = 0U;
  out.from_cg = false;

  const uint32_t declared = read.cigar_size();
  const uint32_t* field = read.cigar();
  if (field == NULL) return out;
  out.raw = reinterpret_cast<const char*>(field);

  // ompBAM resolved the tag itself: a count the CIGAR field cannot hold, and a
  // pointer into the tag.
  if (declared > 65535U) {
    out.n = declared;
    out.from_cg = true;
    return out;
  }

  // Otherwise `field` is the record's own CIGAR field. Its count comes from the
  // record, not from cigar_size(), which reports 0 for a placeholder-shaped
  // record whose CG tag it did not find.
  out.n = static_cast<uint32_t>(read.n_cigar_op());
  if (out.n != 2U) return out;

  const uint32_t op0 = out[0];
  if ((op0 & 0xFU) != 4U) return out;          // first operation is not S
  if ((op0 >> 4) != read.l_seq()) return out;  // ... or does not span the read
  if (read.Tag_Type("CG") != 'B') return out;
  if (read.Tag_Subtype("CG") != 'I') return out;
  const uint32_t cg_n = read.Tag_Size("CG");
  if (cg_n < 2U || cg_n >= (1U << 29)) return out;  // htslib's bounds
  const char* cg = read.p_tagVal("CG");
  if (cg == NULL) return out;

  out.raw = cg;
  out.n = cg_n;
  out.from_cg = true;
  return out;
}

static bool bs_cigar_came_from_cg(pbam1_t& read) {
  return bs_cigar(read).from_cg;
}

// Query bases a record's CIGAR consumes: M, I, S, = and X. This, and not the
// stored SEQ length, is what Rsamtools::scanBam() reports as `qwidth`; the two
// differ for a record whose SEQ is "*", where the CIGAR still gives the query
// length and l_seq is 0.
static inline int bs_query_span(pbam1_t& read) {
  static const uint32_t CONSUMES_QUERY =
    (1U << 0) | (1U << 1) | (1U << 4) | (1U << 7) | (1U << 8);
  const BsCigar cig = bs_cigar(read);
  if (cig.raw == NULL) return 0;
  int64_t span = 0;
  for (uint32_t k = 0; k < cig.n; ++k) {
    const uint32_t e = cig[k];
    const uint32_t op = e & 0xFU;
    if (op <= 8U && ((CONSUMES_QUERY >> op) & 1U) != 0U) {
      span += static_cast<int64_t>(e >> 4);
    }
  }
  return span > INT_MAX ? NA_INTEGER : static_cast<int>(span);
}

// Replace the flagged elements of a character vector with NA.
static inline void bs_set_na_at(SEXP v, const std::vector<int>& na_flags) {
  const R_xlen_t n = Rf_xlength(v);
  const R_xlen_t m = static_cast<R_xlen_t>(na_flags.size());
  for (R_xlen_t i = 0; i < n && i < m; ++i) {
    if (na_flags[static_cast<size_t>(i)] != 0) SET_STRING_ELT(v, i, NA_STRING);
  }
}

// Format a read's CIGAR into `dest` by walking the raw packed ops directly.
// Equivalent to pbam1_t::cigar(std::string&) but with manual digit formatting
// into a stack buffer: the ompBAM helper routes every op length through
// std::to_string, whose per-op heap allocation serialises 48 threads on the
// malloc arena (~450M allocations on a 229M-read file). `dest` keeps its
// capacity across reads, so the steady state allocates nothing.
//
// Returns true when every op has a code in 0..8 (MIDNSHP=X) and a non-zero
// length -- CIGARs that GAlignments' validity method always accepts. Anything
// else (an op code above 8, written as '?', or a zero-length op, which the
// validity method rejects in some positions) returns false so the caller runs
// validObject() on the result. This test is conservative: it never accepts a
// CIGAR the validity method rejects. `ref_span` receives the number of
// reference bases consumed (M, D, N, =, X), i.e. the GAlignments width.
static inline bool ga_format_cigar(pbam1_t& read, std::string& dest, int64_t& ref_span) {
  static const char GA_CIGAR_OPS[] = "MIDNSHP=X";
  static const uint32_t GA_CONSUMES_REF =
    (1U << 0) | (1U << 2) | (1U << 3) | (1U << 7) | (1U << 8);
  dest.clear();
  ref_span = 0;
  bool standard = true;
  const BsCigar cig = bs_cigar(read);
  const uint32_t nop = cig.n;
  if (cig.raw == NULL) return standard;
  for (uint32_t k = 0; k < nop; ++k) {
    const uint32_t e = cig[k];
    uint32_t v = e >> 4;
    const uint32_t op = e & 0xFU;
    if (v == 0U || op > 8U) {
      standard = false;
    } else if (((GA_CONSUMES_REF >> op) & 1U) != 0U) {
      ref_span += static_cast<int64_t>(v);
    }
    char tmp[12];
    int t = 12;
    if (v == 0U) {
      tmp[--t] = '0';
    } else {
      while (v > 0U) {
        tmp[--t] = static_cast<char>('0' + (v % 10U));
        v /= 10U;
      }
    }
    dest.append(tmp + t, static_cast<size_t>(12 - t));
    dest.push_back(op <= 8U ? GA_CIGAR_OPS[op] : '?');
  }
  return standard;
}

struct QueryInterval {
  int start;
  int end;
  std::string label;
};

using IntervalMap = std::unordered_map<std::string, std::vector<QueryInterval> >;

IntervalMap build_interval_map(
    const CharacterVector& seqnames,
    const IntegerVector& starts,
    const IntegerVector& ends,
    const CharacterVector& labels
) {
  IntervalMap out;
  if (seqnames.size() == 0) return out;

  for (R_xlen_t i = 0; i < seqnames.size(); ++i) {
    if (CharacterVector::is_na(seqnames[i]) || starts[i] == NA_INTEGER || ends[i] == NA_INTEGER) {
      continue;
    }

    QueryInterval interval;
    interval.start = std::max(1, static_cast<int>(starts[i]));
    interval.end = static_cast<int>(ends[i]);
    // A zero-width range (end < start) selects nothing, as in Rsamtools.
    if (interval.end < interval.start) continue;

    if (labels.size() == seqnames.size() && !CharacterVector::is_na(labels[i])) {
      interval.label = as<std::string>(labels[i]);
    } else {
      std::ostringstream oss;
      oss << as<std::string>(seqnames[i]) << ':' << interval.start << '-' << interval.end;
      interval.label = oss.str();
    }

    out[as<std::string>(seqnames[i])].push_back(interval);
  }

  return out;
}

// Number of reference positions an alignment covers (CIGAR M, D, N, =, X), as
// used for `which`: an alignment [pos, pos + span - 1] is kept when it
// overlaps a range, as Rsamtools does. At least 1, as htslib treats a record
// without reference-consuming operations.
int64_t overlap_span(pbam1_t& read) {
  static const uint32_t CONSUMES_REF =
    (1U << 0) | (1U << 2) | (1U << 3) | (1U << 7) | (1U << 8);
  const BsCigar cig = bs_cigar(read);
  const uint32_t nop = cig.n;
  int64_t span = 0;
  if (cig.raw != NULL) {
    for (uint32_t k = 0; k < nop; ++k) {
      const uint32_t e = cig[k];
      const uint32_t op = e & 0xFU;
      if (op <= 8U && ((CONSUMES_REF >> op) & 1U) != 0U) {
        span += static_cast<int64_t>(e >> 4);
      }
    }
  }
  return span > 0 ? span : 1;
}

// Stop, as Rsamtools does, when a `which` range names a sequence that is not
// in the BAM header (a range on an absent sequence would otherwise silently
// match nothing, e.g. "chr1" against a BAM that uses "1").
void check_which_seqnames(
    const CharacterVector& which_seqnames,
    const std::vector<std::string>& chr_names
) {
  const std::unordered_set<std::string> known(chr_names.begin(), chr_names.end());
  std::unordered_set<std::string> seen_missing;
  std::vector<std::string> missing;
  for (R_xlen_t i = 0; i < which_seqnames.size(); ++i) {
    if (CharacterVector::is_na(which_seqnames[i])) continue;
    const std::string nm = as<std::string>(which_seqnames[i]);
    if (known.count(nm) == 0 && seen_missing.insert(nm).second) {
      missing.push_back(nm);
    }
  }
  if (!missing.empty()) {
    std::string msg;
    for (size_t i = 0; i < missing.size(); ++i) {
      msg += (i ? "', '" : "'") + missing[i];
    }
    stop("seqlevels in `which` not in BAM header: %s'", msg);
  }
}

// TRUE when [start, end] (1-based, inclusive) overlaps a range on `seqname`;
// `label` gets the first such range in the order given. A record that
// overlaps several ranges is kept once, under the first. Only called when
// `which` was given; with no usable range nothing matches.
bool match_interval(
    const IntervalMap& intervals,
    const std::string& seqname,
    const int64_t start,
    const int64_t end,
    std::string& label
) {
  const auto it = intervals.find(seqname);
  if (it == intervals.end()) return false;

  const std::vector<QueryInterval>& vec = it->second;
  for (size_t i = 0; i < vec.size(); ++i) {
    if (start <= static_cast<int64_t>(vec[i].end) &&
        end >= static_cast<int64_t>(vec[i].start)) {
      label = vec[i].label;
      return true;
    }
  }
  return false;
}

}  // namespace

// [[Rcpp::export]]
CharacterVector decode_compact_seq_cpp(const List& seq_raw, const IntegerVector& qwidth) {
  // htslib's seq_nt16_str, except that code 0 decodes to '-' and not to '='.
  // Code 0 is SAM's "same as the reference" base, which is legal in SEQ. The
  // compatible path hands the packed bytes to Biostrings, whose DNA alphabet
  // has no '=' and which therefore reports that base as '-'; scanBam() does
  // the same, since it builds a DNAStringSet too. Decoding it as '=' here made
  // the two seqqual modes of this one reader disagree on a base letter, which
  // is the one thing a compact round-trip must never do.
  static const char nt16_map[16] = {
    '-', 'A', 'C', 'M',
    'G', 'R', 'S', 'V',
    'T', 'W', 'Y', 'H',
    'K', 'D', 'B', 'N'
  };

  const R_xlen_t n = seq_raw.size();
  if (qwidth.size() != n) {
    stop("`seq` and `qwidth` must have the same length");
  }

  SEXP out = PROTECT(Rf_allocVector(STRSXP, n));
  SEXP empty = Rf_mkCharLen("", 0);

  for (R_xlen_t i = 0; i < n; ++i) {
    const int width = qwidth[i];

    if (width == NA_INTEGER) {
      // Never silently decode to NA: the width is the only thing that makes
      // the packed bytes readable, so a missing one is a programming error,
      // not a missing sequence. bam_read() supplies it in `seq_width`.
      UNPROTECT(1);
      stop("Compact `seq` cannot be decoded: the width is NA. "
           "Use the `seq_width` column that bam_read() returns alongside "
           "`seq`; `qwidth` is NA for an unmapped record.");
    }
    if (width < 0) {
      UNPROTECT(1);
      stop("`qwidth` must be non-negative");
    }
    // The type is checked before the zero-width shortcut: taking the shortcut
    // first meant a non-raw element was diagnosed only when its width happened
    // to be non-zero, so decode_compact_seq(list("x", "y"), c(0L, 4L))
    // reported the second element and silently accepted the first.
    SEXP elt = seq_raw[i];
    if (TYPEOF(elt) != RAWSXP) {
      UNPROTECT(1);
      stop("Compact `seq` must be a list of raw vectors");
    }

    if (width == 0) {
      SET_STRING_ELT(out, i, empty);
      continue;
    }

    RawVector src(elt);
    // int64_t, because (width + 1) at width == INT_MAX overflows a signed int.
    // That is undefined behaviour, and in practice it made `needed` negative,
    // so the guard below passed, a 2 GB string was allocated, the decode loop
    // ran zero times and Rf_mkCharLen() then failed with an empty message
    // after about a minute. Every neighbouring width errored at once.
    const int64_t needed = (static_cast<int64_t>(width) + 1) / 2;
    // Exactly ceil(width / 2) bytes, which is what bam_read() always stores: a
    // longer entry means `seq` and `seq_width` were paired up wrongly by the
    // caller, and decoding it returned a silently truncated read.
    if (static_cast<int64_t>(src.size()) != needed) {
      UNPROTECT(1);
      stop("Compact `seq` entry does not hold exactly the bytes `qwidth` requires");
    }

    std::string decoded;
    decoded.resize(static_cast<size_t>(width));
    int j = 0;
    for (int64_t k = 0; k < needed && j < width; ++k) {
      const uint8_t byte = src[static_cast<R_xlen_t>(k)];
      decoded[static_cast<size_t>(j++)] = nt16_map[(byte >> 4) & 0x0F];
      if (j < width) {
        decoded[static_cast<size_t>(j++)] = nt16_map[byte & 0x0F];
      }
    }

    SET_STRING_ELT(out, i, Rf_mkCharLen(decoded.data(), width));
  }

  UNPROTECT(1);
  return CharacterVector(out);
}

// [[Rcpp::export]]
CharacterVector decode_compact_qual_cpp(const List& qual_raw) {
  const R_xlen_t n = qual_raw.size();
  SEXP out = PROTECT(Rf_allocVector(STRSXP, n));
  SEXP empty = Rf_mkCharLen("", 0);
  SEXP star = Rf_mkCharLen("*", 1);

  for (R_xlen_t i = 0; i < n; ++i) {
    SEXP elt = qual_raw[i];
    if (TYPEOF(elt) != RAWSXP) {
      UNPROTECT(1);
      stop("Compact `qual` must be a list of raw vectors");
    }

    RawVector src(elt);
    const R_xlen_t len = src.size();

    if (len == 0) {
      SET_STRING_ELT(out, i, empty);
      continue;
    }

    bool missing = true;
    std::string decoded;
    decoded.resize(static_cast<size_t>(len));
    for (R_xlen_t j = 0; j < len; ++j) {
      const uint8_t q = src[j];
      if (q != 255U) {
        missing = false;
      }
      const uint8_t phred = (q == 255U) ? 0U : q;
      decoded[static_cast<size_t>(j)] = static_cast<char>(phred + 33U);
    }

    if (missing) {
      SET_STRING_ELT(out, i, star);
    } else {
      SET_STRING_ELT(out, i, Rf_mkCharLen(decoded.data(), static_cast<int>(len)));
    }
  }

  UNPROTECT(1);
  return CharacterVector(out);
}

// [[Rcpp::export]]
List read_bam_cpp(
    const std::string& bam_file,
    const int n_threads,
    const int min_mapq,
    const bool include_unmapped,
    const bool include_seq,
    const bool include_qual,
    const bool compact_seqqual,
    const int flag_require_set,
    const int flag_require_unset,
    const CharacterVector& tag_names_r,
    const CharacterVector& which_seqnames,
    const IntegerVector& which_starts,
    const IntegerVector& which_ends,
    const CharacterVector& which_labels,
    const bool with_which_label,
    const int field_mask
) {
  const unsigned int threads = clamp_threads(n_threads);
  const int min_mapq_clamped = std::max(0, min_mapq);
  const uint32_t flag_set = static_cast<uint32_t>(std::max(0, flag_require_set));
  const uint32_t flag_unset = static_cast<uint32_t>(std::max(0, flag_require_unset));

  const int mask = std::max(0, field_mask);
  const bool need_qname = (mask & (1 << 0)) != 0;
  const bool need_flag = (mask & (1 << 1)) != 0;
  const bool need_rname = (mask & (1 << 2)) != 0;
  const bool need_strand = (mask & (1 << 3)) != 0;
  const bool need_pos = (mask & (1 << 4)) != 0;
  const bool need_qwidth = (mask & (1 << 5)) != 0;
  const bool need_mapq = (mask & (1 << 6)) != 0;
  const bool need_cigar = (mask & (1 << 7)) != 0;
  const bool need_mrnm = (mask & (1 << 8)) != 0;
  const bool need_mpos = (mask & (1 << 9)) != 0;
  const bool need_isize = (mask & (1 << 10)) != 0;
  const bool need_seq = include_seq && ((mask & (1 << 11)) != 0);
  const bool need_qual = include_qual && ((mask & (1 << 12)) != 0);
  const bool need_seq_compact = need_seq && compact_seqqual;
  const bool need_qual_compact = need_qual && compact_seqqual;

  std::vector<std::string> tag_names;
  tag_names.reserve(static_cast<size_t>(tag_names_r.size()));
  for (R_xlen_t i = 0; i < tag_names_r.size(); ++i) {
    if (CharacterVector::is_na(tag_names_r[i])) continue;
    tag_names.push_back(as<std::string>(tag_names_r[i]));
  }

  const IntervalMap intervals = build_interval_map(
    which_seqnames,
    which_starts,
    which_ends,
    which_labels
  );
  const bool need_interval_match = which_seqnames.size() > 0;

  pbam_in inbam;
  std::vector<std::string> chr_names;
  std::vector<uint32_t> chr_lens;
  const int chrom_count =
    bs_open_bam(inbam, bam_file, threads, chr_names, chr_lens);
  std::vector<int> record_faults(threads, 0);
  if (need_interval_match) check_which_seqnames(which_seqnames, chr_names);

  PackedStringColumn qname_out;
  std::vector<int> flag_out;
  std::vector<int> rname_out;
  std::vector<int> pos_out;
  std::vector<int> strand_out;
  std::vector<int> qwidth_out;
  std::vector<int> mapq_out;
  PackedStringColumn cigar_out;
  std::vector<int> cigar_na_out;   // 1 where scanBam() reports NA for the CIGAR
  std::vector<int> mrnm_out;
  std::vector<int> mpos_out;
  std::vector<int> isize_out;
  PackedStringColumn seq_out;
  PackedStringColumn qual_out;
  std::vector< std::vector<uint8_t> > seq_raw_out;
  // Stored read length (l_seq) per record, for compact `seq` only. The packed
  // nibble array holds ceil(l_seq/2) bytes, so its length cannot tell an odd
  // l_seq from the next even one; and `qwidth` is the CIGAR's query span, which
  // differs from l_seq for an unmapped record (NA) or one whose SEQ is "*".
  // Without this the compact bytes cannot be decoded back to bases.
  std::vector<int> seq_width_out;
  std::vector< std::vector<uint8_t> > qual_raw_out;
  std::vector<std::string> which_label_out;
  std::vector<TagColumn> tag_out(tag_names.size());
  size_t n_records_total = 0U;

  struct alignas(64) ThreadChunk {
    PackedStringColumn qname;
    std::vector<int> flag;
    std::vector<int> rname;
    std::vector<int> pos;
    std::vector<int> strand;
    std::vector<int> qwidth;
    std::vector<int> mapq;
    PackedStringColumn cigar;
    std::vector<int> cigar_na;
    std::vector<int> mrnm;
    std::vector<int> mpos;
    std::vector<int> isize;
    PackedStringColumn seq;
    PackedStringColumn qual;
    std::vector< std::vector<uint8_t> > seq_raw;
    std::vector<int> seq_width;
    std::vector< std::vector<uint8_t> > qual_raw;
    std::vector<std::string> which_label;
    std::vector<TagColumn> tag;
    size_t n_records = 0U;
  };

  std::vector<ThreadChunk> chunk_data(threads);
  for (unsigned int tid = 0; tid < threads; ++tid) {
    chunk_data[tid].tag.resize(tag_names.size());
  }

  const auto reserve_chunk = [&](ThreadChunk& local, const size_t hint) {
    if (hint == 0U) return;

    if (need_qname) local.qname.reserve(hint, 0U);
    if (need_flag) local.flag.reserve(hint);
    if (need_rname) local.rname.reserve(hint);
    if (need_pos) local.pos.reserve(hint);
    if (need_strand) local.strand.reserve(hint);
    if (need_qwidth) local.qwidth.reserve(hint);
    if (need_mapq) local.mapq.reserve(hint);
    if (need_cigar) { local.cigar.reserve(hint, 0U); local.cigar_na.reserve(hint); }
    if (need_mrnm) local.mrnm.reserve(hint);
    if (need_mpos) local.mpos.reserve(hint);
    if (need_isize) local.isize.reserve(hint);
    if (need_seq) {
      if (need_seq_compact) {
        local.seq_raw.reserve(hint);
        local.seq_width.reserve(hint);
      } else {
        local.seq.reserve(hint, 0U);
      }
    }
    if (need_qual) {
      if (need_qual_compact) {
        local.qual_raw.reserve(hint);
      } else {
        local.qual.reserve(hint, 0U);
      }
    }
    if (with_which_label) local.which_label.reserve(hint);
    for (size_t j = 0; j < local.tag.size(); ++j) {
      local.tag[j].reserve(hint);
    }
  };

  while (true) {
    if (bs_any_record_fault(record_faults)) break;   // reported after the loop
    const int state = inbam.fillReads();
    if (state == 1) break;
    if (state == -1 || inbam.GetErrorState() == -1) {
      stop("BAM decompression failed while reading alignments");
    }

    for (unsigned int tid = 0; tid < threads; ++tid) {
      ThreadChunk& local = chunk_data[tid];
      local.n_records = 0U;
      local.qname.clear();
      local.flag.clear();
      local.rname.clear();
      local.pos.clear();
      local.strand.clear();
      local.qwidth.clear();
      local.mapq.clear();
      local.cigar.clear();
      local.cigar_na.clear();
      local.mrnm.clear();
      local.mpos.clear();
      local.isize.clear();
      local.seq.clear();
      local.qual.clear();
      local.seq_raw.clear();
      local.seq_width.clear();
      local.qual_raw.clear();
      local.which_label.clear();
      for (size_t j = 0; j < local.tag.size(); ++j) {
        local.tag[j].clear();
      }

      const size_t bytes_hint = inbam.remainingThreadReadsBuffer(tid);
      const size_t record_hint = std::max(static_cast<size_t>(1U), bytes_hint / 128U);
      reserve_chunk(local, record_hint);
    }

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static, 1)
#endif
    for (unsigned int tid = 0; tid < threads; ++tid) {
      ThreadChunk& local = chunk_data[tid];
      std::string cigar_scratch;
      while (true) {
        pbam1_t read(inbam.supplyRead(tid));
        if (!read.validate()) break;
        // A record ompBAM accepts but that cannot be parsed; see
        // bs_record_fault(). Reported after the parallel region.
        {
          const int fault = bs_record_fault(read, chrom_count);
          if (fault != BS_FAULT_NONE) { record_faults[tid] = fault; break; }
        }

        const uint32_t flag = read.flag();
        if ((flag & flag_set) != flag_set) continue;
        if ((flag & flag_unset) != 0U) continue;

        int this_mapq = 0;
        if (min_mapq_clamped > 0 || need_mapq) {
          this_mapq = static_cast<int>(read.mapq());
          if (this_mapq < min_mapq_clamped) continue;
        }

        const int32_t ref_id = read.refID();
        const bool unmapped = (ref_id < 0) || ((flag & 0x4U) != 0U);
        if (!include_unmapped && unmapped) continue;

        int this_pos = NA_INTEGER;
        int64_t this_pos64 = 0;
        int this_ref_id = -1;
        if (!unmapped && ref_id >= 0 && ref_id < chrom_count && (need_rname || need_pos)) {
          this_ref_id = static_cast<int>(ref_id);
          this_pos64 = static_cast<int64_t>(read.pos()) + 1;
          this_pos = this_pos64 > INT_MAX ? NA_INTEGER : static_cast<int>(this_pos64);
        }

        std::string this_which_label("*");
        if (need_interval_match) {
          // A `which` range selects on the position the record stores, not on
          // the position reported. An unmapped record whose mate is mapped
          // carries its mate's reference and coordinate (SAM v1 section 1.4,
          // and what samtools writes), so the index returns it for a range
          // over that coordinate and `samtools view` and scanBam() both report
          // it; dropping it here lost 17 of the 727 records that
          // `samtools view -c ex1.bam seq1:1-800` counts. The fields reported
          // for such a record are unchanged -- pos and cigar stay NA, as
          // scanBam() has them -- so only whether it is returned is at stake.
          // overlap_span() gives one base for a record with no CIGAR, which is
          // htslib's bam_endpos() for the same record.
          if (ref_id < 0 || ref_id >= chrom_count) continue;
          const int64_t match_pos64 = static_cast<int64_t>(read.pos()) + 1;
          const std::string& this_rname_ref = chr_names[static_cast<size_t>(ref_id)];
          const int64_t this_end64 = match_pos64 + overlap_span(read) - 1;
          if (!match_interval(intervals, this_rname_ref, match_pos64, this_end64, this_which_label)) {
            continue;
          }
        }

        local.n_records++;

        const uint32_t read_len = read.l_seq();

        if (need_qname) {
          const char* qname_ptr = read.read_name();
          const uint8_t qname_len = read.l_read_name();
          local.qname.append(
            qname_ptr,
            qname_len > 0 ? static_cast<size_t>(qname_len - 1) : 0U
          );
        }
        if (need_flag) {
          local.flag.push_back(static_cast<int>(flag));
        }
        if (need_rname) {
          // scanBam() reports the stored reference whenever the record has one,
          // whether or not the record is mapped; only an unset reference is NA.
          local.rname.push_back(
            (ref_id >= 0 && ref_id < chrom_count) ? static_cast<int>(ref_id) : -1
          );
        }
        if (need_pos) {
          local.pos.push_back(this_pos);
        }
        if (need_strand) {
          if (unmapped) {
            local.strand.push_back(3);  // NA, as scanBam reports
          } else if ((flag & 0x10U) != 0U) {
            local.strand.push_back(1);
          } else {
            local.strand.push_back(0);
          }
        }
        if (need_qwidth) {
          // From the CIGAR, as scanBam reports it, and NA when unmapped. The
          // stored SEQ length differs for a record whose SEQ is "*".
          local.qwidth.push_back(unmapped ? NA_INTEGER : bs_query_span(read));
        }
        if (need_mapq) {
          local.mapq.push_back(unmapped ? NA_INTEGER : this_mapq);
        }
        if (need_cigar) {
          // Generic path: objects built from these columns go through the
          // validated GAlignments constructor, so the flags are not needed here.
          int64_t unused_span = 0;
          (void)ga_format_cigar(read, cigar_scratch, unused_span);
          local.cigar.append(cigar_scratch);
          local.cigar_na.push_back(unmapped ? 1 : 0);
        }
        if (need_mrnm) {
          const int32_t next_ref_id = read.next_refID();
          local.mrnm.push_back(
            (next_ref_id >= 0 && next_ref_id < chrom_count) ? static_cast<int>(next_ref_id) : -1
          );
        }
        if (need_mpos) {
          // scanBam() reports NA when the mate is unmapped (flag 0x8).
          const int32_t next_pos = read.next_pos();
          if ((flag & 0x8U) == 0U && next_pos >= 0 && next_pos < INT_MAX) {
            local.mpos.push_back(static_cast<int>(next_pos) + 1);
          } else {
            local.mpos.push_back(NA_INTEGER);
          }
        }
        if (need_isize) {
          // scanBam() reports NA when the record or its mate is unmapped.
          local.isize.push_back(
            (flag & 0xCU) != 0U ? NA_INTEGER : static_cast<int>(read.tlen())
          );
        }
        if (need_seq) {
          if (need_seq_compact) {
            local.seq_raw.emplace_back();
            const uint8_t* seq_ptr = read.seq();
            const size_t n_bytes = static_cast<size_t>((read_len + 1U) / 2U);
            if (seq_ptr != NULL && n_bytes > 0U) {
              local.seq_raw.back().assign(seq_ptr, seq_ptr + n_bytes);
            }
            // The width the bytes encode, which `qwidth` no longer gives.
            local.seq_width.push_back(
              (seq_ptr != NULL) ? static_cast<int>(read_len) : 0
            );
          } else {
            append_decoded_seq_encoded(local.seq, read.seq(), read_len);
          }
        }
        if (need_qual) {
          if (need_qual_compact) {
            local.qual_raw.emplace_back();
            const uint8_t* qual_ptr = reinterpret_cast<const uint8_t*>(read.qual());
            if (qual_ptr != NULL && read_len > 0U) {
              local.qual_raw.back().assign(
                qual_ptr,
                qual_ptr + static_cast<size_t>(read_len)
              );
            }
          } else {
            append_encoded_qual_native(
              local.qual,
              reinterpret_cast<const uint8_t*>(read.qual()),
              read_len
            );
          }
        }
        if (with_which_label) {
          local.which_label.push_back(this_which_label);
        }

        for (size_t j = 0; j < tag_names.size(); ++j) {
          local.tag[j].append(probe_tag(read, tag_names[j]));
        }
      }
    }

    size_t batch_records = 0U;
    for (unsigned int tid = 0; tid < threads; ++tid) {
      batch_records += chunk_data[tid].n_records;
    }

    if (batch_records > 0U) {
      const size_t target = n_records_total + batch_records;
      if (need_qname) {
        size_t batch_qname_bytes = 0U;
        for (unsigned int tid = 0; tid < threads; ++tid) {
          batch_qname_bytes += chunk_data[tid].qname.bytes_size();
        }
        qname_out.reserve(target, qname_out.bytes_size() + batch_qname_bytes);
      }
      if (need_flag) bs_grow_reserve(flag_out, target);
      if (need_rname) bs_grow_reserve(rname_out, target);
      if (need_pos) bs_grow_reserve(pos_out, target);
      if (need_strand) bs_grow_reserve(strand_out, target);
      if (need_qwidth) bs_grow_reserve(qwidth_out, target);
      if (need_mapq) bs_grow_reserve(mapq_out, target);
      if (need_cigar) {
        size_t batch_cigar_bytes = 0U;
        for (unsigned int tid = 0; tid < threads; ++tid) {
          batch_cigar_bytes += chunk_data[tid].cigar.bytes_size();
        }
        cigar_out.reserve(target, cigar_out.bytes_size() + batch_cigar_bytes);
        bs_grow_reserve(cigar_na_out, target);
      }
      if (need_mrnm) bs_grow_reserve(mrnm_out, target);
      if (need_mpos) bs_grow_reserve(mpos_out, target);
      if (need_isize) bs_grow_reserve(isize_out, target);
      if (need_seq) {
        if (need_seq_compact) {
          bs_grow_reserve(seq_raw_out, target);
          bs_grow_reserve(seq_width_out, target);
        } else {
          size_t batch_seq_bytes = 0U;
          for (unsigned int tid = 0; tid < threads; ++tid) {
            batch_seq_bytes += chunk_data[tid].seq.bytes_size();
          }
          seq_out.reserve(target, seq_out.bytes_size() + batch_seq_bytes);
        }
      }
      if (need_qual) {
        if (need_qual_compact) {
          bs_grow_reserve(qual_raw_out, target);
        } else {
          size_t batch_qual_bytes = 0U;
          for (unsigned int tid = 0; tid < threads; ++tid) {
            batch_qual_bytes += chunk_data[tid].qual.bytes_size();
          }
          qual_out.reserve(target, qual_out.bytes_size() + batch_qual_bytes);
        }
      }
      if (with_which_label) bs_grow_reserve(which_label_out, target);
      for (size_t j = 0; j < tag_names.size(); ++j) {
        tag_out[j].reserve(target);
      }
    }

    for (unsigned int tid = 0; tid < threads; ++tid) {
      ThreadChunk& local = chunk_data[tid];
      n_records_total += local.n_records;

      if (need_qname) {
        qname_out.append_from(local.qname);
      }
      if (need_flag) {
        flag_out.insert(flag_out.end(), local.flag.begin(), local.flag.end());
      }
      if (need_rname) {
        rname_out.insert(
          rname_out.end(),
          std::make_move_iterator(local.rname.begin()),
          std::make_move_iterator(local.rname.end())
        );
      }
      if (need_pos) {
        pos_out.insert(pos_out.end(), local.pos.begin(), local.pos.end());
      }
      if (need_strand) {
        strand_out.insert(
          strand_out.end(),
          std::make_move_iterator(local.strand.begin()),
          std::make_move_iterator(local.strand.end())
        );
      }
      if (need_qwidth) {
        qwidth_out.insert(qwidth_out.end(), local.qwidth.begin(), local.qwidth.end());
      }
      if (need_mapq) {
        mapq_out.insert(mapq_out.end(), local.mapq.begin(), local.mapq.end());
      }
      if (need_cigar) {
        cigar_out.append_from(local.cigar);
        cigar_na_out.insert(cigar_na_out.end(),
                            local.cigar_na.begin(), local.cigar_na.end());
      }
      if (need_mrnm) {
        mrnm_out.insert(
          mrnm_out.end(),
          std::make_move_iterator(local.mrnm.begin()),
          std::make_move_iterator(local.mrnm.end())
        );
      }
      if (need_mpos) {
        mpos_out.insert(mpos_out.end(), local.mpos.begin(), local.mpos.end());
      }
      if (need_isize) {
        isize_out.insert(isize_out.end(), local.isize.begin(), local.isize.end());
      }
      if (need_seq) {
        if (need_seq_compact) {
          seq_raw_out.insert(
            seq_raw_out.end(),
            std::make_move_iterator(local.seq_raw.begin()),
            std::make_move_iterator(local.seq_raw.end())
          );
          seq_width_out.insert(
            seq_width_out.end(), local.seq_width.begin(), local.seq_width.end()
          );
        } else {
          seq_out.append_from(local.seq);
        }
      }
      if (need_qual) {
        if (need_qual_compact) {
          qual_raw_out.insert(
            qual_raw_out.end(),
            std::make_move_iterator(local.qual_raw.begin()),
            std::make_move_iterator(local.qual_raw.end())
          );
        } else {
          qual_out.append_from(local.qual);
        }
      }
      if (with_which_label) {
        which_label_out.insert(
          which_label_out.end(),
          std::make_move_iterator(local.which_label.begin()),
          std::make_move_iterator(local.which_label.end())
        );
      }

      for (size_t j = 0; j < tag_names.size(); ++j) {
        tag_out[j].merge(local.tag[j]);
      }
    }
  }

  inbam.closeFile();
  bs_stop_on_record_fault(record_faults, bam_file);

  const int n = static_cast<int>(n_records_total);
  List out;
  if (need_qname) out["qname"] = packed_strings_to_character(qname_out);
  if (need_flag) out["flag"] = wrap(flag_out);
  if (need_rname) out["rname"] = factor_from_ids(rname_out, chr_names);
  if (need_pos) out["pos"] = wrap(pos_out);
  if (need_strand) out["strand"] = strand_factor_from_codes(strand_out);
  if (need_qwidth) out["qwidth"] = wrap(qwidth_out);
  if (need_mapq) out["mapq"] = wrap(mapq_out);
  if (need_cigar) {
    CharacterVector cigar_col = packed_strings_to_character(cigar_out);
    bs_set_na_at(cigar_col, cigar_na_out);  // scanBam reports NA when unmapped
    out["cigar"] = cigar_col;
  }
  if (need_mrnm) out["mrnm"] = factor_from_ids(mrnm_out, chr_names);
  if (need_mpos) out["mpos"] = wrap(mpos_out);
  if (need_isize) out["isize"] = wrap(isize_out);

  if (need_seq) {
    if (need_seq_compact) {
      // The stored read length travels as its own column, not as an attribute
      // of `seq`: every operation that subsets or binds a frame carries a
      // column along with the rows, whereas `[` drops attributes, which would
      // leave the bytes without the width needed to decode them.
      out["seq"] = raw_list_from_bytes(seq_raw_out);
      out["seq_width"] = wrap(seq_width_out);
    } else {
      out["seq"] = xstringset_from_packed(seq_out, "DNAStringSet", "DNAString");
    }
  }
  if (need_qual) {
    if (need_qual_compact) {
      out["qual"] = raw_list_from_bytes(qual_raw_out);
    } else {
      out["qual"] = xstringset_from_packed(qual_out, "PhredQuality", "BString");
    }
  }
  if (with_which_label) {
    out["which_label"] = wrap(which_label_out);
  }

  for (size_t j = 0; j < tag_names.size(); ++j) {
    out[tag_names[j]] = tag_out[j].finalize();
  }

  out.attr("class") = "data.frame";
  out.attr("row.names") = IntegerVector::create(NA_INTEGER, -n);
  out.attr("seqnames_header") = wrap(chr_names);
  out.attr("seqlengths_header") = wrap(chr_lens);
  out.attr("tag_na_sentinel") = TAG_NA_SENTINEL;
  out.attr("bam_file") = bam_file;

  return out;
}

// Append a per-thread RLE (cv/cl) onto the global RLE (gv/gl), coalescing across
// the boundary so runs stay maximal -- S4Vectors::Rle(values, lengths) does not
// re-coalesce, and GAlignments slots require fully coalesced runs for identical().
static void ga_append_runs(
    std::vector<int>& gv, std::vector<int>& gl,
    const std::vector<int>& cv, const std::vector<int>& cl
) {
  size_t i = 0;
  if (!gv.empty() && !cv.empty() && gv.back() == cv[0]) {
    gl.back() += cl[0];
    i = 1;
  }
  gv.insert(gv.end(), cv.begin() + i, cv.end());
  gl.insert(gl.end(), cl.begin() + i, cl.end());
}

// Fast path for bam_read(as = "GAlignments"): assemble the GAlignments slots
// entirely in C++ (SpliceWiz-style) instead of materialising a full data.frame
// and re-processing it in R. Differences from read_bam_cpp:
//   - drops unmapped reads (flag 0x4 / ref_id < 0) unconditionally, exactly like
//     GenomicAlignments::readGAlignments;
//   - seqnames and strand are accumulated as run-length pairs inside the OpenMP
//     region (coordinate-sorted input -> few runs) and stitched at merge, so no
//     per-read factor vectors and no R-side Rle() scan;
//   - the cigar column is materialised with the CHARSXP hot-cache
//     (packed_strings_to_character_cached);
//   - only mcols fields (field_mask bits) are captured; core slots are implied.
// Row order: identical to read_bam_cpp -- serial fillReads batches, contiguous
// per-thread segments in increasing file offset, merged in tid order.
// [[Rcpp::export]]
List galignments_cpp(
    const std::string& bam_file,
    const int n_threads,
    const int min_mapq,
    const int flag_require_set,
    const int flag_require_unset,
    const int field_mask
) {
  const unsigned int threads = clamp_threads(n_threads);
  const int min_mapq_clamped = std::max(0, min_mapq);
  const uint32_t flag_set = static_cast<uint32_t>(std::max(0, flag_require_set));
  const uint32_t flag_unset = static_cast<uint32_t>(std::max(0, flag_require_unset));
  const std::chrono::steady_clock::time_point ga_t_start = std::chrono::steady_clock::now();

  const int mask = std::max(0, field_mask);
  const bool need_qname = (mask & (1 << 0)) != 0;
  const bool need_flag = (mask & (1 << 1)) != 0;
  const bool need_qwidth = (mask & (1 << 5)) != 0;
  const bool need_mapq = (mask & (1 << 6)) != 0;
  const bool need_mrnm = (mask & (1 << 8)) != 0;
  const bool need_mpos = (mask & (1 << 9)) != 0;
  const bool need_isize = (mask & (1 << 10)) != 0;

  pbam_in inbam;
  std::vector<std::string> chr_names;
  std::vector<uint32_t> chr_lens;
  const int chrom_count =
    bs_open_bam(inbam, bam_file, threads, chr_names, chr_lens);
  std::vector<int> record_faults(threads, 0);

  std::vector<int> pos_out;
  PackedStringColumn cigar_out;
  std::vector<int> sq_val_out, sq_len_out;   // seqnames runs (1-based codes)
  std::vector<int> st_val_out, st_len_out;   // strand runs (1="+", 2="-")
  PackedStringColumn qname_out;
  std::vector<int> flag_out, qwidth_out, mapq_out, mrnm_out, mpos_out, isize_out;
  size_t n_records_total = 0U;

  struct alignas(64) GaChunk {
    std::vector<int> pos;
    PackedStringColumn cigar;
    std::vector<int> sq_val, sq_len;
    std::vector<int> st_val, st_len;
    PackedStringColumn qname;
    std::vector<int> flag, qwidth, mapq, mrnm, mpos, isize;
    size_t n_records = 0U;
    // Records the R side must not trust without validObject(): a non-standard
    // CIGAR (see ga_format_cigar), or an alignment outside [1, seqlength] --
    // the latter makes GAlignments validity emit its out-of-bound warning.
    size_t n_nonstandard_cigar = 0U;
    size_t n_out_of_bound = 0U;
  };
  std::vector<GaChunk> chunk_data(threads);
  size_t n_nonstandard_cigar_total = 0U;
  size_t n_out_of_bound_total = 0U;

  double t_fill_acc = 0.0, t_par_acc = 0.0, t_merge_acc = 0.0;
  typedef std::chrono::steady_clock prof_clk;

  while (true) {
    const prof_clk::time_point p0 = prof_clk::now();
    if (bs_any_record_fault(record_faults)) break;   // reported after the loop
    const int state = inbam.fillReads();
    if (state == 1) break;
    if (state == -1 || inbam.GetErrorState() == -1) {
      stop("BAM decompression failed while reading alignments");
    }
    const prof_clk::time_point p1 = prof_clk::now();
    t_fill_acc += std::chrono::duration<double>(p1 - p0).count();

    for (unsigned int tid = 0; tid < threads; ++tid) {
      GaChunk& local = chunk_data[tid];
      local.n_records = 0U;
      local.n_nonstandard_cigar = 0U;
      local.n_out_of_bound = 0U;
      local.pos.clear();
      local.cigar.clear();
      local.sq_val.clear(); local.sq_len.clear();
      local.st_val.clear(); local.st_len.clear();
      local.qname.clear();
      local.flag.clear(); local.qwidth.clear(); local.mapq.clear();
      local.mrnm.clear(); local.mpos.clear(); local.isize.clear();

      const size_t bytes_hint = inbam.remainingThreadReadsBuffer(tid);
      const size_t record_hint = std::max(static_cast<size_t>(1U), bytes_hint / 128U);
      local.pos.reserve(record_hint);
      local.cigar.reserve(record_hint, 0U);
      if (need_qname) local.qname.reserve(record_hint, 0U);
      if (need_flag) local.flag.reserve(record_hint);
      if (need_qwidth) local.qwidth.reserve(record_hint);
      if (need_mapq) local.mapq.reserve(record_hint);
      if (need_mrnm) local.mrnm.reserve(record_hint);
      if (need_mpos) local.mpos.reserve(record_hint);
      if (need_isize) local.isize.reserve(record_hint);
    }

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static, 1)
#endif
    for (unsigned int tid = 0; tid < threads; ++tid) {
      GaChunk& local = chunk_data[tid];
      std::string cigar_scratch;
      while (true) {
        pbam1_t read(inbam.supplyRead(tid));
        if (!read.validate()) break;
        // A record ompBAM accepts but that cannot be parsed; see
        // bs_record_fault(). Reported after the parallel region.
        {
          const int fault = bs_record_fault(read, chrom_count);
          if (fault != BS_FAULT_NONE) { record_faults[tid] = fault; break; }
        }

        const uint32_t flag = read.flag();
        if ((flag & flag_set) != flag_set) continue;
        if ((flag & flag_unset) != 0U) continue;

        int this_mapq = 0;
        if (min_mapq_clamped > 0 || need_mapq) {
          this_mapq = static_cast<int>(read.mapq());
          if (this_mapq < min_mapq_clamped) continue;
        }

        // GAlignments keeps mapped reads only (readGAlignments drops flag 0x4).
        const int32_t ref_id = read.refID();
        if (ref_id < 0 || ref_id >= chrom_count || (flag & 0x4U) != 0U) continue;

        local.n_records++;

        // 1-based start, computed in 64 bits: a (non-conforming) pos of
        // INT32_MAX would overflow int. Such a start is stored as NA and counted
        // as out of bound below, so validObject() runs and reports it.
        const int64_t start1 = static_cast<int64_t>(read.pos()) + 1;
        local.pos.push_back(start1 > INT_MAX ? NA_INTEGER : static_cast<int>(start1));

        const int sq_code = static_cast<int>(ref_id) + 1;         // 1-based factor code
        if (!local.sq_val.empty() && local.sq_val.back() == sq_code) {
          ++local.sq_len.back();
        } else {
          local.sq_val.push_back(sq_code);
          local.sq_len.push_back(1);
        }
        const int st_code = ((flag & 0x10U) != 0U) ? 2 : 1;       // "+"=1, "-"=2
        if (!local.st_val.empty() && local.st_val.back() == st_code) {
          ++local.st_len.back();
        } else {
          local.st_val.push_back(st_code);
          local.st_len.push_back(1);
        }

        int64_t ref_span = 0;
        if (!ga_format_cigar(read, cigar_scratch, ref_span)) {
          ++local.n_nonstandard_cigar;
        }
        local.cigar.append(cigar_scratch);
        {
          // Same bound test as GenomicRanges:::get_out_of_bound_index() for a
          // non-circular sequence: start < 1 or end > seqlength. A start that
          // does not fit in an R integer (stored as NA above) is counted too.
          const int64_t end1 = start1 + ref_span - 1;
          if (start1 < 1 || start1 > INT_MAX ||
              end1 > static_cast<int64_t>(chr_lens[ref_id])) {
            ++local.n_out_of_bound;
          }
        }

        if (need_qname) {
          const char* qname_ptr = read.read_name();
          const uint8_t qname_len = read.l_read_name();
          local.qname.append(
            qname_ptr,
            qname_len > 0 ? static_cast<size_t>(qname_len - 1) : 0U
          );
        }
        if (need_flag) local.flag.push_back(static_cast<int>(flag));
        // From the CIGAR, as scanBam reports it; the stored SEQ length differs
        // for a record whose SEQ is "*". Unmapped records are excluded above.
        if (need_qwidth) local.qwidth.push_back(bs_query_span(read));
        if (need_mapq) local.mapq.push_back(this_mapq);
        if (need_mrnm) {
          const int32_t next_ref_id = read.next_refID();
          local.mrnm.push_back(
            (next_ref_id >= 0 && next_ref_id < chrom_count) ? static_cast<int>(next_ref_id) : -1
          );
        }
        if (need_mpos) {
          // As in read_bam_cpp: NA when the mate is unmapped (flag 0x8), which
          // is what scanBam() and readGAlignments() report. The two paths must
          // agree, since either may serve the same request.
          const int32_t next_pos = read.next_pos();
          if ((flag & 0x8U) == 0U && next_pos >= 0 && next_pos < INT_MAX) {
            local.mpos.push_back(static_cast<int>(next_pos) + 1);
          } else {
            local.mpos.push_back(NA_INTEGER);
          }
        }
        if (need_isize) {
          // NA when the record or its mate is unmapped; 0x4 is excluded above,
          // so only 0x8 can be set here, but the test matches read_bam_cpp.
          local.isize.push_back(
            (flag & 0xCU) != 0U ? NA_INTEGER : static_cast<int>(read.tlen())
          );
        }
      }
    }
    const prof_clk::time_point p2 = prof_clk::now();
    t_par_acc += std::chrono::duration<double>(p2 - p1).count();

    size_t batch_records = 0U;
    for (unsigned int tid = 0; tid < threads; ++tid) {
      batch_records += chunk_data[tid].n_records;
    }

    if (batch_records > 0U) {
      if (n_records_total + batch_records > static_cast<size_t>(2147483647)) {
        stop("Result would exceed 2^31-1 records; use `param` to restrict the query");
      }
      const size_t target = n_records_total + batch_records;
      bs_grow_reserve(pos_out, target);
      size_t batch_cigar_bytes = 0U;
      for (unsigned int tid = 0; tid < threads; ++tid) {
        batch_cigar_bytes += chunk_data[tid].cigar.bytes_size();
      }
      cigar_out.reserve(target, cigar_out.bytes_size() + batch_cigar_bytes);
      if (need_qname) {
        size_t batch_qname_bytes = 0U;
        for (unsigned int tid = 0; tid < threads; ++tid) {
          batch_qname_bytes += chunk_data[tid].qname.bytes_size();
        }
        qname_out.reserve(target, qname_out.bytes_size() + batch_qname_bytes);
      }
      if (need_flag) bs_grow_reserve(flag_out, target);
      if (need_qwidth) bs_grow_reserve(qwidth_out, target);
      if (need_mapq) bs_grow_reserve(mapq_out, target);
      if (need_mrnm) bs_grow_reserve(mrnm_out, target);
      if (need_mpos) bs_grow_reserve(mpos_out, target);
      if (need_isize) bs_grow_reserve(isize_out, target);
    }

    for (unsigned int tid = 0; tid < threads; ++tid) {
      GaChunk& local = chunk_data[tid];
      n_records_total += local.n_records;
      n_nonstandard_cigar_total += local.n_nonstandard_cigar;
      n_out_of_bound_total += local.n_out_of_bound;

      pos_out.insert(pos_out.end(), local.pos.begin(), local.pos.end());
      cigar_out.append_from(local.cigar);
      ga_append_runs(sq_val_out, sq_len_out, local.sq_val, local.sq_len);
      ga_append_runs(st_val_out, st_len_out, local.st_val, local.st_len);

      if (need_qname) qname_out.append_from(local.qname);
      if (need_flag) flag_out.insert(flag_out.end(), local.flag.begin(), local.flag.end());
      if (need_qwidth) qwidth_out.insert(qwidth_out.end(), local.qwidth.begin(), local.qwidth.end());
      if (need_mapq) mapq_out.insert(mapq_out.end(), local.mapq.begin(), local.mapq.end());
      if (need_mrnm) mrnm_out.insert(mrnm_out.end(), local.mrnm.begin(), local.mrnm.end());
      if (need_mpos) mpos_out.insert(mpos_out.end(), local.mpos.begin(), local.mpos.end());
      if (need_isize) isize_out.insert(isize_out.end(), local.isize.begin(), local.isize.end());
    }
    t_merge_acc += std::chrono::duration<double>(prof_clk::now() - p2).count();
  }

  inbam.closeFile();
  bs_stop_on_record_fault(record_faults, bam_file);

  typedef std::chrono::steady_clock ga_clk;
  const bool ga_profile = (std::getenv("BAMSCALE_GA_PROFILE") != NULL);
  if (ga_profile) {
    REprintf("[galignments_cpp/loop] fillReads(decompress)=%.1fs  parallel_fill=%.1fs  serial_merge=%.1fs\n",
             t_fill_acc, t_par_acc, t_merge_acc);
  }
  const ga_clk::time_point t_loop_done = ga_clk::now();

  List mcols;
  if (need_qname) mcols["qname"] = packed_strings_to_character(qname_out);
  if (need_flag) mcols["flag"] = wrap(flag_out);
  if (need_qwidth) mcols["qwidth"] = wrap(qwidth_out);
  if (need_mapq) mcols["mapq"] = wrap(mapq_out);
  if (need_mrnm) mcols["mrnm"] = factor_from_ids(mrnm_out, chr_names);
  if (need_mpos) mcols["mpos"] = wrap(mpos_out);
  if (need_isize) mcols["isize"] = wrap(isize_out);
  const ga_clk::time_point t_mcols_done = ga_clk::now();

  CharacterVector cigar_col = packed_strings_to_character_cached(cigar_out);
  const ga_clk::time_point t_cigar_done = ga_clk::now();

  List out = List::create(
    _["n"] = static_cast<int>(n_records_total),
    _["seqnames_runval"] = wrap(sq_val_out),
    _["seqnames_runlen"] = wrap(sq_len_out),
    _["strand_runval"] = wrap(st_val_out),
    _["strand_runlen"] = wrap(st_len_out),
    _["start"] = wrap(pos_out),
    _["cigar"] = cigar_col,
    _["mcols"] = mcols,
    _["seqnames_header"] = wrap(chr_names),
    _["seqlengths_header"] = wrap(chr_lens),
    _["n_nonstandard_cigar"] = static_cast<double>(n_nonstandard_cigar_total),
    _["n_out_of_bound"] = static_cast<double>(n_out_of_bound_total)
  );

  if (ga_profile) {
    const ga_clk::time_point t_end = ga_clk::now();
    REprintf("[galignments_cpp] read_loop+merge=%.1fs  mcols=%.1fs  cigar_strsxp=%.1fs  payload_wrap=%.1fs  total=%.1fs\n",
             std::chrono::duration<double>(t_loop_done - ga_t_start).count(),
             std::chrono::duration<double>(t_mcols_done - t_loop_done).count(),
             std::chrono::duration<double>(t_cigar_done - t_mcols_done).count(),
             std::chrono::duration<double>(t_end - t_cigar_done).count(),
             std::chrono::duration<double>(t_end - ga_t_start).count());
  }

  return out;
}

// [[Rcpp::export]]
DataFrame count_bam_cpp(
    const std::string& bam_file,
    const int n_threads,
    const int min_mapq,
    const bool include_unmapped,
    const int flag_require_set,
    const int flag_require_unset,
    const CharacterVector& which_seqnames,
    const IntegerVector& which_starts,
    const IntegerVector& which_ends
) {
  const unsigned int threads = clamp_threads(n_threads);
  const int min_mapq_clamped = std::max(0, min_mapq);
  const uint32_t flag_set = static_cast<uint32_t>(std::max(0, flag_require_set));
  const uint32_t flag_unset = static_cast<uint32_t>(std::max(0, flag_require_unset));

  CharacterVector labels(which_seqnames.size());
  for (R_xlen_t i = 0; i < labels.size(); ++i) labels[i] = NA_STRING;
  const IntervalMap intervals = build_interval_map(
    which_seqnames,
    which_starts,
    which_ends,
    labels
  );

  pbam_in inbam;
  std::vector<std::string> chr_names;
  std::vector<uint32_t> chr_lens;
  const int chrom_count =
    bs_open_bam(inbam, bam_file, threads, chr_names, chr_lens);
  std::vector<int> record_faults(threads, 0);
  const bool has_which = which_seqnames.size() > 0;
  if (has_which) check_which_seqnames(which_seqnames, chr_names);

  std::vector<unsigned long long> total(static_cast<size_t>(chrom_count), 0ULL);
  unsigned long long total_unmapped = 0ULL;

  const size_t n_chr = static_cast<size_t>(chrom_count);
  const size_t n_cells = static_cast<size_t>(threads) * n_chr;
  std::vector<unsigned long long> local_counts(n_cells, 0ULL);
  std::vector<unsigned long long> local_unmapped(threads, 0ULL);

  while (true) {
    if (bs_any_record_fault(record_faults)) break;   // reported after the loop
    const int state = inbam.fillReads();
    if (state == 1) break;
    if (state == -1 || inbam.GetErrorState() == -1) {
      stop("BAM decompression failed while counting alignments");
    }

    std::fill(local_counts.begin(), local_counts.end(), 0ULL);
    std::fill(local_unmapped.begin(), local_unmapped.end(), 0ULL);

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static, 1)
#endif
    for (unsigned int tid = 0; tid < threads; ++tid) {
      unsigned long long* local = local_counts.data() + (static_cast<size_t>(tid) * n_chr);
      unsigned long long local_unmapped_count = 0ULL;

      while (true) {
        pbam1_t read(inbam.supplyRead(tid));
        if (!read.validate()) break;
        // A record ompBAM accepts but that cannot be parsed; see
        // bs_record_fault(). Reported after the parallel region.
        {
          const int fault = bs_record_fault(read, chrom_count);
          if (fault != BS_FAULT_NONE) { record_faults[tid] = fault; break; }
        }

        const uint32_t flag = read.flag();
        if ((flag & flag_set) != flag_set) continue;
        if ((flag & flag_unset) != 0U) continue;

        const int this_mapq = static_cast<int>(read.mapq());
        if (this_mapq < min_mapq_clamped) continue;

        const int32_t ref_id = read.refID();
        const bool unmapped = (ref_id < 0) || ((flag & 0x4U) != 0U);

        if (has_which) {
          // As in read_bam_cpp: a range selects on the position the record
          // stores, so an unmapped record placed beside its mapped mate is in
          // range, which is how samtools and Rsamtools::countBam() count it.
          if (ref_id < 0 || ref_id >= chrom_count) continue;
          const std::string& seq = chr_names[static_cast<size_t>(ref_id)];
          const int64_t start1 = static_cast<int64_t>(read.pos()) + 1;
          const int64_t end1 = start1 + overlap_span(read) - 1;
          std::string label;
          if (!match_interval(intervals, seq, start1, end1, label)) continue;
        }

        if (unmapped) {
          if (include_unmapped) local_unmapped_count++;
        } else if (ref_id >= 0 && ref_id < chrom_count) {
          local[static_cast<size_t>(ref_id)]++;
        }
      }

      local_unmapped[tid] = local_unmapped_count;
    }

    for (unsigned int tid = 0; tid < threads; ++tid) {
      const unsigned long long* local = local_counts.data() + (static_cast<size_t>(tid) * n_chr);
      for (size_t i = 0; i < n_chr; ++i) {
        total[i] += local[i];
      }
      total_unmapped += local_unmapped[tid];
    }
  }

  inbam.closeFile();
  bs_stop_on_record_fault(record_faults, bam_file);

  std::vector<std::string> seqname(chr_names.begin(), chr_names.end());
  std::vector<int> seqlength;
  seqlength.reserve(chr_lens.size() + (include_unmapped ? 1 : 0));
  for (size_t i = 0; i < chr_lens.size(); ++i) {
    seqlength.push_back(static_cast<int>(chr_lens[i]));
  }

  NumericVector count(static_cast<R_xlen_t>(total.size() + (include_unmapped ? 1 : 0)));
  for (size_t i = 0; i < total.size(); ++i) {
    count[static_cast<R_xlen_t>(i)] = static_cast<double>(total[i]);
  }

  if (include_unmapped) {
    seqname.push_back("*");
    seqlength.push_back(NA_INTEGER);
    count[count.size() - 1] = static_cast<double>(total_unmapped);
  }

  return DataFrame::create(
    _["seqname"] = seqname,
    _["seqlength"] = seqlength,
    _["count"] = count,
    _["stringsAsFactors"] = false
  );
}

// Aggregate the fragment-size (abs(TLEN)) distribution entirely in C++ (SpliceWiz
// style): the per-read insert size is folded into a per-thread histogram inside the
// OpenMP region and never crosses into R. Only the compact (fragment_size, count)
// table is returned -- no 100M+-element R vector, no R-level table().
// [[Rcpp::export]]
DataFrame fragment_sizes_cpp(
    const std::string& bam_file,
    const int n_threads,
    const int min_mapq,
    const int flag_require_set,
    const int flag_require_unset,
    const int max_fragment,
    const int drop_mate_unmapped
) {
  const unsigned int threads = clamp_threads(n_threads);
  const int min_mapq_clamped = std::max(0, min_mapq);
  const uint32_t flag_set = static_cast<uint32_t>(std::max(0, flag_require_set));
  const uint32_t flag_unset = static_cast<uint32_t>(std::max(0, flag_require_unset));
  const long cap = std::max(1L, static_cast<long>(max_fragment));
  const size_t dense_n = static_cast<size_t>(cap) + 1;

  pbam_in inbam;
  std::vector<std::string> chr_names;
  std::vector<uint32_t> chr_lens;
  const int chrom_count =
    bs_open_bam(inbam, bam_file, threads, chr_names, chr_lens);
  std::vector<int> record_faults(threads, 0);

  // Per-thread accumulators: a dense histogram for [0, cap] (fast direct index)
  // plus an overflow map for the rare abs(TLEN) > cap. No two threads share a slot.
  std::vector<std::vector<uint64_t> > dense(threads, std::vector<uint64_t>(dense_n, 0ULL));
  std::vector<std::unordered_map<long, uint64_t> > overflow(threads);

  while (true) {
    if (bs_any_record_fault(record_faults)) break;   // reported after the loop
    const int state = inbam.fillReads();
    if (state == 1) break;
    if (state == -1 || inbam.GetErrorState() == -1) {
      stop("BAM decompression failed while computing fragment sizes");
    }

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static, 1)
#endif
    for (unsigned int tid = 0; tid < threads; ++tid) {
      std::vector<uint64_t>& d = dense[tid];
      std::unordered_map<long, uint64_t>& ov = overflow[tid];
      while (true) {
        pbam1_t read(inbam.supplyRead(tid));
        if (!read.validate()) break;
        // A record ompBAM accepts but that cannot be parsed; see
        // bs_record_fault(). Reported after the parallel region.
        {
          const int fault = bs_record_fault(read, chrom_count);
          if (fault != BS_FAULT_NONE) { record_faults[tid] = fault; break; }
        }

        const uint32_t flag = read.flag();
        if ((flag & flag_set) != flag_set) continue;
        if ((flag & flag_unset) != 0U) continue;

        const int this_mapq = static_cast<int>(read.mapq());
        if (this_mapq < min_mapq_clamped) continue;

        // scanBam reports isize = NA when the read or its mate is unmapped (0x4,
        // 0x8) -- no defined template length -- so table(abs(isize)) drops those
        // reads. Replicate that to stay identical to the standard fragment-size
        // distribution.
        if (drop_mate_unmapped != 0 && (flag & 0xCU) != 0U) continue;

        long v = static_cast<long>(read.tlen());
        if (v < 0) v = -v;
        if (v <= cap) {
          d[static_cast<size_t>(v)]++;
        } else {
          ov[v]++;
        }
      }
    }
  }

  inbam.closeFile();
  bs_stop_on_record_fault(record_faults, bam_file);

  // Merge per-thread histograms.
  std::vector<uint64_t> total_dense(dense_n, 0ULL);
  for (unsigned int tid = 0; tid < threads; ++tid) {
    const std::vector<uint64_t>& d = dense[tid];
    for (size_t i = 0; i < dense_n; ++i) total_dense[i] += d[i];
  }
  std::unordered_map<long, uint64_t> total_ov;
  for (unsigned int tid = 0; tid < threads; ++tid) {
    for (std::unordered_map<long, uint64_t>::const_iterator it = overflow[tid].begin();
         it != overflow[tid].end(); ++it) {
      total_ov[it->first] += it->second;
    }
  }
  std::vector<long> ov_keys;
  ov_keys.reserve(total_ov.size());
  for (std::unordered_map<long, uint64_t>::const_iterator it = total_ov.begin();
       it != total_ov.end(); ++it) {
    ov_keys.push_back(it->first);
  }
  std::sort(ov_keys.begin(), ov_keys.end());

  // Emit only non-empty bins, ascending by fragment size.
  std::vector<int> frag;
  std::vector<double> cnt;
  for (size_t i = 0; i < dense_n; ++i) {
    if (total_dense[i] > 0ULL) {
      frag.push_back(static_cast<int>(i));
      cnt.push_back(static_cast<double>(total_dense[i]));
    }
  }
  for (size_t k = 0; k < ov_keys.size(); ++k) {
    frag.push_back(static_cast<int>(ov_keys[k]));
    cnt.push_back(static_cast<double>(total_ov[ov_keys[k]]));
  }

  return DataFrame::create(
    _["fragment_size"] = frag,
    _["count"] = cnt,
    _["stringsAsFactors"] = false
  );
}

// Mapping-quality distribution, aggregated entirely in C++ (same design as
// fragment_sizes_cpp): each thread tallies MAPQ into a private 256-slot histogram
// inside the OpenMP region; only the compact (mapq, count) table crosses into R.
// No per-read R vector is ever materialized.
// [[Rcpp::export]]
DataFrame mapq_dist_cpp(
    const std::string& bam_file,
    const int n_threads,
    const int min_mapq,
    const int flag_require_set,
    const int flag_require_unset
) {
  const unsigned int threads = clamp_threads(n_threads);
  const int min_mapq_clamped = std::max(0, min_mapq);
  const uint32_t flag_set = static_cast<uint32_t>(std::max(0, flag_require_set));
  const uint32_t flag_unset = static_cast<uint32_t>(std::max(0, flag_require_unset));
  const size_t NBIN = 256;  // MAPQ is an 8-bit field (0-255)

  pbam_in inbam;
  std::vector<std::string> chr_names;
  std::vector<uint32_t> chr_lens;
  const int chrom_count =
    bs_open_bam(inbam, bam_file, threads, chr_names, chr_lens);
  std::vector<int> record_faults(threads, 0);

  // Per-thread dense histogram over the full MAPQ domain. No slot is shared.
  std::vector<std::vector<uint64_t> > hist(threads, std::vector<uint64_t>(NBIN, 0ULL));

  while (true) {
    if (bs_any_record_fault(record_faults)) break;   // reported after the loop
    const int state = inbam.fillReads();
    if (state == 1) break;
    if (state == -1 || inbam.GetErrorState() == -1) {
      stop("BAM decompression failed while computing MAPQ distribution");
    }

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static, 1)
#endif
    for (unsigned int tid = 0; tid < threads; ++tid) {
      std::vector<uint64_t>& h = hist[tid];
      while (true) {
        pbam1_t read(inbam.supplyRead(tid));
        if (!read.validate()) break;
        // A record ompBAM accepts but that cannot be parsed; see
        // bs_record_fault(). Reported after the parallel region.
        {
          const int fault = bs_record_fault(read, chrom_count);
          if (fault != BS_FAULT_NONE) { record_faults[tid] = fault; break; }
        }

        const uint32_t flag = read.flag();
        if ((flag & flag_set) != flag_set) continue;
        if ((flag & flag_unset) != 0U) continue;
        // An unmapped read (0x4) has no mapping quality: scanBam reports mapq
        // = NA for it, so table(mapq) does not count it.
        if ((flag & 0x4U) != 0U) continue;

        const int mq = static_cast<int>(read.mapq());
        if (mq < min_mapq_clamped) continue;
        if (mq >= 0 && mq < static_cast<int>(NBIN)) h[static_cast<size_t>(mq)]++;
      }
    }
  }

  inbam.closeFile();
  bs_stop_on_record_fault(record_faults, bam_file);

  // Merge per-thread histograms.
  std::vector<uint64_t> total(NBIN, 0ULL);
  for (unsigned int tid = 0; tid < threads; ++tid) {
    const std::vector<uint64_t>& h = hist[tid];
    for (size_t i = 0; i < NBIN; ++i) total[i] += h[i];
  }

  // Emit only non-empty bins, ascending by MAPQ.
  std::vector<int> mapq;
  std::vector<double> cnt;
  for (size_t i = 0; i < NBIN; ++i) {
    if (total[i] > 0ULL) {
      mapq.push_back(static_cast<int>(i));
      cnt.push_back(static_cast<double>(total[i]));
    }
  }

  return DataFrame::create(
    _["mapq"] = mapq,
    _["count"] = cnt,
    _["stringsAsFactors"] = false
  );
}

// Shared per-base coverage computation (SpliceWiz-style). Opens the BAM, walks
// each read's CIGAR from its 0-based POS pushing +1/-1 endpoints for covering ops
// (M/=/X/D) into a shared per-contig difference (delta) array via atomic updates
// (N is a 0-coverage gap; I/S/H/P are ignored) -- exactly matching
// GenomicAlignments::coverage(GAlignments), which uses grglist(drop.D.ranges =
// FALSE) so D is covered and merges flanking M blocks. Difference-array updates
// are commutative, so concurrent atomic +=/-= are order-independent and exact; the
// BAM is coordinate-sorted and ompBAM hands each thread a contiguous coordinate
// range, so cross-thread contention is low. Each contig is then prefix-summed into
// run-length-encoded coverage (fully coalesced). Fills chr_names/chr_lens (header
// order) and out_rv/out_rl (one int vector per contig); returns the contig count.
// The 100M+-read GAlignments object is never built. Shared by bam_coverage_cpp
// (-> RleList) and bam_coverage_bigwig_cpp (-> bigWig).
static int bamscale_coverage_runs(
    const std::string& bam_file,
    unsigned int threads,
    int min_mapq_clamped,
    uint32_t flag_set,
    uint32_t flag_unset,
    std::vector<std::string>& chr_names,
    std::vector<uint32_t>& chr_lens,
    std::vector<std::vector<int> >& out_rv,
    std::vector<std::vector<int> >& out_rl
) {
  pbam_in inbam;
  chr_names.clear();
  chr_lens.clear();
  const int n_contigs =
    bs_open_bam(inbam, bam_file, threads, chr_names, chr_lens);
  std::vector<int> record_faults(threads, 0);

  // Per-thread, per-contig interval endpoints. Each covering CIGAR block
  // contributes one start and one end; coverage is recovered by sorting and
  // sweeping. Nothing here is sized by the header, so a BAM carrying few
  // alignments costs little even when its header declares a whole genome.
  // Thread-local buffers also keep the hot read loop free of atomics.
  const size_t nt = static_cast<size_t>(threads);
  const size_t nc = static_cast<size_t>(n_contigs);
  std::vector<std::vector<std::vector<uint32_t> > > tl_s(
      nt, std::vector<std::vector<uint32_t> >(nc));
  std::vector<std::vector<std::vector<uint32_t> > > tl_e(
      nt, std::vector<std::vector<uint32_t> >(nc));

  while (true) {
    if (bs_any_record_fault(record_faults)) break;   // reported after the loop
    const int state = inbam.fillReads();
    if (state == 1) break;
    if (state == -1 || inbam.GetErrorState() == -1) {
      stop("BAM decompression failed while computing coverage");
    }

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static, 1)
#endif
    for (unsigned int tid = 0; tid < threads; ++tid) {
      std::vector<std::vector<uint32_t> >& ls = tl_s[static_cast<size_t>(tid)];
      std::vector<std::vector<uint32_t> >& le = tl_e[static_cast<size_t>(tid)];
      while (true) {
        pbam1_t read(inbam.supplyRead(tid));
        if (!read.validate()) break;
        // A record ompBAM accepts but that cannot be parsed; see
        // bs_record_fault(). Reported after the parallel region.
        {
          const int fault = bs_record_fault(read, n_contigs);
          if (fault != BS_FAULT_NONE) { record_faults[tid] = fault; break; }
        }

        const int32_t ref_id = read.refID();
        if (ref_id < 0 || ref_id >= n_contigs) continue;   // unmapped / bad ref
        const uint32_t flag = read.flag();
        if ((flag & 0x4U) != 0U) continue;                 // unmapped (matches readGAlignments)
        if ((flag & flag_set) != flag_set) continue;
        if ((flag & flag_unset) != 0U) continue;
        const int this_mapq = static_cast<int>(read.mapq());
        if (this_mapq < min_mapq_clamped) continue;

        const long L = static_cast<long>(chr_lens[static_cast<size_t>(ref_id)]);
        std::vector<uint32_t>& vs = ls[static_cast<size_t>(ref_id)];
        std::vector<uint32_t>& ve = le[static_cast<size_t>(ref_id)];
        long ref0 = static_cast<long>(read.pos());         // 0-based POS
        const BsCigar cig = bs_cigar(read);
        const uint32_t nop = cig.n;
        if (cig.raw == NULL) continue;
        for (uint32_t i = 0; i < nop; ++i) {
          const uint32_t val = cig[i];
          const uint32_t op = val & 0xFU;
          const long oplen = static_cast<long>(val >> 4);
          if (op == 0U || op == 7U || op == 8U || op == 2U) {  // M,=,X,D : cover + consume ref
            long s = ref0;
            long e = ref0 + oplen;
            if (s < 0) s = 0;
            if (s > L) s = L;
            if (e < 0) e = 0;
            if (e > L) e = L;
            if (s < e) {
              vs.push_back(static_cast<uint32_t>(s));
              ve.push_back(static_cast<uint32_t>(e));
            }
            ref0 += oplen;
          } else if (op == 3U) {                               // N : gap, consume ref only
            ref0 += oplen;
          }
          // I(1), S(4), H(5), P(6): no ref consumption, no coverage
        }
      }
    }
  }

  inbam.closeFile();
  bs_stop_on_record_fault(record_faults, bam_file);

  // Sweep each contig's endpoints into run-length-encoded coverage. Contigs are
  // independent -> parallelise across them. Zero-read contigs yield a single run
  // {value 0, length L} without allocating anything. Runs are fully coalesced
  // (no adjacent equal values) to match coverage()'s Rle exactly.
  out_rv.assign(nc, std::vector<int>());
  out_rl.assign(nc, std::vector<int>());

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
#endif
  for (int c = 0; c < n_contigs; ++c) {
    const size_t cs = static_cast<size_t>(c);
    const long L = static_cast<long>(chr_lens[cs]);
    std::vector<int>& rv = out_rv[cs];
    std::vector<int>& rl = out_rl[cs];
    if (L <= 0) continue;                      // zero-length contig -> empty Rle

    size_t n_ev = 0;
    for (size_t t = 0; t < nt; ++t) n_ev += tl_s[t][cs].size();

    if (n_ev == 0) {                           // no alignments -> one zero run
      rv.push_back(0);
      rl.push_back(static_cast<int>(L));
      continue;
    }

    std::vector<uint32_t> S, E;
    S.reserve(n_ev); E.reserve(n_ev);
    for (size_t t = 0; t < nt; ++t) {
      const std::vector<uint32_t>& a = tl_s[t][cs];
      const std::vector<uint32_t>& b = tl_e[t][cs];
      S.insert(S.end(), a.begin(), a.end());
      E.insert(E.end(), b.begin(), b.end());
    }
    std::sort(S.begin(), S.end());
    std::sort(E.begin(), E.end());

    long cur = 0;          // position of the start of the current run
    long long depth = 0;   // coverage depth over [cur, next event)
    size_t i = 0, j = 0;
    while (i < S.size() || j < E.size()) {
      long np;
      if (i < S.size() && j < E.size())      np = std::min(static_cast<long>(S[i]), static_cast<long>(E[j]));
      else if (i < S.size())                 np = static_cast<long>(S[i]);
      else                                   np = static_cast<long>(E[j]);
      if (np > cur) {                        // flush the constant-depth stretch
        const int v = static_cast<int>(depth);
        if (!rv.empty() && rv.back() == v) {
          rl.back() += static_cast<int>(np - cur);
        } else {
          rv.push_back(v);
          rl.push_back(static_cast<int>(np - cur));
        }
        cur = np;
      }
      while (i < S.size() && static_cast<long>(S[i]) == cur) { ++depth; ++i; }
      while (j < E.size() && static_cast<long>(E[j]) == cur) { --depth; ++j; }
    }
    if (cur < L) {                           // trailing uncovered tail (depth == 0)
      const int v = static_cast<int>(depth);
      if (!rv.empty() && rv.back() == v) {
        rl.back() += static_cast<int>(L - cur);
      } else {
        rv.push_back(v);
        rl.push_back(static_cast<int>(L - cur));
      }
    }
  }

  // Release the endpoint buffers.
  std::vector<std::vector<std::vector<uint32_t> > >().swap(tl_s);
  std::vector<std::vector<std::vector<uint32_t> > >().swap(tl_e);
  return n_contigs;
}

// Per-base coverage as an R payload. Returns list(seqnames, seqlengths, runValue,
// runLength); the R wrapper turns it into a byte-identical SimpleRleList.
// [[Rcpp::export]]
List bam_coverage_cpp(
    const std::string& bam_file,
    const int n_threads,
    const int min_mapq,
    const int flag_require_set,
    const int flag_require_unset
) {
  const unsigned int threads = clamp_threads(n_threads);
  const int min_mapq_clamped = std::max(0, min_mapq);
  const uint32_t flag_set = static_cast<uint32_t>(std::max(0, flag_require_set));
  const uint32_t flag_unset = static_cast<uint32_t>(std::max(0, flag_require_unset));

  std::vector<std::string> chr_names;
  std::vector<uint32_t> chr_lens;
  std::vector<std::vector<int> > out_rv;
  std::vector<std::vector<int> > out_rl;
  const int n_contigs = bamscale_coverage_runs(
    bam_file, threads, min_mapq_clamped, flag_set, flag_unset,
    chr_names, chr_lens, out_rv, out_rl);

  List runValue(n_contigs);
  List runLength(n_contigs);
  for (int c = 0; c < n_contigs; ++c) {
    runValue[c] = IntegerVector(
      out_rv[static_cast<size_t>(c)].begin(), out_rv[static_cast<size_t>(c)].end());
    runLength[c] = IntegerVector(
      out_rl[static_cast<size_t>(c)].begin(), out_rl[static_cast<size_t>(c)].end());
  }

  return List::create(
    _["seqnames"] = wrap(chr_names),
    _["seqlengths"] = wrap(chr_lens),
    _["runValue"] = runValue,
    _["runLength"] = runLength
  );
}

// Compute per-base coverage and write it directly to a bigWig via libBigWig --
// BAM -> bigWig entirely in C++, without ever materialising coverage in R. Only
// non-zero runs are emitted (uncovered bases are implicitly zero, the bigWig
// convention; import reconstructs full-length zero coverage from the header
// lengths). Coverage values are integers <= 2^24 here, so float storage is exact.
// Returns the output path.
// [[Rcpp::export]]
std::string bam_coverage_bigwig_cpp(
    const std::string& bam_file,
    const std::string& out_file,
    const int n_threads,
    const int min_mapq,
    const int flag_require_set,
    const int flag_require_unset,
    const int n_zooms,
    const int compress_level,
    const int parallel,
    const int verbose
) {
  const unsigned int threads = clamp_threads(n_threads);
  const int min_mapq_clamped = std::max(0, min_mapq);
  const uint32_t flag_set = static_cast<uint32_t>(std::max(0, flag_require_set));
  const uint32_t flag_unset = static_cast<uint32_t>(std::max(0, flag_require_unset));
  const int32_t zooms = static_cast<int32_t>(std::max(0, n_zooms));

  // Set libBigWig's zlib deflate level for this write. -1 keeps zlib's default
  // (level 6); 1..9 trade size for speed. Clamp to the valid range.
  if (compress_level == -1 || (compress_level >= 1 && compress_level <= 9)) {
    bwCompressLevel = compress_level;
  } else {
    bwCompressLevel = -1;
  }

  typedef std::chrono::steady_clock clk;
  const clk::time_point t_start = clk::now();

  std::vector<std::string> chr_names;
  std::vector<uint32_t> chr_lens;
  std::vector<std::vector<int> > out_rv;
  std::vector<std::vector<int> > out_rl;
  const int n_contigs = bamscale_coverage_runs(
    bam_file, threads, min_mapq_clamped, flag_set, flag_unset,
    chr_names, chr_lens, out_rv, out_rl);
  const clk::time_point t_computed = clk::now();

  if (bwInit(1 << 17) != 0) {
    stop("libBigWig: bwInit failed");
  }
  // "w+b": the finalize step re-reads the stream it wrote (zoom construction in
  // the serial path), and Windows corrupts binary data in text mode -- so the
  // stream must be read+write and explicitly binary.
  bigWigFile_t* fp = bwOpen(const_cast<char*>(out_file.c_str()), NULL, "w+b");
  if (fp == NULL) {
    bwCleanup();
    stop("libBigWig: could not open '%s' for writing", out_file);
  }

  // On any write error: close without finalizing, remove the partial file and
  // raise an R error, so no truncated bigWig is left behind as if written.
  auto fail_write = [&](const char* what) {
    fp->isWrite = 0;
    bwClose(fp);
    bwCleanup();
    bwsSetRuns(NULL, NULL, NULL);
    bwsBeginParallel(0);
    std::remove(out_file.c_str());
    stop("libBigWig: %s while writing '%s'", what, out_file);
  };

  if (n_contigs == 0) {
    // An unaligned BAM declares no reference sequence, so there is no
    // coordinate space for a bigWig to describe. Say so, rather than write a
    // file with an empty chromosome list that no reader will accept.
    fp->isWrite = 0;
    bwClose(fp);
    bwCleanup();
    std::remove(out_file.c_str());
    stop("'%s' declares no reference sequences (@SQ), so it has no coverage "
         "to write; bam_read() reads such a file, but a bigWig needs them",
         bam_file);
  }

  std::vector<const char*> chroms(static_cast<size_t>(n_contigs));
  for (int c = 0; c < n_contigs; ++c) {
    chroms[static_cast<size_t>(c)] = chr_names[static_cast<size_t>(c)].c_str();
  }

  // Whether any base is covered at all. Zoom levels summarise the intervals
  // the writer emits, and only a non-zero run becomes one, so a file with no
  // covered base must declare no zoom level: asking for levels that nothing
  // can fill leaves the zoom buffers empty and the writer reads past them.
  // The same answer decides whether the placeholder interval below is needed,
  // so it is computed once, before the header is written.
  bool any_coverage = false;
  for (int c = 0; c < n_contigs && !any_coverage; ++c) {
    const std::vector<int>& rv0 = out_rv[static_cast<size_t>(c)];
    for (size_t k = 0; k < rv0.size(); ++k) {
      if (rv0[k] > 0) { any_coverage = true; break; }
    }
  }

  if (bwCreateHdr(fp, any_coverage ? zooms : 0)) fail_write("bwCreateHdr failed");
  fp->cl = bwCreateChromList(chroms.data(), chr_lens.data(), static_cast<int64_t>(n_contigs));
  if (fp->cl == NULL) fail_write("bwCreateChromList failed");
  if (bwWriteHdr(fp)) fail_write("bwWriteHdr failed");
  const clk::time_point t_hdr = clk::now();

  // Enable deferred parallel block compression for this write (data blocks are
  // captured during add and compressed across threads in bwFinalize; zoom blocks
  // are compressed in parallel too). Output is byte-identical to the serial path.
  bwsBeginParallel(parallel != 0 ? 1 : 0);
  bwsThreads = static_cast<int>(threads);
  bwsVerbose = (verbose != 0) ? 1 : 0;

  // Per contig: emit non-zero runs as (start,end,value) intervals, chunked to bound
  // the transient arrays. The first chunk of a contig starts a new block via
  // bwAddIntervals; subsequent chunks of the same contig use bwAppendIntervals.
  const size_t CHUNK = static_cast<size_t>(1) << 20;
  std::vector<uint32_t> starts; starts.reserve(CHUNK);
  std::vector<uint32_t> ends;   ends.reserve(CHUNK);
  std::vector<float> vals;      vals.reserve(CHUNK);
  std::vector<const char*> cptr; cptr.reserve(CHUNK);

  for (int c = 0; c < n_contigs; ++c) {
    const std::vector<int>& rv = out_rv[static_cast<size_t>(c)];
    const std::vector<int>& rl = out_rl[static_cast<size_t>(c)];
    const char* cname = chr_names[static_cast<size_t>(c)].c_str();
    long pos = 0;
    bool first_block = true;
    starts.clear(); ends.clear(); vals.clear(); cptr.clear();
    for (size_t k = 0; k < rv.size(); ++k) {
      const int v = rv[k];
      const long len = static_cast<long>(rl[k]);
      if (v > 0) {
        starts.push_back(static_cast<uint32_t>(pos));
        ends.push_back(static_cast<uint32_t>(pos + len));
        vals.push_back(static_cast<float>(v));
        cptr.push_back(cname);
        if (starts.size() >= CHUNK) {
          const int rc = first_block
            ? bwAddIntervals(fp, cptr.data(), starts.data(), ends.data(), vals.data(),
                             static_cast<uint32_t>(starts.size()))
            : bwAppendIntervals(fp, starts.data(), ends.data(), vals.data(),
                                static_cast<uint32_t>(starts.size()));
          if (rc) fail_write("writing intervals failed");
          first_block = false;
          starts.clear(); ends.clear(); vals.clear(); cptr.clear();
        }
      }
      pos += len;
    }
    if (!starts.empty()) {
      const int rc = first_block
        ? bwAddIntervals(fp, cptr.data(), starts.data(), ends.data(), vals.data(),
                         static_cast<uint32_t>(starts.size()))
        : bwAppendIntervals(fp, starts.data(), ends.data(), vals.data(),
                            static_cast<uint32_t>(starts.size()));
      if (rc) fail_write("writing intervals failed");
    }
  }

  if (!any_coverage) {
    // No base is covered: an empty BAM, a BAM whose records are all unmapped,
    // or a `param` that removed every record. With no interval at all
    // libBigWig writes no data block, and with no data block it writes no
    // R-tree index either and still reports success, leaving a file whose
    // fullIndexOffset is zero -- which every kent-derived reader refuses
    // ("not a chromosome id r-tree index file"), rtracklayer::import()
    // included. One zero-valued interval gives the file an index, and
    // importing it then reconstructs all-zero coverage from the header
    // lengths, which is what the documented equivalent --
    // rtracklayer::export.bw(bam_coverage(file), out) -- writes for the same
    // input. An uncovered contig in a file that does have coverage elsewhere
    // needs nothing: readers already report zero for it.
    const uint32_t zero_start = 0U;
    const uint32_t zero_end = 1U;
    const float zero_val = 0.0f;
    const char* const first_name = chroms[0];
    if (bwAddIntervals(fp, &first_name, &zero_start, &zero_end, &zero_val, 1U)) {
      fail_write("writing the empty-coverage interval failed");
    }
  }

  const clk::time_point t_intervals = clk::now();

  // Register the in-memory coverage runs so bwFinalize builds zoom levels from
  // them instead of re-reading + decompressing the data section. Used for BOTH
  // the parallel and serial modes: re-reading a just-written update stream
  // fails on Windows (UCRT is strict about write->read transitions), and the
  // in-memory path produces byte-identical output (verified against the stock
  // re-read path on Linux at 226M-read scale).
  std::vector<const int*> run_v(static_cast<size_t>(n_contigs));
  std::vector<const int*> run_l(static_cast<size_t>(n_contigs));
  std::vector<long> run_n(static_cast<size_t>(n_contigs));
  for (int c = 0; c < n_contigs; ++c) {
    run_v[static_cast<size_t>(c)] = out_rv[static_cast<size_t>(c)].data();
    run_l[static_cast<size_t>(c)] = out_rl[static_cast<size_t>(c)].data();
    run_n[static_cast<size_t>(c)] = static_cast<long>(out_rv[static_cast<size_t>(c)].size());
  }
  bwsSetRuns(run_v.data(), run_l.data(), run_n.data());

  // Finalize explicitly (parallel-flush data blocks, build index and zoom
  // levels) and check the result, including the final flush to disk: bwClose()
  // would only print a message on failure (for example a full disk).
  int fin_rc = bwFinalize(fp);
  if (fin_rc == 0 && fp->URL != NULL && fp->URL->type == BWG_FILE &&
      (fflush(fp->URL->x.fp) != 0 || ferror(fp->URL->x.fp))) {
    fin_rc = 1;
  }
  if (fin_rc != 0) fail_write("finishing the file failed (disk full?)");
  fp->isWrite = 0;   // finalized above; bwClose() must not finalize again
  bwClose(fp);
  bwCleanup();
  bwsSetRuns(NULL, NULL, NULL);
  bwsBeginParallel(0);   // reset deferral state
  const clk::time_point t_done = clk::now();

  if (verbose != 0) {
    const double d_compute   = std::chrono::duration<double>(t_computed  - t_start).count();
    const double d_intervals = std::chrono::duration<double>(t_intervals - t_hdr).count();
    const double d_finalize  = std::chrono::duration<double>(t_done      - t_intervals).count();
    const double d_total     = std::chrono::duration<double>(t_done      - t_start).count();
    REprintf("[bam_coverage_bigwig] compute=%.1fs  write_intervals=%.1fs  finalize/zoom=%.1fs  total=%.1fs\n",
             d_compute, d_intervals, d_finalize, d_total);
  }

  return out_file;
}

// Maximum OpenMP threads available to this build, or 0 when the package was
// compiled without OpenMP (e.g. a macOS toolchain without libomp; see
// ./configure). Used by the R side to warn that `threads` > 1 has no effect.
// [[Rcpp::export]]
int openmp_max_threads_cpp() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 0;
#endif
}

// For the tests: whether the OpenMP pool is released before fork() (1), or a
// child forked after this package used threads falls back to one thread (0;
// GCC's libgomp before version 9), and the OpenMP thread limit (0 without
// OpenMP).
// [[Rcpp::export]]
IntegerVector openmp_fork_info_cpp() {
#ifdef BAMSCALER_LIBGOMP_FORK_GUARD
  const int release = g_pause_fn != NULL ? 1 : 0;
#else
  const int release = 1;
#endif
#ifdef _OPENMP
  const int limit = omp_get_thread_limit();
#else
  const int limit = 0;
#endif
  return IntegerVector::create(_["release"] = release, _["thread_limit"] = limit);
}
