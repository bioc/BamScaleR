/* ompbam_patch.hpp -- corrected definitions for ompBAM functions that return
   wrong results.

   BamScaleR reads BAM files through the ompBAM C++ library (Wong, Bioconductor).
   Five defects in ompBAM 1.16.0 make a BamScaleR result differ from
   Rsamtools::scanBam() and GenomicAlignments::readGAlignments(), or end the R
   session outright. Three of them are corrected here rather than in R, because
   the affected code decides what the reader returns; two are corrected in
   bamscale.cpp, as noted under Defects 2 and 4 below.

   Include this header in place of <ompBAM.hpp>; it includes ompBAM itself.

   This file reproduces most of three ompBAM source files verbatim, because each
   of its corrections sits in a function that shares an include guard with
   several others (see the note at the end of each defect). ompBAM's licence
   and copyright notice therefore apply to the greater part of this file and
   are reproduced in full below, as that licence requires.

       ompBAM, https://bioconductor.org/packages/ompBAM
       The MIT License (MIT)

       Copyright (C) 2021 Alex Chit Hei Wong

       Permission is hereby granted, free of charge, to any person obtaining a
       copy of this software and associated documentation files (the
       "Software"), to deal in the Software without restriction, including
       without limitation the rights to use, copy, modify, merge, publish,
       distribute, sublicense, and/or sell copies of the Software, and to
       permit persons to whom the Software is furnished to do so, subject to
       the following conditions:

       The above copyright notice and this permission notice shall be included
       in all copies or substantial portions of the Software.

       THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
       OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
       MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
       IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
       CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
       TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
       SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

   Every change BamScaleR makes to that code is marked BAMSCALER FIX.

   ---------------------------------------------------------------------------
   Defect 1: a BAM whose alignment records all fit in the decompression budget
             of the header read yields no records at all.

   pbam_in::read() reads the header with decompress(len + 65536), which
   decompresses whole BGZF blocks until that budget is reached. For a BAM whose
   alignments occupy no more than about 64 kB uncompressed -- roughly the first
   thousand short reads, so every small BAM -- this leaves the whole alignment
   payload sitting in data_buf behind the header. pbam_in::fillReads() then
   calls decompress() again, which returns 0 because there is nothing left in
   the file to decompress, and fillReads() reports end of file on that basis
   alone, discarding the records already in the buffer. The caller's
   `while(fillReads() == 0)` loop never runs and the reader returns zero
   records, silently, for a file that scanBam() reads correctly.

   The corrected fillReads() below reports end of file only when decompress()
   added nothing *and* the data buffer holds nothing unparsed; it still reports
   a failed decompression on upstream's condition, so a file that stops short
   is not mistaken for one that has merely been read to its end. Everything
   else is ompBAM's code unchanged. The checks that follow already reject a
   buffer too short to hold a record, so a truncated tail is handled as before.

   Defect 2 (CIGARs above 65,535 operations) is corrected in bamscale.cpp by
   bs_cigar(), which needs no ompBAM internals.

   ---------------------------------------------------------------------------
   How the replacement is installed

   ompBAM's headers each carry an include guard. Defining ompBAM's guard macro
   for pbam_in_fillReads.hpp before including <ompBAM.hpp> makes the
   preprocessor skip that file, and the definitions below take its place. Both
   functions in it are redefined, so nothing is left undeclared.

   This is deliberately a failing-loud arrangement. If a future ompBAM renames
   the guard, its own definitions are compiled as well and the build stops with
   a duplicate-definition error; it cannot silently revert to the wrong answer.
   test-correctness-vs-standard.R also fails outright, since it reads a
   one-record BAM and compares with scanBam().

   Remove this header once BamScaleR requires an ompBAM release that carries
   the fix, and restore `#include <ompBAM.hpp>` in bamscale.cpp.
*/

#ifndef BAMSCALE_OMPBAM_PATCH_H
#define BAMSCALE_OMPBAM_PATCH_H

// Suppress ompBAM's pbam_in_fillReads.hpp; its two functions are defined below.
#define _pbam_in_fillReads

/* --------------------------------------------------------------------------
   Defect 3: one tag of type H voids that tag and every tag after it in the
             same record.

   pbam1_t::build_tag_index() walks a record's tags once and records where each
   begins. Its two switch statements cover every SAM type but H, the
   hexadecimal byte array (SAM v1 section 1.5; deprecated, still legal, and
   still written by older pipelines). On reaching one, the second switch takes
   its default branch, which sets the cursor past the end of the record and
   abandons the walk after printing a line to the console. Every tag from that
   point on is reported absent, so a record whose first tag is H loses all of
   its tags; Rsamtools::scanBam() returns them all.

   H is framed exactly as Z -- two name bytes, a type byte, then a
   NUL-terminated string -- so adding it alongside Z in both switches is the
   whole fix. The remaining seven functions of the file are reproduced
   unchanged because they share its include guard.
   -------------------------------------------------------------------------- */

// Suppress ompBAM's pbam1_t_internals.hpp; its functions are defined below.
#define _pbam1_t_internals

/* --------------------------------------------------------------------------
   Defect 4 (a `c`-typed tag at a byte offset of 128 or more in its record
             reads an arbitrary byte of that record) is corrected in
             bamscale.cpp by bs_tag_val_c(), which reaches the value through
             p_tagVal() -- the sibling accessor that computes the same address
             with the width upstream meant to use. No ompBAM internals are
             needed, so that defect needs nothing here.

   ---------------------------------------------------------------------------
   Defect 5: the header read trusts the file's own length fields, so a header
             that does not match the bytes behind it ends the R session or
             invents reference sequences.

   pbam_in::readHeader() reads four kinds of length straight out of the file
   and acts on each without checking it, and it ignores the result of every
   read(), although read() exists to report how many bytes it actually
   returned. Four separate failures follow, three of which the probe suite
   reproduced from files that samtools and Rsamtools::scanBam() handle:

     - A reference name of 1,000 characters or more overruns `char
       chrom_buffer[1000]` and the process dies with a stack buffer overflow
       (SIGABRT), uncatchable by tryCatch(). SAM v1 sets no length limit on
       SN, so this file is valid; samtools and scanBam() both read it. This is
       the one that matters most, because nothing about the file is corrupt.

     - A header text length of 0xFFFFFFF0 reaches malloc(l_text + 1), which
       wraps in 32-bit arithmetic for the largest values and is never checked
       for failure in any case, and the read that follows walks off the
       allocation: SIGSEGV.

     - A reference count of 0xFFFFFFFF loops that many times appending to
       chr_names, and because a read() that returns nothing is not noticed,
       the loop neither ends nor fills anything: the session grows without
       bound until the machine is out of memory.

     - A header whose reference blocks stop short of what n_ref promises
       leaves l_name and l_ref at whatever was last in the read buffer, so
       reference sequences are invented from stale bytes. BamScaleR then
       reports contigs that are not in the file -- nameless, 54 bases long --
       and drops the records that are, with no error at all. samtools and
       scanBam() refuse the file.

   The corrected readHeader() below sizes the name buffer from the length it
   is about to read, and treats a short read as the truncation it is. That one
   change closes all four, since each of them is the same omission.

   Two further corrections in the same file, both for parity with the standard
   readers rather than for a crash:

     - obtainChrs() reports a header with no @SQ line as an error. Such a file
       is a legal unaligned BAM -- what a long-read instrument or a 10x run
       emits before alignment -- and readGAlignments() and scanBam() read it.
       It now reports zero references, and the callers in bamscale.cpp accept
       that; fillReads() carried the same test and is corrected with it.

     - check_file() refuses a BAM whose final BGZF end-of-file block is
       missing. samtools and Rsamtools read such a file and warn, so BamScaleR
       now does the same: bs_ompbam_missing_eof() below records it and
       bamscale.cpp raises an R warning naming the file. The flag is written
       only from openFile(), before any parallel region starts.

   The remaining three functions of the file are reproduced unchanged because
   they share its include guard.
   -------------------------------------------------------------------------- */

// Suppress ompBAM's pbam_in_IO.hpp; its six functions are defined below.
#define _pbam_in_IO

// [[Rcpp::depends(ompBAM)]]
#include <ompBAM.hpp>

/* pbam_in::fillReads(), with the end-of-file test corrected.
   ompBAM 1.16.0, pbam_in_fillReads.hpp, MIT licence, (C) 2021 Alex Chit Hei
   Wong. The only change is marked BAMSCALER FIX. */
inline int pbam_in::fillReads() {
  if(!magic_header) {
    cout << "Header is not yet read\n";
    error_state = -1;
    return(-1);
  }
  /* BAMSCALER FIX, as Defect 5 above: a header with no @SQ line is a legal
     unaligned BAM, not a header that has not been read. magic_header, tested
     just above, already distinguishes the two.
     Upstream reads:  if(n_ref == 0) { ...error...; return(-1); }             */

  // Check if previous reads are all read:
  if(read_cursors.size() > 0) {
    for(unsigned int i = 0; i < read_cursors.size(); i++) {
      if(read_cursors.at(i) < read_ptr_ends.at(i)) {
        cout << "Thread " << i << " has reads remaining. Please debug your code "
          << "and make sure all threads clear their reads before filling any more reads\n";
        error_state = -1;
        return(-1);
      }
    }
  }

  // Clear read pointers:
  read_cursors.resize(0);
  read_ptr_ends.resize(0);

  // Call decompress
  size_t bytes_decompressed = decompress(DATA_BUFFER_CAP);

  /* BAMSCALER FIX. ompBAM reports end of file whenever decompress() adds
     nothing, which throws away records that an earlier call already
     decompressed into data_buf -- every record of a BAM small enough to have
     been decompressed in full by the header read. End of file is reached only
     when there is also nothing left unparsed in the buffer.
     The failed-decompression test keeps upstream's trigger, so a file that
     stops short still reports the error: only the end-of-file return below it
     is made conditional. Testing both together would lose that error for a
     file whose buffer ends in a partial record, which the two length checks
     after this block then report as a clean end of file.
     Upstream reads:  return(1);                                             */
  if(bytes_decompressed == 0) {
    if(GetProgress() != GetFileSize()) {
      cout << "Error occurred during decompression\n";
      error_state = -1;
      return(-1);
    }
    /* BAMSCALER FIX, as above: upstream returns 1 unconditionally here. */
    if(data_buf_cursor >= data_buf_cap) return(1);
  }

  // Check decompressed data contains at least 1 full read
  if(data_buf_cap - data_buf_cursor < 4) return(1);
  uint32_t *u32p;
  u32p = (uint32_t *)(data_buf + data_buf_cursor);
  if(*u32p + 4 > data_buf_cap - data_buf_cursor) return(1);

  // Roughly divide the buffer into N regions:
  size_t data_divider = 1 + ((data_buf_cap - data_buf_cursor) / threads_to_use);
  size_t next_divider = std::min(data_buf_cursor + data_divider, data_buf_cap);

  read_cursors.push_back(data_buf_cursor);
  unsigned int threads_accounted_for = 0;
  while(1) {
    // Checks remaining data contains at least 1 full read; breaks otherwise
    if(data_buf_cap - data_buf_cursor >= 4) {
      u32p = (uint32_t *)(data_buf + data_buf_cursor);
      if(*u32p + 4 <= data_buf_cap - data_buf_cursor) {
        data_buf_cursor += *u32p + 4;
      } else {
        break;
      }
    } else {
      break;
    }
    if(data_buf_cursor >= next_divider) {
      read_ptr_ends.push_back(data_buf_cursor);
      read_cursors.push_back(data_buf_cursor);
      next_divider = std::min(data_buf_cap, next_divider + data_divider);
      threads_accounted_for++;
    }
  }

  while(threads_accounted_for < threads_to_use - 1) {
    read_ptr_ends.push_back(data_buf_cursor);
    read_cursors.push_back(data_buf_cursor);
    threads_accounted_for++;
  }
  read_ptr_ends.push_back(data_buf_cursor);

  return(0);
}

/* Unchanged from ompBAM 1.16.0; redefined only because it shares the
   suppressed header. */
inline size_t pbam_in::remainingThreadReadsBuffer(const unsigned int thread_id) {
  if(thread_id > threads_to_use) {
    cout << "pbam_in object was not initialized with " <<
      thread_id << " threads\n";
    return(0);
  }
  if(read_cursors.size() <= thread_id) {
    cout << "Thread " << thread_id << " is not initialized with reads\n";
    return(0);
  }
  return(read_ptr_ends.at(thread_id) - read_cursors.at(thread_id));
}

/* The functions of ompBAM 1.16.0's pbam1_t_internals.hpp, MIT licence,
   (C) 2021 Alex Chit Hei Wong. Only build_tag_index() differs from upstream;
   the changes are marked BAMSCALER FIX. */
inline void pbam1_t::seq_to_str(uint8_t val, std::string & dest) {
  switch(val) {
    case 1:
      dest.append("A"); break;
    case 2:
      dest.append("C"); break;
    case 4:
      dest.append("G"); break;
    case 8:
      dest.append("T"); break;
    case 15:
      dest.append("N"); break;
    case 3:
      dest.append("M"); break;
    case 5:
      dest.append("R"); break;
    case 6:
      dest.append("S"); break;
    case 7:
      dest.append("V"); break;
    case 9:
      dest.append("W"); break;
    case 10:
      dest.append("Y"); break;
    case 11:
      dest.append("H"); break;
    case 12:
      dest.append("K"); break;
    case 13:
      dest.append("D"); break;
    case 14:
      dest.append("B"); break;
    case 0:
      dest.append("="); break;        
  }
}

// cigar_op ~ [0,8]
inline char pbam1_t::cigar_op_to_char(uint32_t cigar_op) {
  if(cigar_op <= 8) {
    switch(cigar_op) {
      case 0:
        return('M');
      case 1:
        return('I');
      case 2:
        return('D');
      case 3:
        return('N');
      case 4:
        return('S');
      case 5:
        return('H');
      case 6:
        return('P');
      case 7:
        return('=');
      case 8:
        return('X');
    }
  }
  return('\0');
}

inline void pbam1_t::cigar_to_str(uint32_t val, std::string & dest) {
  uint32_t len = val >> 4;
  uint32_t cigar_op = val & 15;
  if(cigar_op <= 8) {
    dest.append(std::to_string(len));
    dest.push_back(cigar_op_to_char(cigar_op));
  }
}

// The first time any tag is queried, run this to index every tag
inline void pbam1_t::build_tag_index() {  

  if(tag_index.size() == 0 && tag_size_val > 0) {
  // Ensures tag index is only built once and only when needed

    char null = '\0';
    uint32_t tag_pos = (36 + 
      core->l_read_name + 
      core->n_cigar_op * 4 + 
      ((core->l_seq + 1) / 2) +
      core->l_seq
    );
    
    pbam_tag_index tag_index_entry;
    char *byte; 
    uint32_t tag_length;
    
    while(tag_pos < block_size_val + 4) {
      std::string tag_name(read_buffer + tag_pos, 2);
      tag_index_entry.tag_pos = tag_pos;
      tag_index_entry.type = *(read_buffer + tag_pos + 2);
      if(tag_index_entry.type == 'B') {
        tag_index_entry.subtype = *(read_buffer + tag_pos + 3);
      }

      // Calculate tag length
      tag_length = 0;
      switch(tag_index_entry.type) {
        case 'A': case 'c': case 'C': case 's': case 'S': case 'i': case 'I': case 'f':
          tag_length = 1; break;
        /* BAMSCALER FIX, 1 of 2: 'H' framed as 'Z' (see the header comment). */
        case 'Z': case 'H':
          tag_length = 1;
          byte = read_buffer + tag_pos + 2 + tag_length;
          while(strncmp(&null, byte, 1) != 0) {
            tag_length++; 
            byte++;
          }
          break;
        case 'B':
          tag_length = *((uint32_t*)(read_buffer + tag_pos + 4)); break;
      }
      tag_index_entry.tag_length = tag_length;
      tag_index.insert({tag_name, tag_index_entry});

      // Increment tag_pos for next entry:
      switch(tag_index_entry.type) {
        case 'A': case 'c': case 'C':
          tag_pos += 4; break;
        case 's': case 'S':
          tag_pos += 5; break;
        case 'i': case 'I': case 'f':
          tag_pos += 7; break;
        /* BAMSCALER FIX, 2 of 2. */
        case 'Z': case 'H':
          tag_pos += 3 + tag_index_entry.tag_length;
          break;
        case 'B':
          switch(tag_index_entry.subtype) {
            case 'c': case 'C':
              tag_pos += 8 + tag_index_entry.tag_length; break;
            case 's': case 'S':
              tag_pos += 8 + tag_index_entry.tag_length * 2; break;
            case 'i': case 'I': case 'f':
              tag_pos += 8 + tag_index_entry.tag_length * 4; break;
          }
          break;
        default:
          tag_pos = block_size_val + 4;
          cout << "Tag error - type " << std::string(1, tag_index_entry.type) 
            << "for tag" << tag_name << "not defined\n";
      }
    } // End of while loop to iterate over every tag
  }
}

inline char pbam1_t::search_tag_type(const std::string tag){
  if(tag_size_val == 0) return('\0');
  build_tag_index();
  std::map< std::string, pbam_tag_index >::iterator it = tag_index.find(tag);
  if (it == tag_index.end()) return('\0');
  return(tag_index[tag].type);
}

inline char pbam1_t::search_tag_subtype(const std::string tag){
  if(tag_size_val == 0) return('\0');
  build_tag_index();
  std::map< std::string, pbam_tag_index >::iterator it = tag_index.find(tag);
  if (it == tag_index.end()) return('\0');
  return(tag_index[tag].subtype);
}

inline uint32_t pbam1_t::search_tag_pos(const std::string tag) {
  if(tag_size_val == 0) return(0);
  build_tag_index();
  std::map< std::string, pbam_tag_index >::iterator it = tag_index.find(tag);
  if (it == tag_index.end()) return(0);
  return(tag_index[tag].tag_pos);
}

inline uint32_t pbam1_t::search_tag_length(const std::string tag) {
  if(tag_size_val == 0) return(0);
  build_tag_index();
  std::map< std::string, pbam_tag_index >::iterator it = tag_index.find(tag);
  if (it == tag_index.end()) return(0);
  return(tag_index[tag].tag_length);
}

/* ---------------------------------------------------------------------------
   pbam_in_IO.hpp, with the header read made to check what it reads.
   ompBAM 1.16.0, MIT licence, (C) 2021 Alex Chit Hei Wong. Every change is
   marked BAMSCALER FIX; the other three functions are unchanged.
   --------------------------------------------------------------------------- */

/* BAMSCALER FIX, as Defect 5 above. Set by check_file() when the BAM's final
   BGZF end-of-file block is absent, so that bamscale.cpp can warn about the
   file by name the way Rsamtools does, instead of refusing to read it.
   Written only from openFile()/SetInputHandle(), which run before any
   parallel region, and read immediately afterwards on the same thread. */
static bool bs_ompbam_missing_eof_flag = false;
static inline void bs_ompbam_clear_missing_eof() {
  bs_ompbam_missing_eof_flag = false;
}
static inline bool bs_ompbam_missing_eof() {
  return bs_ompbam_missing_eof_flag;
}

// Public functions:

inline int pbam_in::openFile(std::string filename, unsigned int n_threads) {
  check_threads(n_threads);
  clear_buffers();

  IN = new std::ifstream(filename, std::ios::in | std::ifstream::binary);
  FILENAME = filename;
  int ret = check_file();
  return(ret);
}

inline int pbam_in::SetInputHandle(std::ifstream *in_stream, unsigned int n_threads) {
  check_threads(n_threads);
  if(!in_stream) return(-1);

  IN = in_stream;
  int ret = check_file();
  return(ret);
}

inline int pbam_in::closeFile() {
  clear_buffers(); return(0);
}

inline int pbam_in::obtainChrs(std::vector<std::string> & s_chr_names, std::vector<uint32_t> & u32_chr_lens) {
  if(!magic_header) {
    cout << "Header is not yet read\n";
    return(-1);
  }
  /* BAMSCALER FIX, as Defect 5 above: upstream rejects n_ref == 0 here with
     "No chromosome names stored", which refuses every legal unaligned BAM.
     The loop below is empty in that case and the function reports 0, which
     bamscale.cpp accepts; magic_header above still catches a header that has
     genuinely not been read.
     Upstream reads:  if(n_ref == 0) { ...error...; return(-1); }             */
  s_chr_names.clear();
  u32_chr_lens.clear();
  for(unsigned int i = 0; i < n_ref; i++) {
    s_chr_names.push_back(chr_names.at(i));
    u32_chr_lens.push_back(chr_lens.at(i));
  }
  return((int)n_ref);
}

// Internals

inline int pbam_in::check_file() {
  if(!IN->fail()) {
    // Assign IS_LENGTH
    IN->seekg(0, std::ios_base::end);
    IS_LENGTH = tellg();

    /* BAMSCALER FIX, as Defect 5 above: a file shorter than the end-of-file
       block cannot be a BAM, and seeking to a negative offset below would
       leave the stream in a state the rest of this function does not expect. */
    if(IS_LENGTH < (size_t)bamEOFlength) {
      cout << "Error opening BAM - file is too short to be a BAM file\n";
      /* BAMSCALER FIX: clear_buffers(), not `IN = NULL`. Upstream's EOF branch
         dropped the pointer to the ifstream that openFile() allocated on the
         heap, so the descriptor stayed open and about 78 kB stayed allocated
         for the life of the session -- and the destructor could not recover
         either, since its clear_buffers() is guarded by `IN` being non-null.
         A loop over a directory of damaged BAMs ran the process out of
         descriptors. */
      clear_buffers();
      return(-1);
    }

    // Check valid BAM EOF:
    IN->seekg(IS_LENGTH-bamEOFlength, std::ios_base::beg);

    char eof_check[bamEOFlength + 1];
    IN->read(eof_check, bamEOFlength);
    /* BAMSCALER FIX, as Defect 5 above: upstream refuses a BAM whose final
       BGZF end-of-file block is missing. samtools and Rsamtools::scanBam()
       read such a file and warn, so this records it for bamscale.cpp to warn
       about and reads on. A record left incomplete by the truncation is still
       discarded by the length checks in fillReads().
       Upstream reads:  { ...error...; IN = NULL; return(-1); }               */
    if(strncmp(bamEOF, eof_check, bamEOFlength) != 0) {
      bs_ompbam_missing_eof_flag = true;
    }
    IN->clear();
    IN->seekg(0, std::ios_base::beg);

    // Read header. If corrupt header, close everything and output error:
    int ret = readHeader();
    if(ret != 0) {
      clear_buffers();
    }
    return(ret);
     // return(0);
  } else {
    return(-1);
  }
}

inline int pbam_in::readHeader() {
  if(magic_header) {
    cout << "Header is already read\n";
    return(-1);
  }

  magic_header = (char*)malloc(8+1);
  /* BAMSCALER FIX, as Defect 5 above: every allocation and every read in this
     function is now checked. read() returns the number of bytes it actually
     copied, which is how a header that stops short of its own length fields
     is told from one that is whole. */
  if(!magic_header) {
    cout << "Error reading BAM header - out of memory\n";
    return(-1);
  }
  if(read(magic_header, 8) != 8) {
    cout << "Error reading BAM header - file ends inside the magic string\n";
    free(magic_header); magic_header = NULL;
    return(-1);
  }
  if(strncmp(magic_header, magicstring, 4) != 0) {
    cout << "Invalid BAM magic string\n";
    free(magic_header); magic_header = NULL;
    return(-1);
  }

  uint32_t * u32 = (uint32_t *)(magic_header + 4);
  l_text = *u32;
  /* BAMSCALER FIX: (size_t) so that l_text + 1 cannot wrap to a small
     allocation that the read below would then overrun, and the result is
     checked, since a corrupt l_text asks for gigabytes. */
  headertext = (char*)malloc((size_t)l_text + 1);
  if(!headertext) {
    cout << "Error reading BAM header - header text length " << l_text
         << " could not be allocated; the header is corrupt\n";
    free(magic_header); magic_header = NULL;
    return(-1);
  }
  if(read(headertext, l_text) != l_text) {
    cout << "Error reading BAM header - file ends inside the header text\n";
    free(magic_header); magic_header = NULL;
    free(headertext); headertext = NULL;
    return(-1);
  }
  headertext[l_text] = '\0';  // BAMSCALER FIX: upstream leaves this byte unset

  char * u32c = (char*)malloc(5);
  if(!u32c) {
    cout << "Error reading BAM header - out of memory\n";
    free(magic_header); magic_header = NULL;
    free(headertext); headertext = NULL;
    return(-1);
  }
  if(read(u32c, 4) != 4) {
    cout << "Error reading BAM header - file ends before the reference count\n";
    free(u32c);
    free(magic_header); magic_header = NULL;
    free(headertext); headertext = NULL;
    return(-1);
  }
  u32 = (uint32_t *)u32c;
  n_ref = *u32;
  /* BAMSCALER FIX: the name buffer is sized from the length about to be read,
     where upstream uses char chrom_buffer[1000] and overruns it for any
     reference name of 1,000 characters or more. A short read ends the loop
     with an error, so a count larger than the file can hold -- 0xFFFFFFFF in
     the probe suite -- stops at the first reference that is not there instead
     of appending for as long as the machine has memory. */
  std::vector<char> chrom_buffer;
  std::string chrName;
  for(unsigned int i = 0; i < n_ref; i++) {
    if(read(u32c, 4) != 4) {
      cout << "Error reading BAM header - it names " << n_ref
           << " reference sequences but holds " << i << "\n";
      free(u32c);
      free(magic_header); magic_header = NULL;
      free(headertext); headertext = NULL;
      n_ref = 0; chr_names.resize(0); chr_lens.resize(0);
      return(-1);
    }
    u32 = (uint32_t *)u32c;
    const uint32_t l_name = *u32;
    if(l_name == 0) {
      // The stored length counts the terminating NUL, so it is never zero.
      cout << "Error reading BAM header - reference " << i
           << " has a name length of zero\n";
      free(u32c);
      free(magic_header); magic_header = NULL;
      free(headertext); headertext = NULL;
      n_ref = 0; chr_names.resize(0); chr_lens.resize(0);
      return(-1);
    }
    chrom_buffer.resize((size_t)l_name);
    if(read(&chrom_buffer[0], l_name) != l_name) {
      cout << "Error reading BAM header - file ends inside the name of "
           << "reference " << i << "\n";
      free(u32c);
      free(magic_header); magic_header = NULL;
      free(headertext); headertext = NULL;
      n_ref = 0; chr_names.resize(0); chr_lens.resize(0);
      return(-1);
    }
    chrName = std::string(&chrom_buffer[0], l_name-1);
    chr_names.push_back(chrName);

    if(read(u32c, 4) != 4) {
      cout << "Error reading BAM header - file ends before the length of "
           << "reference " << i << "\n";
      free(u32c);
      free(magic_header); magic_header = NULL;
      free(headertext); headertext = NULL;
      n_ref = 0; chr_names.resize(0); chr_lens.resize(0);
      return(-1);
    }
    u32 = (uint32_t *)u32c;
    chr_lens.push_back(*u32);
  }

  free(u32c);
  return(0);
}

#endif  // BAMSCALE_OMPBAM_PATCH_H
