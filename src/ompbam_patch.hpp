/* ompbam_patch.hpp -- corrected definitions for ompBAM functions that return
   wrong results.

   BamScaleR reads BAM files through the ompBAM C++ library (Wong, Bioconductor).
   Three defects in ompBAM 1.16.0 make a BamScaleR result differ from
   Rsamtools::scanBam() and GenomicAlignments::readGAlignments() without any
   error or warning. Two of them are corrected here rather than in R, because
   the affected code decides what the reader returns; the third is corrected in
   bamscale.cpp, as noted under Defect 2 below.

   Include this header in place of <ompBAM.hpp>; it includes ompBAM itself.

   This file reproduces most of two ompBAM source files verbatim, because each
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
  if(n_ref == 0) {
    cout << "No chromosome names stored. Is pbam_in::readHeader() been run yet?\n";
    error_state = -1;
    return(-1);
  }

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

#endif  // BAMSCALE_OMPBAM_PATCH_H
