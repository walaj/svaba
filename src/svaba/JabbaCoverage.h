#pragma once

// --jabba: binned fragment coverage for JaBbA, collected while svaba walks the
// BAM(s) for variant calling. This is the job mskilab's fragCounter does as a
// separate pass over the BAM; the counting rule here is the same one, so the
// raw counts match fragCounter's bin for bin:
//
//   count the forward read of each proper pair (flag 0x2 set; none of
//   unmapped, mate-unmapped, reverse, secondary, QC-fail, duplicate,
//   supplementary), MAPQ >= minmapq, |TLEN| <= 10000, in the bin holding the
//   fragment midpoint POS + TLEN/2 (POS 1-based, as fragCounter computes it).
//
// svaba reads the genome as overlapping chunks on many threads, so each read
// is counted by exactly one chunk: the one whose "core" holds the read's
// start. Cores partition the processed genome (see setRegions). The bin a read
// lands in may lie outside that core; counters are global and atomic, so that
// is fine and the totals do not depend on the thread count.
//
// At the end of `svaba run`, write() adds per-bin GC from the reference,
// corrects the counts for GC (and mappability, when estimated) with a loess
// fit as fragCounter does, and writes ${ID}.jabba.cov.txt.gz, which `jba`
// reads directly (--field ratio).
//
// Several BAMs: every tumor BAM (t001, t002, ...) is taken to be a different
// tumor and gets its own counts and its own file,
// ${ID}.<prefix>.jabba.cov.txt.gz, so one joint svaba run feeds one JaBbA run
// per tumor. Normal BAMs are pooled into one denominator shared by all of
// them. With a single tumor the file is just ${ID}.jabba.cov.txt.gz.

#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>
#include <map>
#include <unordered_map>
#include <vector>

#include "SeqLib/BamHeader.h"
#include "SeqLib/BamRecord.h"
#include "SeqLib/GenomicRegionCollection.h"

class SvabaLogger;

// `svaba jabba-cov`: redo the bias correction of an existing coverage file
// from the raw counts it holds (no BAM needed).
void runJabbaCov(int argc, char** argv);

class JabbaCoverage {

 public:

  // reads starting in [start, end) (0-based) are counted by this chunk
  struct Core {
    int32_t start = 0;
    int32_t end   = 0;
  };

  static constexpr int kMaxTlen = 10000;   // fragCounter max.tlen

  // `prefixes`: the prefix of every input BAM (t001, n001, ...)
  JabbaCoverage(const SeqLib::BamHeader& header, int window, int minmapq,
		bool paired, const std::vector<std::string>& prefixes);

  // Work out the core of every queued chunk and which bins the run covers.
  // Call once, before the worker threads start.
  void setRegions(const SeqLib::GRC& regions);

  // --jabba-map: read an external mappability track (BED / bedGraph, plain or
  // gzipped: chrom, 0-based start, end, score in [0,1]) and average it into the
  // bins. It then replaces the MAPQ-based estimate as the mappability
  // covariate. Contig names may differ from the BAM's by a "chr" prefix.
  // Returns false (after logging) if the file can't be used. Call before the
  // worker threads start.
  bool loadMapTrack(const std::string& file, SvabaLogger& logger);

  // core of a queued chunk; false if the region is not one of them
  bool core(const SeqLib::GenomicRegion& region, Core& c) const;

  // every chunk core as (contig id, start, end), in no particular order
  void allCores(std::vector<int32_t>& chr, std::vector<Core>& cores) const;

  // BAM prefix (t001, n001, ...) -> index of the counters its reads go to
  // (one per tumor BAM, one shared by all normal BAMs); -1 if unknown
  int sampleOf(const std::string& prefix) const {
    auto it = slot_.find(prefix);
    return it == slot_.end() ? -1 : it->second;
  }

  // count one record read by the chunk with core `c`. Thread safe.
  inline void count(int sample, const SeqLib::BamRecord& r, const Core& c) {
    const uint32_t flag = r.AlignmentFlag();
    const int32_t  pos  = r.Position();
    if (sample < 0 || pos < c.start || pos >= c.end)
      return;
    int64_t num; // twice the 1-based counting position
    if (paired_) {
      // samtools view -f 2 -F 3868
      if ((flag & 0x2) == 0 || (flag & 3868) != 0)
	return;
      const int64_t tlen = r.InsertSize();
      if (std::llabs(tlen) > kMaxTlen)
	return;
      num = 2 * (static_cast<int64_t>(pos) + 1) + tlen;
    } else {
      // single-end: every primary, mapped, non-duplicate read, by its start
      if ((flag & (0x4 | 0x100 | 0x200 | 0x400 | 0x800)) != 0)
	return;
      num = 2 * (static_cast<int64_t>(pos) + 1);
    }
    if (num < 0)
      return;
    const int32_t chr = r.ChrID();
    if (chr < 0 || chr >= static_cast<int32_t>(nbins_.size()))
      return;
    const int64_t bin = num / (2 * static_cast<int64_t>(window_));
    if (bin >= nbins_[chr])
      return;
    const size_t i = offset_[chr] + bin;
    // fragments at any MAPQ: the denominator of the bin's mappability
    anymapq_[i].fetch_add(1, std::memory_order_relaxed);
    if (r.MapQuality() >= minmapq_)
      counts_[sample][i].fetch_add(1, std::memory_order_relaxed);
  }

  // Correct and write one file per tumor (see top). With a normal, each file
  // also has the normal columns and `ratio` is tumor / normal. Returns false
  // (after logging) on failure.
  bool write(const std::string& id, const std::string& ref_fasta,
	     SvabaLogger& logger) const;

  int window() const { return window_; }

 private:

  int  window_;
  int  minmapq_;
  bool paired_;

  std::vector<std::string> chrname_;
  std::vector<int32_t>     chrlen_;
  std::vector<int64_t>     nbins_;   // bins per contig
  std::vector<size_t>      offset_;  // index of a contig's first bin
  size_t                   total_bins_ = 0;

  // BAM prefix -> index into counts_. Tumor BAMs take 0..tumors_.size()-1 in
  // prefix order; all normal BAMs share the next one. A run with no tumor BAM
  // treats each BAM as its own sample instead, with no denominator.
  std::map<std::string, int> slot_;
  std::vector<std::string>   tumors_;   // prefix of each tumor slot
  bool                       have_normal_ = false;

  // [slot][bin]
  std::vector<std::unique_ptr<std::atomic<uint32_t>[]>> counts_;
  // [bin], all samples pooled: fragments passing every filter but MAPQ. The
  // share of them at MAPQ >= minmapq is the bin's mappability as this library
  // sees it, used as the second bias covariate in place of an external
  // mappability track.
  std::unique_ptr<std::atomic<uint32_t>[]> anymapq_;

  // --jabba-map track: per bin, sum of score * bp and the bp it covers
  bool has_track_ = false;
  std::vector<float>    track_sum_;
  std::vector<uint32_t> track_bp_;

  // bp of each bin that lie inside some chunk core
  std::vector<uint32_t> covered_bp_;

  // chunk (chr, pos1) -> core
  std::unordered_map<uint64_t, Core> cores_;

  static uint64_t key(int32_t chr, int32_t pos1) {
    return (static_cast<uint64_t>(static_cast<uint32_t>(chr)) << 32) |
      static_cast<uint32_t>(pos1);
  }
};
