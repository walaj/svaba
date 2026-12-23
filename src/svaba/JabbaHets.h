#pragma once

// --jabba-hets: allele counts at known SNP sites for JaBbA, collected while
// svaba walks the BAM(s), the way --jabba collects binned coverage. This is
// the job mskilab's hetpileups (Pileups.R -> bamUtils::mafcount ->
// Rsamtools::applyPileups) does as a separate pass. JaBbA uses the counts to
// estimate purity and ploidy from allele fractions instead of from coverage
// alone; it needs both the tumor and the normal counts for that.
//
// The counting rule is the reference pipeline's, so the counts match it site
// for site (see kSkipFlags / kMinBaseQ):
//
//   every mapped record covering the site counts once: duplicates, secondary,
//   supplementary and QC-fail records included (the htslib pileup under
//   Rsamtools only drops unmapped reads), at any MAPQ, with both mates of a
//   pair counted where they overlap. A base counts when its quality is >= 20
//   and it equals the site's REF or ALT base; deletions and reference skips
//   over the site count for neither.
//
// One difference: hetpileups caps the pileup depth (--maxdepth, 500 by
// default); no cap is applied here.
//
// As for coverage, each record is counted by exactly one chunk, the one whose
// core holds the record's start, so the totals do not depend on the thread
// count. A site is written only when every read that could cover it was read
// (see setCovered).
//
// Output: one file per tumor BAM, ${ID}.jabba.hets.txt.gz (one tumor) or
// ${ID}.<prefix>.jabba.hets.txt.gz, with the columns of hetpileups' sites.txt;
// normal BAMs are pooled. `jba ... --hets FILE` reads it.

#include <atomic>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "htslib/sam.h"

// `svaba jabba-hets`: the same counting as a standalone pass over the BAMs
void runJabbaHets(int argc, char** argv);

class JabbaHets {

 public:

  // records with any of these flags are not counted (unmapped only)
  static constexpr uint32_t kSkipFlags = BAM_FUNMAP;
  static constexpr int kMinBaseQ = 20;  // bamUtils::varcount min.baseq
  // a site is complete when read starts were read from this far left of it
  static constexpr int32_t kPad = 1000;

  // half-open, 0-based range of read starts on one contig
  struct Interval {
    int32_t chr = 0, start = 0, end = 0;
  };

  // contigs of the BAM header, and the prefix of every input BAM (t001, ...)
  JabbaHets(const std::vector<std::string>& chrname,
	    const std::vector<int32_t>& chrlen,
	    const std::vector<std::string>& prefixes);

  // Tumor BAMs take slots 0..n-1 in prefix order and all normal BAMs share
  // the next one; with no tumor BAM every BAM is its own slot and there is no
  // normal. Shared with JabbaCoverage so the two agree.
  static void assignSlots(const std::vector<std::string>& prefixes,
			  std::map<std::string, int>& slot,
			  std::vector<std::string>& tumors, bool& have_normal);

  // Read the SNP sites: a VCF (CHROM POS ID REF ALT ...) or a BED-like table
  // (chrom, 0-based start, end, ref, alt), plain or gzipped. Only biallelic
  // single-base A/C/G/T sites are kept. Contig names may differ from the BAM's
  // by a "chr" prefix. Returns false with `msg` set if the file can't be used;
  // on success `msg` is a one-line summary. Call before any counting.
  bool loadSites(const std::string& file, std::string& msg);

  // The read starts the run reads (chunk cores, or whole regions). Sites
  // outside them, or closer than kPad to the left edge of a read stretch, are
  // left out of the output.
  void setCovered(std::vector<Interval> cores);

  int sampleOf(const std::string& prefix) const {
    auto it = slot_.find(prefix);
    return it == slot_.end() ? -1 : it->second;
  }

  bool haveNormal() const { return have_normal_; }
  size_t numTumors() const { return tumors_.size(); }
  size_t numSites() const { return pos_.size(); }
  bool hasSites(int32_t chr) const {
    return chr >= 0 && chr < static_cast<int32_t>(first_.size()) - 1 &&
      first_[chr + 1] > first_[chr];
  }
  // 0-based position of a contig's first and last site (contig must have sites)
  int32_t firstSite(int32_t chr) const { return pos_[first_[chr]]; }
  int32_t lastSite(int32_t chr) const { return pos_[first_[chr + 1] - 1]; }

  // Count one record, read by the chunk that owns the read starts in
  // [core_start, core_end). Thread safe.
  inline void count(int sample, const bam1_t* b, int32_t core_start, int32_t core_end) {
    const bam1_core_t& c = b->core;
    if (sample < 0 || c.pos < core_start || c.pos >= core_end)
      return;
    if ((c.flag & kSkipFlags) != 0 || c.tid < 0 ||
	c.tid >= static_cast<int32_t>(first_.size()) - 1 || c.l_qseq <= 0)
      return;
    const size_t end = first_[c.tid + 1];
    if (first_[c.tid] == end || c.pos >= chrlen_[c.tid])
      return;
    // first site at or right of the read start
    size_t i = bucket_[boff_[c.tid] + (c.pos >> kShift)];
    while (i < end && pos_[i] < c.pos)
      ++i;
    if (i >= end)
      return;

    const uint32_t* cig = bam_get_cigar(b);
    const uint8_t* seq  = bam_get_seq(b);
    const uint8_t* qual = bam_get_qual(b);
    std::atomic<uint32_t>* cnt = counts_[sample].get();
    int64_t r = c.pos; // reference position of the next base
    int32_t q = 0;     // query position of the next base
    for (uint32_t k = 0; k < c.n_cigar; ++k) {
      const int op = bam_cigar_op(cig[k]);
      const int32_t len = bam_cigar_oplen(cig[k]);
      switch (op) {
      case BAM_CMATCH: case BAM_CEQUAL: case BAM_CDIFF:
	for (; i < end && pos_[i] < r + len; ++i) {
	  const int32_t qp = q + static_cast<int32_t>(pos_[i] - r);
	  if (qp >= c.l_qseq) // CIGAR longer than the sequence
	    return;
	  if (qual[qp] < kMinBaseQ)
	    continue;
	  const uint8_t base = bam_seqi(seq, qp);
	  if (base == ref_[i])
	    cnt[2 * i].fetch_add(1, std::memory_order_relaxed);
	  else if (base == alt_[i])
	    cnt[2 * i + 1].fetch_add(1, std::memory_order_relaxed);
	}
	r += len;
	q += len;
	break;
      case BAM_CDEL: case BAM_CREF_SKIP:
	r += len;
	while (i < end && pos_[i] < r) // deleted / skipped at the site
	  ++i;
	break;
      case BAM_CINS: case BAM_CSOFT_CLIP:
	q += len;
	break;
      default: // hard clip, pad
	break;
      }
      if (i >= end)
	return;
    }
  }

  // Write one file per tumor (see top). With `all_sites` every complete site
  // is written; otherwise only those where the pooled normal shows both the
  // REF and the ALT base at least once (hetpileups' default, --filter TRUE).
  // Returns false with `msg` set on failure; on success each line of `msg`
  // describes a file written.
  bool write(const std::string& id, bool all_sites, std::string& msg) const;

 private:

  static constexpr int kShift = 10; // 1 kb lookup buckets

  std::vector<std::string> chrname_;
  std::vector<int32_t>     chrlen_;

  std::map<std::string, int> slot_;
  std::vector<std::string>   tumors_;
  bool                       have_normal_ = false;

  // sites of all contigs, sorted by contig then position (0-based);
  // contig c owns [first_[c], first_[c + 1])
  std::vector<size_t>  first_;
  std::vector<int32_t> pos_;
  std::vector<uint8_t> ref_, alt_; // htslib 4-bit base codes (A 1, C 2, G 4, T 8)

  // per contig, per 1 kb bucket: index of the first site at or right of the
  // bucket start. boff_[c] is where contig c's buckets begin.
  std::vector<size_t>   boff_;
  std::vector<uint32_t> bucket_;

  // [slot][2 * site] REF count, [2 * site + 1] ALT count
  std::vector<std::unique_ptr<std::atomic<uint32_t>[]>> counts_;

  // merged, sorted stretches of read starts that were read
  std::vector<Interval> covered_;
  bool complete(int32_t chr, int32_t pos) const;
};
