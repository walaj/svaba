#pragma once

#include <set>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <atomic>
#include <mutex>
#include "SeqLib/BamRecord.h"

#include "SeqLib/BWAIndex.h"
#include "SeqLib/BamHeader.h"
#include "SeqLib/GenomicRegionCollection.h"
#include "SeqLib/ReadFilter.h"
#include "LearnBamParams.h"
#include <ctime>

class SvabaOutputWriter;
class SvabaLogger;
namespace svaba { class MobileElementIndex; }
class SvabaOptions;
class SvabaOutputWriter;
class DBSnpFilter;
class JabbaCoverage;
class JabbaHets;

// Labeled annotation interval (e.g. a RepeatMasker / SegDup / custom BED row).
// Carries the BED col-4 label INLINE because GRC::CreateTreeMap CoordinateSorts
// m_grv, so a parallel label vector would desync from FindOverlappedIntervals
// indices — keeping the label in the element (like MateRegion does) is the
// robust pattern. Used for non-filtering per-breakend annotation (the
// `repeat_anno` bps column); see BreakPoint::setSequenceAnnotations().
struct AnnoRegion : public SeqLib::GenomicRegion {
  AnnoRegion() = default;
  AnnoRegion(int32_t c, uint32_t p1, uint32_t p2, char s, std::string lab)
    : SeqLib::GenomicRegion(c, p1, p2, s), label(std::move(lab)) {}
  std::string label;
};

#include "SvabaAssemblerConfig.h"
namespace svaba {
// Name prefix of every contig assembled in one window, e.g.
// c_fermi_chr12_18000000_18025000; a contig is <prefix>_<N>C.
inline std::string contigWindowPrefix(const SeqLib::GenomicRegion& region,
                                      const SeqLib::BamHeader& header) {
  return std::string("c_") + kAssemblerTag + "_" + region.ChrName(header) + "_" +
    std::to_string(region.pos1) + "_" + std::to_string(region.pos2);
}
}

class SvabaSharedConfig {
  
 public:

 SvabaSharedConfig(SvabaLogger&        _logger,
		   SvabaOptions&       _opts,
		   SvabaOutputWriter&  _writer)
   : logger(_logger),
    opts(_opts),
    writer(_writer) {}

  // Delete copy constructor and copy assignment
  SvabaSharedConfig(const SvabaSharedConfig&) = delete;
  SvabaSharedConfig& operator=(const SvabaSharedConfig&) = delete;
  
  // Delete move constructor and move assignment
  SvabaSharedConfig(SvabaSharedConfig&&) = delete;
  SvabaSharedConfig& operator=(SvabaSharedConfig&&) = delete;
  
  size_t total_regions_to_process = 0;
  // incremented by every worker thread at the start of a region
  std::atomic<size_t> total_regions_done{0};

  struct timespec start;

  // store which readgroups we already warned about. Shared by all worker
  // threads: take warned_mtx for every read or insert.
  std::unordered_set<std::string> warned;
  std::mutex warned_mtx;

  // First fatal error of the run, raised in a worker thread or while a
  // per-thread output was closed. Once set, workers stop taking regions and
  // `svaba run` exits non-zero without its completion banner.
  std::atomic<bool> run_failed{false};
  void fail(const std::string& what) {
    std::lock_guard<std::mutex> lk(fail_mtx_);
    if (fail_msg_.empty())
      fail_msg_ = what;
    run_failed.store(true);
  }
  std::string failMessage() {
    std::lock_guard<std::mutex> lk(fail_mtx_);
    return fail_msg_;
  }
  
  SvabaLogger&          logger;

  SvabaOptions&         opts;
  
  SvabaOutputWriter&     writer; 
  
  SeqLib::BWAIndexPtr   bwa_idx;
  
  SeqLib::BamHeader     header;

  SeqLib::GRC           blacklist;

  // optional non-filtering annotation track(s) (--annotation BED), queried
  // per-breakend to populate the bps `repeat_anno` column. Labels live in the
  // AnnoRegion elements. Empty unless --annotation was given.
  SeqLib::GenomicRegionCollection<AnnoRegion> annotation;

  SeqLib::GRC           file_regions;

  // mobile-element consensus k-mer index (MEI recognition); null with --no-mei.
  // Built once in run_svaba before the workers start, read-only afterwards.
  std::shared_ptr<const svaba::MobileElementIndex> me_index;

  // --contigs-from: contig alignment records of an earlier run, keyed by the
  // assembly-window prefix of the contig name. Loaded once in run_svaba,
  // read-only afterwards; null when the option is off.
  std::shared_ptr<const std::unordered_map<std::string, SeqLib::BamRecordPtrVector>> contig_store;

  SeqLib::GRC           germline_svs;

  // --jabba binned coverage counters; null when the option is off. Created in
  // run_svaba before the workers start; counting is thread safe.
  std::shared_ptr<JabbaCoverage> jabba;
  // --jabba-hets allele counters at SNP sites; null when the option is off
  std::shared_ptr<JabbaHets> jabba_hets;

  int readlen = -1;
  double insertsize = -1;

  // Effective 5' soft-clip tag-trim length (bp), set after learning: the max
  // detected recurrent-tag length across all BAMs/RGs, unless overridden by
  // --tag-trim / --no-tag-trim. 0 = no trimming. Consumed by the BAM walker
  // (svabaRead::TrimTag5p) to strip an untrimmed UMI/adapter/spacer from read
  // 5' ends before assembly. See LearnBamParams::detectTag.
  int tag_trim_5p = 0;
  
  std::shared_ptr<DBSnpFilter>           dbsnp_filter;

  SeqLib::Filter::ReadFilterCollection  mr;

  std::unordered_map<std::string, LearnBamParams> bamStats;

  // needed for aligned contig
  std::set<std::string> prefixes;

  std::string args = "svaba";

 private:
  std::mutex  fail_mtx_;
  std::string fail_msg_;
};
