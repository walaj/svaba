#include "SvabaRegionProcessor.h"
#include "MobileElement.h"

extern "C" {
#include "fml.h"
}
#include <iomanip>  // For std::setw and std::right
#include <stdexcept>
#include <sstream>  // For std::ostringstream
#include <chrono>
#include <cstring>  // For memset
#include <algorithm>  // std::remove_if (artifact-skip)
#include <vector>
#include <cstdint>  // uint64_t (deterministic bp_id)
#include <cstdio>   // std::snprintf (deterministic bp_id)

#include "SvabaDebug.h"
#include "SvabaUtils.h"
#include "SvabaOutputWriter.h"
#include "ContigAlignmentScore.h"

#include "SeqLib/BWAAligner.h"
#include "SeqLib/GenomicRegion.h"
#include "SeqLib/GenomicRegionCollection.h"
#include "SeqLib/BFC.h"
#include "SeqLib/BamRecord.h"

#include "SvabaRead.h"
#include "SvabaAssemblerEngine.h"

using SeqLib::GenomicRegion;
using SeqLib::GRC;
using SeqLib::AddCommas;
using SeqLib::BFC;
using SeqLib::BamRecordVector;
using SeqLib::CigarMap;
using SeqLib::UnalignedSequenceVector;
using SeqLib::BWAIndexPtr;
using SeqLib::BWAAligner;
using SeqLib::BWAIndex;
using SeqLib::BamRecordPtr;
using SeqLib::BamRecordPtrVector;

using std::vector;
using std::unordered_map;
using std::unordered_set;
using std::string;

#include "SvabaAssemblerConfig.h"

namespace {

// ---- SvABA2 somatic-safety net: junction-kmer scan over excluded reads ----
// Reads excluded from assembly/r2c (adapter read-through, blacklist-self) are
// scanned for each BP's junction kmer so junction-spanning normal evidence
// can never be silently lost (a missed normal read => false somatic). These
// helpers do an alignment-free >=19/20 (<=1 mismatch), both-strand match.

// local reverse-complement (avoids pulling a SeqLib seq-util dependency here)
std::string revcompStr(const std::string& s) {
  std::string r(s.size(), 'N');
  for (size_t i = 0; i < s.size(); ++i) {
    switch (s[s.size() - 1 - i]) {
      case 'A': case 'a': r[i] = 'T'; break;
      case 'T': case 't': r[i] = 'A'; break;
      case 'C': case 'c': r[i] = 'G'; break;
      case 'G': case 'g': r[i] = 'C'; break;
      default:            r[i] = 'N'; break;
    }
  }
  return r;
}

// Hamming distance <= 1 between k and s[start, start+|k|)? Early-exits at 2.
inline bool hammingLE1(const std::string& s, int start, const std::string& k) {
  int mm = 0;
  const int K = static_cast<int>(k.size());
  for (int i = 0; i < K; ++i)
    if (s[start + i] != k[i] && ++mm > 1)
      return false;
  return true;
}

// Does s contain k with <= 1 mismatch (>= 19/20 for a 20-mer)? Pigeonhole:
// a <=1-mismatch hit leaves at least one half of k exact (the single mismatch
// can fall in only one half), so anchor on exact half-matches via find() then
// verify the full window. Far cheaper than a full sliding Hamming scan.
bool seqHasKmerFuzzy(const std::string& s, const std::string& k) {
  const int K = static_cast<int>(k.size());
  if (static_cast<int>(s.size()) < K) return false;
  const int h = K / 2;
  const std::string h1 = k.substr(0, h);
  const std::string h2 = k.substr(h);
  for (size_t p = s.find(h1); p != std::string::npos; p = s.find(h1, p + 1)) {
    const int start = static_cast<int>(p);
    if (start + K <= static_cast<int>(s.size()) && hammingLE1(s, start, k))
      return true;
  }
  for (size_t p = s.find(h2); p != std::string::npos; p = s.find(h2, p + 1)) {
    const int start = static_cast<int>(p) - h;
    if (start >= 0 && start + K <= static_cast<int>(s.size()) &&
        hammingLE1(s, start, k))
      return true;
  }
  return false;
}

} // namespace

// ---------------------------------------------------------------------------
// Alt-contig demotion: after BWA aligns a contig, prefer standard-chromosome
// placements over alt/decoy when the alignment quality is comparable.
//
// BWA-MEM sometimes places a contig fragment on an alt contig (e.g.
// chr11_JH159136v1_alt) when chr11 proper has an equally good alignment.
// If the alt later gets blacklisted, the real breakpoint is lost. Fix: for
// each primary/supplementary fragment on a non-standard chr, check if a
// secondary on a standard chr covers the same query range with comparable
// AS. If so, swap their SAM flags so the standard-chr placement becomes
// the active fragment and the alt-chr one becomes a secondary.
// ---------------------------------------------------------------------------
namespace {

// Query interval [start, end) consumed by an alignment, in contig
// coordinates. Uses the CIGAR to find leading/trailing soft-clip
// (hardclip=false so all clips are soft).
inline std::pair<int,int> queryInterval(const SeqLib::BamRecord& r) {
  const auto cig = r.GetCigar();
  int lead_clip = 0, trail_clip = 0, qlen = r.Length();
  if (cig.size() > 0) {
    if (cig.front().Type() == 'S') lead_clip = cig.front().Length();
    if (cig.size() > 1 && cig.back().Type() == 'S')
      trail_clip = cig.back().Length();
  }
  return {lead_clip, qlen - trail_clip};
}

// Reciprocal overlap fraction between two intervals.
inline double reciprocalOverlap(std::pair<int,int> a, std::pair<int,int> b) {
  int ov = std::max(0, std::min(a.second, b.second) - std::max(a.first, b.first));
  int la = a.second - a.first, lb = b.second - b.first;
  if (la <= 0 || lb <= 0) return 0.0;
  return std::min(static_cast<double>(ov) / la, static_cast<double>(ov) / lb);
}

// Number of swaps performed (for logging).
size_t preferStandardChromosomes(BamRecordPtrVector& alns, int maxStdChr) {
  if (maxStdChr < 0) return 0; // --non-human: no preference

  size_t n_swaps = 0;
  for (size_t i = 0; i < alns.size(); ++i) {
    auto& aln = alns[i];
    if (!aln || !aln->MappedFlag()) continue;
    if (aln->SecondaryFlag())       continue; // only consider primary/supp
    if (aln->ChrID() <= maxStdChr)  continue; // already on a standard chr

    int32_t orig_as = 0;
    aln->GetIntTag("AS", orig_as);
    auto orig_qi = queryInterval(*aln);

    size_t best_j = SIZE_MAX;
    int32_t best_as = -1;

    for (size_t j = 0; j < alns.size(); ++j) {
      auto& sec = alns[j];
      if (!sec || !sec->MappedFlag()) continue;
      if (!sec->SecondaryFlag())      continue; // must be a secondary
      if (sec->ChrID() > maxStdChr)   continue; // also non-standard

      int32_t sec_as = 0;
      sec->GetIntTag("AS", sec_as);

      // Must be within 5% of the non-standard alignment's AS
      if (orig_as > 0 && sec_as < static_cast<int32_t>(orig_as * 0.95))
        continue;

      // Must cover similar query range (>= 80% reciprocal overlap)
      if (reciprocalOverlap(orig_qi, queryInterval(*sec)) < 0.80)
        continue;

      if (sec_as > best_as) {
        best_as = sec_as;
        best_j  = j;
      }
    }

    if (best_j != SIZE_MAX) {
      auto& promoted = alns[best_j];

      SVABA_TRACE(aln->Qname(),
                  "ALT_DEMOTION: chr" << aln->ChrID()
                  << " AS=" << orig_as
                  << " -> chr" << promoted->ChrID()
                  << " AS=" << best_as
                  << (aln->SupplementaryFlag() ? " (supp)" : " (pri)"));

      // Swap SAM flags: demote non-standard to secondary,
      // promote standard to the role the non-standard held.
      bool was_supp = aln->SupplementaryFlag();

      // Demote: secondary=1, supplementary=0
      aln->raw()->core.flag |=  BAM_FSECONDARY;
      aln->raw()->core.flag &= ~BAM_FSUPPLEMENTARY;

      // Promote: secondary=0, supplementary=was_supp
      promoted->raw()->core.flag &= ~BAM_FSECONDARY;
      if (was_supp)
        promoted->raw()->core.flag |= BAM_FSUPPLEMENTARY;
      else
        promoted->raw()->core.flag &= ~BAM_FSUPPLEMENTARY;

      ++n_swaps;
    }
  }
  return n_swaps;
}

// A fragment has a "local competitor" when a near-equal secondary placement
// of the same contig bases (>= SECONDARY_FRAC of the score, >= 80% reciprocal
// query overlap) lies within kLocalCompetitorDist of ANOTHER fragment of the
// contig, while the fragment itself is far from it (other chromosome, or
// further than that distance). The long-range junction then has a nearly as
// good local explanation, so the fragment's confidence is set to 0 (see the
// tagging loop). Must run before the secondaries are stripped.
inline constexpr int kLocalCompetitorDist = 1'000'000;

std::vector<const SeqLib::BamRecord*>
fragmentsWithLocalCompetitor(const BamRecordPtrVector& alns) {
  std::vector<const SeqLib::BamRecord*> out;
  auto near = [](const SeqLib::BamRecord& a, const SeqLib::BamRecord& b) {
    return a.ChrID() == b.ChrID() &&
      std::abs(a.Position() - b.Position()) <= kLocalCompetitorDist;
  };
  for (const auto& f : alns) {
    if (!f || !f->MappedFlag() || f->SecondaryFlag()) continue;
    const auto f_qi = queryInterval(*f);
    bool hit = false;
    for (const auto& s : alns) {
      if (hit) break;
      if (!s || !s->MappedFlag() || !s->SecondaryFlag()) continue;
      if (reciprocalOverlap(f_qi, queryInterval(*s)) < 0.80) continue;
      for (const auto& g : alns) {
        if (!g || g == f || !g->MappedFlag() || g->SecondaryFlag()) continue;
        if (!near(*f, *g) && near(*s, *g)) { hit = true; break; }
      }
    }
    if (hit) out.push_back(f.get());
  }
  return out;
}

} // anon namespace

SvabaRegionProcessor::SvabaRegionProcessor(SvabaSharedConfig& sh_cf) : sc(sh_cf)
{ }

GRC SvabaRegionProcessor::runMateCollectionLoop(const GenomicRegion& region,
						 svabaThreadUnit& stu)
{

  // store the newly found bad mate regions
  GRC this_bad_mate_regions; 

  MateRegionVector all_somatic_mate_regions;
  // add the origional, don't want to double back    
  all_somatic_mate_regions.add(MateRegion(region.chr, region.pos1, region.pos2));
  
  // collect together mate regions from control
  MateRegionVector normal_mate_regions;
  for (const auto& [key, walker] : stu.walkers) {
    if (!key.empty() && key[0] == 'n') {
      normal_mate_regions.Concat(walker->mate_regions);
    }
  }  
  normal_mate_regions.MergeOverlappingIntervals();
  normal_mate_regions.CreateTreeMap();
  
  // get the mates from somatic 3+ mate regions
  // that don't overlap with normal mate region
  MateRegionVector somatic_mate_regions;
  for (const auto& [key, walker] : stu.walkers) {
    if (!key.empty() && key[0] == 't') {
      for (const auto& i : walker->mate_regions) {
	if (i.count >= sc.opts.mateLookupMin &&
	    !normal_mate_regions.CountOverlaps(i) &&
	    //!stu.badd.CountOverlaps(i) && //TODO - don't use this anymore
	    (sc.blacklist.empty() || !sc.blacklist.CountOverlaps(i)))
	  {
	    somatic_mate_regions.add(i);
	  }
      }
    }
  }  
  somatic_mate_regions.MergeOverlappingIntervals();
  
  // if none, then we're done
  if (somatic_mate_regions.size() == 0)
    return GRC();
  
  // print out to log
  for (auto& i : somatic_mate_regions)
    sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log, 
		  "......mate region ",
		  i.ToString(sc.header) ,
		  " case read count that triggered lookup: ",
		  i.count);
  
  // convert MateRegionVector to GRC
  GRC somatic_mate_region_collection;
  for (const auto& s : somatic_mate_regions) 
    somatic_mate_region_collection.add(
				       GenomicRegion(s.chr, s.pos1, s.pos2, s.strand));
  somatic_mate_region_collection.MergeOverlappingIntervals();
  somatic_mate_region_collection.CreateTreeMap();
  
  // convert MateRegionVector to GRC
  GRC gg;
  for (auto& s : somatic_mate_regions) 
    gg.add(GenomicRegion(s.chr, s.pos1, s.pos2, s.strand));
  
  // collect the reads for this round
  for (auto& [key, walker] : stu.walkers) {
    const int before = walker->reads.size();
    walker->m_limit = sc.opts.mate_region_lookup_limit;
    
    if (!walker->SetRegions(gg))
      continue;
    
    walker->get_coverage = false;
    walker->get_mate_regions = false;
    walker->mate_regions.clear();

    auto prior_end = walker->reads.end();
    GRC bad = walker->readBam(stu);

    // reset
    walker->m_limit = sc.opts.weird_read_limit;
    walker->get_coverage = true;
    walker->get_mate_regions = true;
    
    //stu.badd.Concat(bad);
    //stu.badd.MergeOverlappingIntervals();
    //stu.badd.CreateTreeMap();
    
    assert(!key.empty());
    auto& count = (key[0] == 't') ? stu.st.mate_read_count.first : stu.st.mate_read_count.second;    
    count += walker->reads.size() - before;
  }
  
  sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log,
		"......Mate region reads: <case, control>: <",
		stu.st.mate_read_count.first, ",",
		stu.st.mate_read_count.second, ">");

  return somatic_mate_region_collection;
}

// SvABA2.0 v5: distant-read recovery. When a contig maps to two (or more)
// well-separated genomic loci (a large SV / translocation) but no discordant
// reads triggered the mate-region lookup, the reads sitting at the DISTANT
// breakend are never collected — so split support there (often the normal/
// blood) is invisible and the call looks falsely somatic off region A alone.
// This returns the distant fragment windows so process() can fetch + r2c those
// reads. Gated (per design): multi-fragment contigs only; the fragment must lie
// outside region A (padded ~2 insert sizes) and outside the already-walked
// discordant mate regions; blacklist + max-mate-chr honored; capped.
static SeqLib::GRC computeDistantRegions(
    const SeqLib::GenomicRegion& region,
    const std::unordered_map<std::string, AlignedContig>& acs,
    const SeqLib::GRC& already_walked,
    const SvabaSharedConfig& sc) {

  const int isz = (sc.insertsize > 0) ? static_cast<int>(sc.insertsize) : 1000;
  const int rl  = (sc.readlen   > 0) ? sc.readlen                       : 200;
  const size_t kMaxWindows = 6;

  // "local" zone we do NOT treat as distant: region A padded by ~2 insert sizes.
  SeqLib::GenomicRegion localPad = region;
  localPad.Pad(2 * isz);

  SeqLib::GRC walked = already_walked;   // discordant somatic mate regions
  walked.add(localPad);
  walked.MergeOverlappingIntervals();
  walked.CreateTreeMap();

  SeqLib::GRC distant;
  for (const auto& kv : acs) {
    const AlignedContig& ac = kv.second;
    if (ac.getFragCount() < 2) continue;            // single-part contig = indel, not an SV
    for (SeqLib::GenomicRegion fr : ac.getFragmentGenomicRegions()) {
      if (fr.IsEmpty() || fr.chr < 0) continue;
      if (sc.opts.maxMateChrID >= 0 && fr.chr > sc.opts.maxMateChrID) continue;
      if (walked.CountOverlaps(fr) > 0) continue;    // local or already walked
      if (!sc.blacklist.empty() && sc.blacklist.CountOverlaps(fr) > 0) continue;
      fr.Pad(rl);                                    // catch reads clipped at the breakend
      distant.add(fr);
      if (distant.size() >= kMaxWindows) break;
    }
    if (distant.size() >= kMaxWindows) break;
  }
  if (distant.size()) {
    distant.MergeOverlappingIntervals();
    distant.CreateTreeMap();
  }
  return distant;
}

// Deterministic, content-derived BreakPoint id. The old scheme
// (svabaThreadUnit::next_bp_id -> "bpTTTNNNNNNNN") baked in the worker-thread ID
// and a per-thread counter, so the SAME variant received a DIFFERENT id
// depending on which thread (and in what order) processed its region. That made
// the bp_id column -- and every join keyed on it (the bi:Z BAM tag, r2c.db
// split_bps/disc_bps, the VCF EVENT field) -- vary run-to-run even though the
// calls were byte-identical (see the BFC k-mer determinism fix, v2.3.1). Here
// the id is derived purely from the BP's stable content via FNV-1a, so the same
// BP yields the same id across runs, threads, and -p settings. The tuple
// {cname, both breakends (chr/pos/strand), both contig positions (cpos), kind}
// uniquely identifies a BP -- two distinct BPs on one contig must differ in a
// breakend coordinate or a contig position -- so the hash can never merge two
// different variants onto one id. Format: "bp" + 16 lowercase hex digits.
static std::string deterministicBpId(const BreakPoint& bp) {
  uint64_t h = 1469598103934665603ULL;            // FNV-1a 64-bit offset basis
  auto mix_bytes = [&](const char* p, int n) {
    for (int i = 0; i < n; ++i) { h ^= (unsigned char)p[i]; h *= 1099511628211ULL; }
    h ^= 0xFFu; h *= 1099511628211ULL;            // field separator
  };
  auto mix_int = [&](long long v) {
    char b[24]; int n = std::snprintf(b, sizeof(b), "%lld", v); mix_bytes(b, n);
  };
  mix_bytes(bp.cname.c_str(), (int)bp.cname.size());
  mix_int(bp.b1.gr.chr); mix_int(bp.b1.gr.pos1); mix_int((long long)bp.b1.gr.strand); mix_int(bp.b1.cpos);
  mix_int(bp.b2.gr.chr); mix_int(bp.b2.gr.pos1); mix_int((long long)bp.b2.gr.strand); mix_int(bp.b2.cpos);
  mix_int(static_cast<int>(bp.svtype));
  char out[24];
  std::snprintf(out, sizeof(out), "bp%016llx", (unsigned long long)h);
  return std::string(out);
}


bool SvabaRegionProcessor::process(const SeqLib::GenomicRegion& region,
                                   svabaThreadUnit&             unit,
                                   size_t                       threadId)
{

  // SvABA2.0: are any dump-reads BAMs going to be written? Used to skip
  // bi:Z and bz:Z tag bookkeeping on the read hot path when no dump
  // output is requested — the tags feed only the weird/discordant/
  // corrected BAM writers in SvabaOutputWriter, so under the default
  // production command line (no --dump-reads) the tag work is pure
  // waste. Declared at function scope so both the r2c-alignment
  // (bz:Z) and BP-finalization (bi:Z) blocks see it.
  const bool need_read_tags =
      sc.opts.dump_weird_reads      ||   // compile-time constexpr
      sc.opts.dump_discordant_reads ||   // both flip together under
      sc.opts.dump_corrected_reads;      // --dump-reads

  // count for this unit
  unit.processed_count++;
  // this region's number in the run. The counter is shared by all workers, so
  // take the value the increment returned and use that copy below.
  const size_t regions_done = ++sc.total_regions_done;
  if (regions_done % 1000 == 0) {
    std::ostringstream msg;
    msg << "...processing "
	<< std::right << std::setw(5) << SeqLib::AddCommas(regions_done)
	<< " of "
	<< std::right << std::setw(6) << SeqLib::AddCommas(sc.total_regions_to_process)
	<< "  " << SeqLib::displayRuntime(sc.start)
	<< "  " << sc.header.IDtoName(region.chr)
	<< ":" << SeqLib::AddCommas(region.pos1);
    sc.logger.log(true, true, msg.str());
  }
  
  sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log,
		"===Running region ", region.ToString(sc.header),
		" on thread ", unit.threadId);
  
  // start a new timer
  unit.st = svabaUtils::svabaTimer();
  unit.st.gr = region;
  unit.st.start();
  
  // get the reference sequence of the local region
  string lregion;
  try {
    lregion = unit.ref_genome->QueryRegion(sc.header.IDtoName(region.chr), region.pos1, region.pos2);
  } catch (...) {
    std::cerr << " Caught exception for lregion with reg " << region.ToString(sc.header);
    lregion = "";
  }
  std::vector<std::pair<int,int>> repeats_to_avoid = svabaUtils::find_repeats(lregion, 20,10);
  SeqLib::GRC local_blacklist;
  for (auto& [key, walker] : unit.walkers) {  
    for (const auto& [st, sp] : repeats_to_avoid) {
      walker->local_blacklist.add(GenomicRegion(region.chr, region.pos1 + st, region.pos1 + sp));
    }
    walker->local_blacklist.MergeOverlappingIntervals();
    walker->local_blacklist.CreateTreeMap();
  }
  if (repeats_to_avoid.size())
    sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log, "  found ref repeats at"); //debug
  for (const auto& [st,sp] : repeats_to_avoid) {
    sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log, "  ",region.ChrName(sc.header),
		  ":",region.pos1 + st, "-",region.pos1+sp);    
  }
  
  
  // holder for Bam: (read : cigar)
  unordered_map<string, CigarMap> cigmap;
  
  // loop all of the BAMs (walkers)
  CountPair read_counts = {0,0}; //tumor, normal
  for (auto& [key, walker] : unit.walkers) {
    
    // Set regions based on command-line region or file-defined intervals
    if (!region.IsEmpty()) {
      // false means the BAM or its index is not usable. Stop here with a
      // message: going on would abort further down with no explanation.
      if (!walker->SetRegion(region))
	throw std::runtime_error("cannot read region " + region.ToString(sc.header) +
				 " from the " + key + " BAM (file or index not readable)");
    }
    else if (!sc.file_regions.empty())
      walker->SetRegions(sc.file_regions);
    // else: walk entire BAM (default)
    
    sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log, "---running svabaBamWalker", *walker);

    // reset the walker params
    walker->m_limit = sc.opts.weird_read_limit;
    walker->max_cov = sc.opts.maxCov;   // wire --max-cov so the weird-coverage subsample is actually applied
    walker->get_coverage = true;
    walker->get_mate_regions = true;
    // --jabba: count binned depth on this, the one full read of the chunk
    walker->jabba_on = sc.jabba && !region.IsEmpty() &&
      sc.jabba->core(region, walker->jabba_core);
    walker->jabba_sample = sc.jabba ? sc.jabba->sampleOf(key) : -1;
    walker->jabba_hets = walker->jabba_on ? sc.jabba_hets.get() : nullptr;
    SeqLib::GRC bad = walker->readBam(unit);
    walker->jabba_on = false;
    walker->jabba_hets = nullptr;
    //unit.badd.Concat(bad);

    sc.logger.log(sc.opts.verbose > 3, false, "...finished reading, found ", bad.size(), " bad regions");

    // TODO - right now we don't do anything with these bad regions
    //unit.badd.MergeOverlappingIntervals();
    //unit.badd.CreateTreeMap(); 
    
    // Update read count based on sample type
    auto& count = (key[0] == 't') ? unit.st.weird_read_count.first : unit.st.weird_read_count.second;
    count += walker->reads.size();
    
    // Store CIGARs
    cigmap[key] = walker->cigmap;

    //debug
    // for (const auto& [walker_name,cm] : cigmap) {
    //   for (const auto& [key, ccount] : cm) {
    // 	std::cerr << "Walker: " << walker_name << " key: " <<
    // 	  key << " count " << ccount << std::endl;
    //   }
    // }
    
  } //end BAM loop

  sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log,
		"...main region reads <case,control> ",
		"<", unit.st.weird_read_count.first, ",",
		unit.st.weird_read_count.second, ">");
  
  // adjust counts and timer
  unit.st.stop("r");

  // get the mate reads, if this is local assembly and has insert-size distro
  GRC mate_regions_for_native;
  if (!region.IsEmpty()) {
    mate_regions_for_native = runMateCollectionLoop(region, unit);
    unit.st.stop("m");
  }
  
  // do the discordant read clustering
  sc.logger.log(sc.opts.verbose > 1, false, 
		"...discordant read clustering");
  
  // tag the reads by discordant status
  svabaReadPtrVector all_discordant_reads;  

  for (auto& [_, walker] : unit.walkers) {
    //walker->RealignDiscordants(unit);
    for (auto& r : walker->reads) {
      SVABA_READ_TRACE(r->Qname(),
        "DISC_COLLECT walker_prefix=" << r->Prefix()
        << " dd=" << r->dd
        << (r->dd > 0 ? " => INTO clustering" : " => SKIPPED (dd<=0)"));
      if (r->dd > 0)
	all_discordant_reads.push_back(r);
    }
  }
  unit.st.dc_read_count = all_discordant_reads.size();

  // do the discordant read clustering across BAMs
  DiscordantClusterMap dmap = DiscordantCluster::clusterReads(all_discordant_reads, 
							      region,
							      sc.header);

	 
  all_discordant_reads.clear();
  unit.st.dc_cluster_count = dmap.size();
  
  // add the discordant clusters to the svabathreadunit for writing later
  for (const auto& [_, dc] : dmap) unit.m_disc.push_back(dc);

  // for dumping all reads (weird BAM and/or discordant BAM)
  if (sc.opts.dump_weird_reads || sc.opts.dump_discordant_reads) {
    for (auto& [_, dc] : dmap) {
      dc.labelReads(); // add the discordantcluster label to the read
    }
    for (const auto& [_, walker] : unit.walkers) {
      unit.all_weird_reads.insert(unit.all_weird_reads.end(),
				  walker->reads.begin(),
				  walker->reads.end());
    }
  }
  
  // --- somatic-safe artifact skip (opt-in: --max-normal-weird-cov N, 0=off) ---
  // A sub-region with a pathological NORMAL weird-read pileup cannot harbor a
  // somatic event (somatic requires a clean normal), so drop its reads from the
  // expensive assembly + error-correction + r2c + scoring path entirely. DP
  // coverage is already recorded (cov) and discordant clusters already formed
  // above, so only wasted germline/artifact assembly work is removed. Keyed on
  // NORMAL (not total) weird coverage so a tumor-only pileup -- which could be
  // real somatic -- is never skipped. This targets the few high-pileup regions
  // that dominate runtime even after --max-cov.
  if (sc.opts.maxNormalWeirdCov > 0) {
    std::vector<svabaBamWalker*> normals;
    for (auto& [key, w] : unit.walkers)
      if (!key.empty() && key[0] == 'n') normals.push_back(w.get());
    if (!normals.empty()) {
      const int thr = sc.opts.maxNormalWeirdCov;
      auto normal_weird_high = [&](int chr, int pos) {
        for (auto* nw : normals)
          if (static_cast<int>(nw->weird_cov.getCoverageAtPosition(chr, pos)) > thr)
            return true;
        return false;
      };
      size_t dropped = 0;
      for (auto& [key, w] : unit.walkers) {
        const size_t before = w->reads.size();
        w->reads.erase(std::remove_if(w->reads.begin(), w->reads.end(),
          [&](const std::shared_ptr<svabaRead>& r) {
            return normal_weird_high(r->ChrID(), r->Position()) ||
                   normal_weird_high(r->ChrID(), r->PositionEnd());
          }), w->reads.end());
        dropped += before - w->reads.size();
      }
      if (dropped)
        sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log,
          "...artifact-skip: dropped ", dropped, " reads in normal-weird-cov>",
          thr, " sub-regions for ", region);
    }
  }

  // do the discordant read clustering
  sc.logger.log(sc.opts.verbose > 1, false, "...error correcting");
  
  // do kmer correction — pooled across all walkers (tumor + normal)
  // so BFC sees the combined k-mer spectrum for better error/signal
  // discrimination. Matches old svaba behavior. Single Train + single
  // ErrorCorrect instead of per-walker, halving the BFC cost.
  //
  // The BFC object lives on the thread unit (unit.pooled_bfc) so its
  // k-mer hash table (1M sub-tables at l_pre=20) persists across
  // regions. On the first Train(), fml_count allocates all 1M tables;
  // on subsequent calls, fml_count_into clears and reuses them via
  // kh_clear (memset of flags), eliminating ~2M malloc/free calls
  // per region — measured at 47% of worker time before this fix.
  if (sc.opts.ecCorrectType == "f") {

    // Lazy-init the per-thread BFC on first use
    if (!unit.pooled_bfc)
      unit.pooled_bfc = std::make_unique<BFC>();

    BFC& bfc = *unit.pooled_bfc;

    // Phase 1: pool all training reads + weird reads.
    // NOTE: cov_demoted reads (dropped from fermi assembly by --max-cov because
    // they sit in a weird-read pileup) ARE included here on purpose. Training is
    // ~linear and cheap; what matters is that the k-mer spectrum + auto-learned k
    // match the no-cap run, so reads ELSEWHERE in the same assembly window are
    // error-corrected identically and clean nearby calls don't vanish when a
    // distant pileup is capped. They're still excluded from the Phase-2
    // correction pool and from fermi below (the expensive, super-linear parts).
    for (auto& [_, walker] : unit.walkers) {
      for (const auto& u : walker->train_reads)
        bfc.AddSequence(u.Seq, "", u.Name);
      for (const auto& r : walker->reads) {
        if (!r->to_assemble && !r->cov_demoted) continue;
        bfc.AddSequence(r->CorrectedSeq(), "", r->UniqueName());
      }
    }

    // Phase 2: train (reuses hash on 2nd+ call), then re-add
    // only correctable reads and run error correction
    bfc.Train();
    bfc.ClearReads();
    for (auto& [_, walker] : unit.walkers) {
      for (const auto& r : walker->reads) {
        if (!r->to_assemble) continue;
        bfc.AddSequence(r->CorrectedSeq(), "", r->UniqueName());
      }
    }
    bfc.ErrorCorrect();

    // Phase 3: drain corrected sequences and distribute back
    std::unordered_map<std::string, std::string> corrected_by_name;
    std::string s, nm;
    while (bfc.GetSequence(s, nm))
      corrected_by_name.emplace(std::move(nm), std::move(s));

    // Clear reads from the BFC (hash stays alive for next region)
    bfc.ClearReads();

    size_t num_reads_corrected = 0;
    for (auto& [_, walker] : unit.walkers) {
      for (auto& r : walker->reads) {
        if (!r->to_assemble) continue;
        auto it = corrected_by_name.find(r->UniqueName());
        if (it != corrected_by_name.end()) {
          SVABA_READ_TRACE(r->Qname(),
            "BFC corrected: changed=" << (r->CorrectedSeq() != it->second ? "YES" : "NO")
            << " orig_len=" << r->CorrectedSeq().size()
            << " corr_len=" << it->second.size());
          r->SetCorrectedSeq(it->second);
          ++num_reads_corrected;
        } else {
          SVABA_READ_TRACE(r->Qname(), "BFC: not in corrected output (lost in hash?)");
        }
      }
    }

    sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log,
		  "...BFC corrected ", SeqLib::AddCommas(num_reads_corrected));

#ifdef SVABA_KMER_RESTRICT
    // Post-correction kmer filter: drop any read whose corrected
    // sequence doesn't contain the target kmer (or its revcomp).
    // Dropped reads get to_assemble=false so they won't enter
    // fermi assembly, r2c alignment, corrected.bam, or scoring.
    size_t kmer_kept = 0, kmer_dropped = 0;
    for (auto& [_, walker] : unit.walkers) {
      for (auto& r : walker->reads) {
        if (!r->to_assemble) continue;
        if (_svaba_kmer_match(r->CorrectedSeq())) {
          ++kmer_kept;
        } else {
          r->to_assemble = false;
          ++kmer_dropped;
        }
      }
    }
    sc.logger.log(true, true,
                  "...KMER_RESTRICT: kept ", kmer_kept,
                  " dropped ", kmer_dropped,
                  " kmer=", SVABA_KMER_RESTRICT);
#endif

    unit.st.stop("k");
  }
  
  // SvABA2.0: realign corrected read sequences to the reference so
  // BreakPoint::splitCoverage's "r2c better than native" gate has an
  // apples-to-apples comparison: same corrected sequence, same
  // svaba-internal BWA-MEM parameters, same scoring on both sides.
  //
  // Performance optimization: in production mode (no --dump-reads), we
  // DEFER this to after the r2c alignment loop and only realign reads
  // that actually hit a contig (HasR2C()). The full-reference BWA call
  // is the single most expensive operation (~39% of wall time) due to
  // cache misses on the ~3 GB FM-index, and most reads don't end up
  // supporting any variant. Reads without r2c hits never enter
  // splitCoverage, so their native alignment is never consulted.
  //
  // In --dump-reads mode we realign ALL reads here (before assembly)
  // so the corrected.bam output has full reference alignments for IGV.
  //
  // Reads that didn't go through correction (to_assemble == false)
  // keep their default sentinel (corrected_native_nm == -1) and the
  // gate falls back to the original BAM record for those.
  if (sc.opts.dump_corrected_reads) {
    for (const auto& [_, walker] : unit.walkers) {
      for (const auto& r : walker->reads) {
        if (!r->to_assemble) continue;

        BamRecordPtrVector aln;
        unit.bwa_aligner->alignSequence(r->CorrectedSeq(),
                                        r->UniqueName(),
                                        aln,
                                        false,
                                        0.6,
                                        SECONDARY_CAP);

        // Alt-contig demotion: if BWA placed the primary on a non-
        // standard chr but a secondary on a standard chr is comparable,
        // swap them so the corrected.bam shows standard-chr placements.
        preferStandardChromosomes(aln, sc.opts.maxMateChrID);

        // Pick the primary (non-supplementary, non-secondary, mapped)
        // record. If no usable record came back, leave the sentinel.
        for (const auto& a : aln) {
          if (!a->MappedFlag())       continue;
          if ( a->SecondaryFlag())    continue;
          if ( a->SupplementaryFlag()) continue;
          int32_t nm = -1;
          a->GetIntTag("NM", nm);
          r->corrected_native_cig = a->GetCigar();
          r->corrected_native_nm  = nm;
          break;
        }

        // Only push non-secondary alignments into the corrected BAM
        // output — secondaries were requested solely for alt-demotion.
        for (auto& a : aln) {
          if (!a->SecondaryFlag())
            unit.all_corrected_reads.push_back(a);
        }
      }
    }
    sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log,
                  "...realigned corrected reads to genome (dump mode, all reads)");
  }
  
  sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log,
		"...running assemblies for region ",
		region); 
  
  // set the contig prefix
  // Include the active assembler tag (fermi / sga) so that contig names
  // carry a record of which engine produced them, e.g.
  //   c_fermi_chr12_18000000_20000000_0
  //   c_sga_chr12_18000000_20000000_0
  string ctg_prefix = svaba::contigWindowPrefix(region, sc.header);
  
  // where to store the AlignedContigs for this region 
  std::unordered_map<std::string, AlignedContig> all_AlignedContigs_this_region;

  // setup the engine and peform assembly
  UnalignedSequenceVector all_unaligned_contigs_this_region;

  // --contigs-from: take this window's contigs and their genome alignments
  // from an earlier run's contigs.bam instead of assembling and aligning.
  // The records were written after alt-demotion, secondary stripping and
  // score tagging, so they are used as they are. The contig sequence is
  // recovered the way AlignedContig does it (first record by position,
  // reverse-complemented back if that record is reverse-aligned), and the
  // contigs are put back in assembler order (the <N> of the name) because
  // the read-to-contig index is built in that order.
  const bool replay_contigs = static_cast<bool>(sc.contig_store);
  std::unordered_map<std::string, BamRecordPtrVector> replay_alignments;
  if (replay_contigs) {
    auto it = sc.contig_store->find(ctg_prefix);
    if (it != sc.contig_store->end()) {
      for (const auto& rec : it->second)
	replay_alignments[rec->Qname()].push_back(rec);
      std::vector<std::pair<long, std::string>> order;
      order.reserve(replay_alignments.size());
      for (const auto& [name, v] : replay_alignments)
	order.emplace_back(std::atol(name.c_str() + name.rfind('_') + 1), name);
      std::sort(order.begin(), order.end());
      for (const auto& [num, name] : order) {
	auto& v = replay_alignments[name];
	std::stable_sort(v.begin(), v.end(),
			 SeqLib::BamRecordSort::ByReadPositionSharedPtr());
	std::string seq = v.front()->Sequence();
	if (v.front()->ReverseFlag())
	  SeqLib::rcomplement(seq);
	all_unaligned_contigs_this_region.push_back(SeqLib::UnalignedSequence(name, seq));
      }
    }
  }

  if (!replay_contigs) {
#ifndef FERMI  
  {
    //    std::cerr << " SGA" << std::endl;
    svabaAssemblerEngine engine(ctg_prefix, sc.opts.sgaErrorRate,
				sc.opts.sgaMinOverlap,
				sc.readlen);

    size_t dbg = 0;
    for (const auto& [_, walker] : unit.walkers) {

      //debug
      // if (region.pos1 == 4287501) {
      // 	for (const auto& r : walker->reads)
      // 	  std::cout << " RSEQ " << r->CorrectedSeq() << std::endl;
      // }
      
      engine.fillReadTable(walker->reads);
      dbg += walker->reads.size();
    }
    
    sc.logger.log(sc.opts.verbose > 1, false, 
		  "...assembling reads with SGA");
    
    // do the actual assembly
    engine.performAssembly(1/*sc.opts.num_assembly_rounds*/);
    
    // retrieve contigs
    all_unaligned_contigs_this_region = engine.getContigs();

    // if (region.pos1 == 4287501) 
    //   std::cerr << " contigs " <<
    // 	all_unaligned_contigs_this_region.size() << std::endl;
  }
#else
    {
      //    std::cerr << "FERMI" << std::endl;      
      // build the reads structure
      size_t n_reads = 0;
      for (const auto& [_, walker] : unit.walkers) {
	for (const auto& r : walker->reads)
	  n_reads += static_cast<size_t>(r->to_assemble);
      }
      fseq1_t *fseq = (fseq1_t*)calloc(n_reads, sizeof(fseq1_t));

      size_t i = 0;
      for (const auto& [_, walker] : unit.walkers) {
	for (const auto& r : walker->reads) {

	  // skip reads that we want to track but not assemble
	  if (!r->to_assemble)
	    continue;
	  
	  const std::string& cseq = r->CorrectedSeq();
	  fseq[i].seq     = strdup(cseq.c_str());
	  fseq[i].l_seq   = cseq.length();

	  // fermi's fml_fltuniq reads qual even when ec_k=-1.
	  // Avoid constructing a std::string just to strdup it —
	  // malloc + memset directly.
	  fseq[i].qual    = (char*)malloc(fseq[i].l_seq + 1);
	  memset(fseq[i].qual, 'I', fseq[i].l_seq);
	  fseq[i].qual[fseq[i].l_seq] = '\0';
	  ++i;
	}
      }

      
      fml_opt_t opt;
      fml_opt_init(&opt);

      // SvABA2.0: loosen fermi-lite defaults for variant-supporting contigs.
      // Rationale (see fermi-lite/misc.c):
      //   - We already hand fermi CorrectedSeq(); a second EC pass with
      //     min_cnt=4 is prone to "correcting" low-VAF alt k-mers back to
      //     reference. Disable EC entirely (ec_k = -1 skips fml_correct).
      //   - fml_assemble clamps min_ensr/min_insr to [min_cnt, max_cnt].
      //     Lowering min_cnt lets tips/branches with 2 supporting reads
      //     survive graph cleaning.
      //   - MAG_F_POPOPEN enables aggressive trimming of "open" tips
      //     (dead-end branches). A heterozygous indel whose alt bubble
      //     is shorter than ~2.5x read length reads exactly like an
      //     open tip and gets trimmed. Clear the flag.
      //   - fml_opt_adjust sets min_elen = 2.5 * avg_read_len (~375bp for
      //     150bp reads). We can't override that through fml_assemble
      //     because it re-runs adjust internally, but disabling POPOPEN
      //     and lowering min_cnt already do most of the work.
      opt.ec_k            = -1;                  // skip fermi's EC (svaba pre-corrects)
      opt.min_cnt         = 2;                   // tolerate rare k-mers
      opt.max_cnt         = 8;                   // keep headroom for high-cov regions
      opt.mag_opt.flag   &= ~MAG_F_POPOPEN;      // don't aggressively trim variant tips
      // optional, very aggressive: opt.mag_opt.flag |= MAG_F_AGGRESSIVE is the
      // OPPOSITE of what we want (it POPS variant bubbles). Leave it cleared.
      
      sc.logger.log(sc.opts.verbose > 1, false, 
		  "...assembling reads with Fermi-lite");
    
      
      // 3) Run the assembler
      int n_utgs = 0;
      fml_utg_t *utgs = nullptr;
      if (n_reads > 0)
	utgs = fml_assemble(&opt,n_reads,fseq,&n_utgs);
      
      // 4) Copy out contig names/sequences into a C++ vector
      all_unaligned_contigs_this_region.reserve(n_utgs);
      for (int i = 0; i < n_utgs; i++) {
	std::string name = ctg_prefix + "_" + std::to_string(i+1) + "C";
	std::string seq = utgs[i].seq;
	SeqLib::UnalignedSequence us(name, seq);
	all_unaligned_contigs_this_region.push_back(std::move(us));
      }

      // 5) Clean up
      fml_utg_destroy(n_utgs, utgs);
      for (int i = 0; i < n_reads; i++) {
        free(fseq[i].seq);
        free(fseq[i].qual);
      }
      free(fseq);
      
    }
#endif
  } // !replay_contigs
    
  unit.st.contig_count = all_unaligned_contigs_this_region.size();
  
  sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log, "...assembled ",
		all_unaligned_contigs_this_region.size(),
		" contigs for ",
		ctg_prefix);
  
  /////////
  // SETUP FOR LOCAL ALIGNMENT
  // get the reference sequence of the local region
  /*  string lregion;
  try {
    lregion = unit.ref_genome->QueryRegion(sc.header.IDtoName(region.chr), region.pos1, region.pos2);
  } catch (...) {
    std::cerr << " Caught exception for lregion with reg " << region.ToString(sc.header);
    lregion = "";
  }
  
  // make a BWA index from the locally retrieved sequence
  UnalignedSequenceVector local_usv = {{"local", lregion, string()}};
  BWAIndexPtr local_bwa_index = std::make_shared<BWAIndex>();
  local_bwa_index->ConstructIndex(local_usv);
  BWAAligner local_bwa_aligner(local_bwa_index);
  */
  //////////////
  
  // loop and process unaligned contigs
  //vector<AlignedContig> alc; // where to put the contigs
  BamRecordPtrVector all_aligned_contigs_this_region; // contig-to-genome alignments
  // Contigs that are kept: long enough AND with at least one genome alignment,
  // i.e. exactly the contigs written to contigs.bam. Only these go into the
  // read-to-contig index below (2.7.0). Before, every assembled contig did,
  // including ones svaba never builds a breakpoint from; reads are credited by
  // comparing their contig alignment with their reference alignment, not with
  // other contigs, so those extra contigs did no work -- and leaving them out
  // makes contigs.bam a complete record of the assembly (--contigs-from).
  UnalignedSequenceVector kept_contigs;
  size_t count_contigs_of_size = 0;
  for (auto& i : all_unaligned_contigs_this_region) {
    
    // if too short, skip
    if ((int)i.Seq.length() < (sc.readlen * 1.2)) {
      SVABA_TRACE(i.Name, "TP1 SKIP contig too short: len=" << i.Seq.length()
                  << " threshold=" << (int)(sc.readlen * 1.2));
      continue;
    }
    
    ++count_contigs_of_size;
    
    //// LOCAL REALIGNMENT
    // align to the local region
    /*
      BamRecordVector local_ct_alignments;
      local_bwa_aligner.alignSequence(i.Seq,
      i.Name,
      local_ct_alignments,
      false,
      SECONDARY_FRAC,
      SECONDARY_CAP);
      
      // check if it has a non-local alignment
      bool valid_sv = true;
      for (auto& aa : local_ct_alignments) {
      if (aa.NumClip() < MIN_CLIP_FOR_LOCAL) 
      valid_sv = false; // has a non-clipped local alignment. can't be SV. Indel only
      }*/
    
    // do the main realignment of unaligned contigs to the reference genome
    BamRecordPtrVector human_alignments;
    if (replay_contigs)
      human_alignments = replay_alignments[i.Name];
    else
    unit.bwa_aligner->alignSequence(i.Seq, i.Name,
				    human_alignments,
				    false, SECONDARY_FRAC,
				    SECONDARY_CAP);

    SVABA_TRACE(i.Name, "TP2 BWA aligned: " << human_alignments.size()
                << " alignments, contig_len=" << i.Seq.length());

    // Alt-contig demotion: if BWA placed a fragment on a non-standard
    // chromosome (alt/decoy) but a secondary on a standard chromosome
    // has a comparable score, swap them so the standard placement wins.
    // This prevents real breakpoints from being lost when one fragment
    // of a split-mapped contig lands on e.g. chr11_JH159136v1_alt
    // instead of chr11 proper.
    size_t n_demoted = replay_contigs ? 0 :
      preferStandardChromosomes(human_alignments, sc.opts.maxMateChrID);
    SVABA_TRACE_IF(n_demoted > 0, i.Name,
                   "TP2b alt-demotion: swapped " << n_demoted
                   << " fragment(s) from non-standard to standard chr");

    // fragments whose long-range placement has a near-equal local alternative
    // (needs the secondaries; pointers stay valid, the records are shared_ptrs)
    const std::vector<const SeqLib::BamRecord*> local_competitor =
      replay_contigs ? std::vector<const SeqLib::BamRecord*>()
                     : fragmentsWithLocalCompetitor(human_alignments);

    // Strip secondaries — they were only needed for alt-demotion above.
    // AlignedContig's constructor assumes non-secondaries come first;
    // a stray secondary before the first primary/supp causes a throw.
    human_alignments.erase(
      std::remove_if(human_alignments.begin(), human_alignments.end(),
                     [](const BamRecordPtr& r) {
                       return r && r->SecondaryFlag();
                     }),
      human_alignments.end());

    // no genome alignment at all: nothing is written to contigs.bam and no
    // breakpoint can come from it, so the contig is dropped here
    if (human_alignments.empty()) {
      SVABA_TRACE(i.Name, "TP2c SKIP contig has no genome alignment");
      continue;
    }
    kept_contigs.push_back(i);

    // provide a svaba-specific continuous "alignment score"
    for (auto& ba : human_alignments) {
      if (replay_contigs) break;   // already tagged in the earlier run
      if (!ba) continue;
      if (!ba->MappedFlag()) continue;
      auto s = svaba::scoreContigAlignment(*ba);
      if (std::find(local_competitor.begin(), local_competitor.end(), ba.get())
          != local_competitor.end()) {
        s.confidence = 0.0;
        s.reason = "local_competitor";
        SVABA_TRACE(i.Name, "TP4b local competitor: fragment chr" << ba->ChrID()
                    << ":" << ba->Position() << " confidence -> 0");
      }
      svaba::tagContigAlignment(*ba, s);
    }

    // sort the alignments by position
    std::sort(human_alignments.begin(),
	      human_alignments.end(),
	      SeqLib::BamRecordSort::ByReadPositionSharedPtr());
    
    // store all contig alignment
    all_aligned_contigs_this_region.insert(all_aligned_contigs_this_region.end(),
					   human_alignments.begin(),
					   human_alignments.end());
    
    // add contig alignments to svabaThreadUnit for writing later
    unit.master_contigs.insert(unit.master_contigs.end(),
			       human_alignments.begin(),
			       human_alignments.end());
    
    // make the AlignedContig object for this contig
    AlignedContig ac(human_alignments, region, &sc, unit.ref_genome.get());

    SVABA_TRACE(ac.getContigName(), "TP5 AlignedContig: frags=" << ac.getFragCount()
                << " global_bp=" << (ac.hasGlobalBP() ? "YES" : "NO")
                << " local_breaks=" << ac.getLocalBreakCount()
                << " hasVariant=" << (ac.hasVariant() ? "YES" : "NO"));

    // add this
    all_AlignedContigs_this_region.insert_or_assign(ac.getContigName(), std::move(ac));
  }
  unit.st.aligned_contig_count = all_aligned_contigs_this_region.size(); 

  sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log, "...contigs that meet size criteria: ",
		count_contigs_of_size);

  // if (region.pos1 == 4287501) {
  //   std::cerr <<" ALIGNED CONTIGS " << 
  //     all_aligned_contigs_this_region.size() << std::endl;
  //   for (const auto& r : all_unaligned_contigs_this_region)
  //     std::cout << "PASSED CONTIG " << r.Name << "\t" <<
  // 	r.Seq << std::endl;
  // }
	
  // didnt get any contigs that made it all the way through
  if (!all_AlignedContigs_this_region.size()) {
    unit.flush();
    return true;
  }

  // SvABA2.0 v5: distant-read recovery (see computeDistantRegions). For a
  // multi-fragment contig (large-SV candidate) whose distant breakend was NOT
  // already walked by the discordant mate-lookup, fetch that region's reads for
  // EVERY sample and append them to walker->reads BEFORE the r2c loop below.
  // The r2c loop, the deferred native realignment (keyed on HasR2C), and
  // splitCoverage then count them automatically — so the normal/blood support
  // at the distant end is finally seen and the call isn't spuriously somatic.
  // Fetched with coverage on, so the distant breakend's depth (DP) is also
  // populated (feeds BreakPoint::addCovs). `distant_regions_collected` is kept
  // for the native-realignment local index further down.
  SeqLib::GRC distant_regions_collected =
      computeDistantRegions(region, all_AlignedContigs_this_region,
                            mate_regions_for_native, sc);
  if (distant_regions_collected.size()) {
    sc.logger.log(sc.opts.verbose > 1, sc.opts.verbose_log,
                  "...recovering reads from ", distant_regions_collected.size(),
                  " distant contig-alignment region(s) for r2c");
    for (auto& [key, walker] : unit.walkers) {
      walker->m_limit = sc.opts.mate_region_lookup_limit;
      if (!walker->SetRegions(distant_regions_collected)) {
        walker->m_limit = sc.opts.weird_read_limit;
        continue;
      }
      walker->get_coverage     = true;   // populate cov at the distant end → fixes DP there
      walker->get_mate_regions = false;  // no recursion into further mate lookups
      walker->readBam(unit);             // appends to walker->reads
      walker->m_limit          = sc.opts.weird_read_limit;
      walker->get_mate_regions = true;
    }
  }

  // Make a BWA mapper of the contigs themselves
  BWAIndexPtr contig_bwa_index = std::make_shared<BWAIndex>();
  contig_bwa_index->ConstructIndex(kept_contigs);
  BWAAligner contig_bwa_aligner(contig_bwa_index);
  
  sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log, "...aligning reads to contigs");

  // align the reads to the contigs
  BamRecordPtrVector all_read2contigs;
  size_t seen = 0;
  size_t n_ref_match_skipped = 0;

  for (auto& [_, walker] : unit.walkers) {
    for (auto& i : walker->reads) {
      ++seen;
      if (seen % 1000 == 0)
	sc.logger.log(sc.opts.verbose > 4, sc.opts.verbose_log, "- r2c ", SeqLib::AddCommas(seen));

      // get the sequence
      const std::string& seq = i->CorrectedSeq();

      // Fast pre-filter: if the BFC-corrected sequence is an exact
      // substring of the local reference, this read is a perfect
      // reference match and cannot support any variant. Skip the
      // expensive BWA-MEM r2c alignment entirely. This catches the
      // common case where high-NM reads (salvaged via the NM/len >
      // 0.02 path) had their sequencing errors corrected by BFC and
      // now match the reference perfectly. All reads align to the
      // forward strand so no RC check is needed.
      // memmem, not std::string::find: same exact-substring answer, but
      // libstdc++'s find is a memchr + memcmp scan that restarts at every
      // occurrence of the read's first base; it was ~10% of worker CPU.
      if (!seq.empty() &&
          memmem(lregion.data(), lregion.size(), seq.data(), seq.size()) != nullptr) {
        SVABA_READ_TRACE(i->Qname(), "R2C SKIP: perfect ref match after BFC (seq_len=" << seq.size() << ")");
        ++n_ref_match_skipped;
        continue;
      }

      // do the read to contig alignment for a single read
      BamRecordPtrVector read2contigs;
      contig_bwa_aligner.alignSequence(seq,
				       i->Qname(),
				       read2contigs,
				       false,
				       0.60,
				       1000);

      // make sure we have only one alignment per contig.
      // Use a small vector + linear scan instead of unordered_set —
      // typical read hits 1-3 contigs, so hashing overhead dominates.
      // Store ChrID (int) instead of contig name strings.
      std::vector<int> seen_chrids;
      seen_chrids.reserve(4);

      // check which ones pass
      auto keep = [&](const BamRecordPtr& r) {
	int thisas = 0;
	r->GetIntTag("AS", thisas);

	// Inline match-base count from CIGAR to avoid GetCigar()
	// vector allocation inside NumMatchBases().
	uint32_t match_bases = 0;
	const uint32_t* cig_raw = bam_get_cigar(r->raw());
	for (uint32_t ci = 0; ci < r->raw()->core.n_cigar; ++ci) {
	  if (bam_cigar_op(cig_raw[ci]) == BAM_CMATCH)
	    match_bases += bam_cigar_oplen(cig_raw[ci]);
	}
	if ((double)match_bases * 0.5 > thisas)
	  return false;

	int chrid = r->ChrID();
	for (int id : seen_chrids)
	  if (id == chrid) return false;

	seen_chrids.push_back(chrid);
	return true;
      };
	
      read2contigs.erase(
			 std::remove_if(read2contigs.begin(), read2contigs.end(),
					[&](const BamRecordPtr& r) { return !keep(r); }),
			 read2contigs.end());

      if (read2contigs.empty()) {
        SVABA_READ_TRACE(i->Qname(), "R2C: no contig hits (0 alignments passed filters)");
      } else {
        for (const auto& rc : read2contigs) {
          int as = 0; rc->GetIntTag("AS", as);
          SVABA_READ_TRACE(i->Qname(), "R2C HIT: contig="
            << kept_contigs[rc->ChrID()].Name
            << " AS=" << as
            << " rc=" << rc->ReverseFlag()
            << " CIGAR=" << rc->CigarString());
        }
      }

      // SvABA2.0: boundary-aware comma-append helper (matches the
      // dedupe semantics used for the bi:Z tag at BP finalization).
      // `need_read_tags` is declared at function scope above and
      // gates both this block (bz:Z) and the BP-finalization block
      // (bi:Z) further down.
      auto append_unique = [](std::string& cur, const std::string& id) {
	if (id.empty()) return false;
	if (cur.empty()) { cur = id; return true; }
	size_t pos = 0;
	while ((pos = cur.find(id, pos)) != std::string::npos) {
	  const bool left_ok  = (pos == 0) || cur[pos-1] == ',';
	  const bool right_ok = (pos + id.size() == cur.size()) ||
	                         cur[pos + id.size()] == ',';
	  if (left_ok && right_ok) return false;
	  pos += id.size();
	}
	cur += "," + id;
	return true;
      };

      // annotate the original read
      for (auto& r : read2contigs) {
	all_read2contigs.push_back(r); // add to total
	r2c this_r2c; // alignment of this read to this contig
	if (r->ReverseFlag())
	  this_r2c.rc = true;

	this_r2c.AddAlignment(r); // doesn't copy any memory
	const std::string& contig_name = kept_contigs[r->ChrID()].Name;
	i->AddR2C(contig_name, this_r2c);

	// SvABA2.0: stamp the bz:Z aux tag on the svabaRead pointer
	// (covers the weird/discordant BAMs, pointer-identity path) and
	// register for later stamping onto the corrected BAM via the
	// qname-keyed map. bz:Z is the "aligned to this contig"
	// superset; bi:Z (set later at BP finalization) is the
	// "supports a variant on this contig" subset.
	//
	// Gated on need_read_tags — the tags and the per-read map are
	// consumed only by the dump-reads BAM writers. Skipping this
	// under the default (--dump-reads off) is measurable on
	// high-coverage contigs; with --dump-reads on, nothing changes.
	if (need_read_tags) {
	  std::string cur;
	  i->GetZTag("bz", cur);
	  if (append_unique(cur, contig_name)) {
	    i->RemoveTag("bz");
	    i->AddZTag("bz", cur);
	  }
	  std::string& entry = unit.all_cnames_by_name[i->UniqueName()];
	  append_unique(entry, contig_name);
	}

	// if (region.pos1 == 4287501) {
	//   std::cout << "R2C " << r->Qname() << " - " <<
	//     r->Sequence() << " contig " << r->ChrName(sc.header) <<
	//     std::endl;
	// }

	// add the read to the right contig
	auto it = all_AlignedContigs_this_region.find(contig_name);
	if (it != all_AlignedContigs_this_region.end()) {
	  it->second.AddAlignedRead(i); // we are adding the svabaBamRead!! not the cread
	}
      } // read2contig alignment loop (per read)
    } // short read realignment loop (all reads)  
  } // short read realignment loop (all bam walkers)
  
  sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log,
		"...done aligning reads to contigs for ",
		SeqLib::AddCommas(all_read2contigs.size()),
		" r2c hits from ", SeqLib::AddCommas(seen), " reads (",
		SeqLib::AddCommas(n_ref_match_skipped),
		" skipped as perfect ref matches). Processing variants");


  // Deferred native realignment (production mode only): now that r2c is
  // done, realign only the reads that actually hit a contig. This avoids
  // the expensive full-reference BWA call for reads that will never enter
  // splitCoverage. In --dump-reads mode this was already done above for
  // ALL reads (before assembly).
  //
  // Additional optimization: when --always-realign-corrected is NOT set
  // (default), reads whose corrected sequence matches the original BAM
  // sequence skip BWA entirely — the input BAM's CIGAR/NM is directly
  // comparable because svaba uses the same BWA-MEM scoring internally.
  // Only reads that BFC actually modified (or that quality trimming
  // shortened) need re-alignment. The sentinel corrected_native_nm == -1
  // signals splitCoverage to fall back to the original BAM record, which
  // is exactly what we want for unchanged reads.
  if (!sc.opts.dump_corrected_reads) {
    // Build a local-reference BWA index for native realignment of
    // BFC-modified reads. The full genome FM-index is ~3 GB and every
    // bwt_sa/bwt_occ call hits main memory (~L3 miss). A local index
    // covering just this region's reference + all mate regions fits
    // in L1/L2 cache, making every BWA operation 10-50× cheaper per call.
    //
    // Pad each region by readlen on each side so reads near the
    // boundaries still find their full native alignment.
    // --always-realign-corrected forces the full genome index for
    // all reads (for non-BWA-aligned input BAMs).
    const int pad = std::max(sc.readlen, 200);

    // Collect reference sequences for the main region + all mate regions.
    // Each region becomes a separate "chromosome" in the local index so
    // reads from any source region can map back to their origin.
    UnalignedSequenceVector local_usv;
    bool local_build_ok = false;

    if (!sc.opts.alwaysRealignCorrected) {
      // Main region
      {
        const int32_t local_start = std::max(0, region.pos1 - pad);
        const int32_t local_end   = region.pos2 + pad;
        try {
          std::string seq = unit.ref_genome->QueryRegion(
              sc.header.IDtoName(region.chr), local_start, local_end);
          if (!seq.empty()) {
            // Name encodes chr:start-end so alignment coords can be
            // interpreted if needed, but for NM/CIGAR purposes we
            // only care about the edit distance, not the absolute
            // position on the genome.
            local_usv.push_back({
              sc.header.IDtoName(region.chr) + ":" +
                std::to_string(local_start) + "-" +
                std::to_string(local_end),
              std::move(seq), std::string()
            });
          }
        } catch (...) { /* skip this region */ }
      }

      // Mate regions — reads from here are in the walkers too and
      // need their own reference to align against.
      for (size_t i = 0; i < mate_regions_for_native.size(); ++i) {
        const auto& mr = mate_regions_for_native[i];
        const int32_t mr_start = std::max(0, mr.pos1 - pad);
        const int32_t mr_end   = mr.pos2 + pad;
        try {
          std::string seq = unit.ref_genome->QueryRegion(
              sc.header.IDtoName(mr.chr), mr_start, mr_end);
          if (!seq.empty()) {
            local_usv.push_back({
              sc.header.IDtoName(mr.chr) + ":" +
                std::to_string(mr_start) + "-" +
                std::to_string(mr_end),
              std::move(seq), std::string()
            });
          }
        } catch (...) { /* skip this mate region */ }
      }

      // v5: distant contig-alignment regions recovered above — their reads are
      // in the walkers now, so the local native index must cover them too, or a
      // distant read's native alignment would be missing (falling back to the
      // original BAM record, which is usually right but not guaranteed if BFC/
      // trimming changed the seq).
      for (size_t i = 0; i < distant_regions_collected.size(); ++i) {
        const auto& dr = distant_regions_collected[i];
        const int32_t dr_start = std::max(0, dr.pos1 - pad);
        const int32_t dr_end   = dr.pos2 + pad;
        try {
          std::string seq = unit.ref_genome->QueryRegion(
              sc.header.IDtoName(dr.chr), dr_start, dr_end);
          if (!seq.empty()) {
            local_usv.push_back({
              sc.header.IDtoName(dr.chr) + ":" +
                std::to_string(dr_start) + "-" +
                std::to_string(dr_end),
              std::move(seq), std::string()
            });
          }
        } catch (...) { /* skip this distant region */ }
      }
    }

    // Build the local index. If it fails (e.g. empty ref), fall back
    // to the full genome aligner.
    BWAIndexPtr local_native_idx;
    std::unique_ptr<BWAAligner> local_native_aligner;
    if (!local_usv.empty()) {
      try {
        local_native_idx = std::make_shared<BWAIndex>();
        local_native_idx->ConstructIndex(local_usv);
        local_native_aligner = std::make_unique<BWAAligner>(local_native_idx);
        local_build_ok = true;
      } catch (...) {
        local_native_aligner.reset();
      }
    }

    // Choose which aligner to use: local (fast, cache-friendly) or
    // full genome (--always-realign-corrected, or local index failed).
    BWAAligner* native_aligner =
        local_native_aligner ? local_native_aligner.get()
                             : unit.bwa_aligner.get();

    size_t n_realigned = 0;
    size_t n_reused    = 0;
    size_t n_skipped   = 0;
    for (const auto& [_, walker] : unit.walkers) {
      for (const auto& r : walker->reads) {
        if (!r->to_assemble) continue;
        if (!r->HasR2C()) { ++n_skipped; continue; }

        // If --always-realign-corrected is NOT set and the corrected
        // sequence is identical to the original BAM sequence, the input
        // BAM's CIGAR/NM is already a valid native alignment (assuming
        // BWA was used for the input). Leave the sentinel
        // (corrected_native_nm == -1) so splitCoverage falls back to
        // GetCigar()/GetIntTag("NM",...) on the original BAM record.
        // CorrectedSeqChanged() compares against the BAM's 4-bit
        // encoding without allocating a Sequence() string.
        if (!sc.opts.alwaysRealignCorrected &&
            !r->CorrectedSeqChanged()) {
          SVABA_READ_TRACE(r->Qname(),
            "NATIVE_REALIGN: reusing BAM CIGAR (seq unchanged by BFC)");
          ++n_reused;
          continue;
        }

        BamRecordPtrVector aln;
        native_aligner->alignSequence(r->CorrectedSeq(),
                                      r->UniqueName(),
                                      aln,
                                      false,
                                      0.6,
                                      0);

        bool found_native = false;
        for (const auto& a : aln) {
          if (!a->MappedFlag())       continue;
          if ( a->SecondaryFlag())    continue;
          if ( a->SupplementaryFlag()) continue;
          int32_t nm = -1;
          a->GetIntTag("NM", nm);
          r->corrected_native_cig = a->GetCigar();
          r->corrected_native_nm  = nm;
          SVABA_READ_TRACE(r->Qname(),
            "NATIVE_REALIGN: corrected seq realigned to ref"
            << " NM=" << nm
            << " CIGAR=" << a->CigarString());
          found_native = true;
          break;
        }
        if (!found_native) {
          SVABA_READ_TRACE(r->Qname(),
            "NATIVE_REALIGN: no mapped primary alignment (unmapped after correction?)");
        }
        ++n_realigned;
      }
    }
    sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log,
                  "...native realignment: ", SeqLib::AddCommas(n_realigned),
                  " re-aligned",
                  (local_build_ok
                    ? std::string(" (local ref, ") + std::to_string(local_usv.size()) + " seqs)"
                    : std::string(" (full genome)")),
                  ", ", SeqLib::AddCommas(n_reused),
                  " reused BAM, ", SeqLib::AddCommas(n_skipped),
                  " no r2c hit");
  }

  // BPS need a repeat filter
  // BPS can have addDiscordantFilter(dmap) applied directly

  // Get contig coverage, discordant matching to contigs, etc
  for (auto& [_, a] : all_AlignedContigs_this_region) {

    // right now all break points are stored in an AlignedContig
    // this routine calls all internally stored BreakPoint and
    // checks split read coverage, since all read2contig alignments
    // for this AlignedContig are stored in this AlignedContig
    a.splitCoverage();
    
    // now that we have all the break support,
    // check that the complex breaks are OK
    //a.refilterComplex();
    
    // add to the final structure
    //alc.push_back(std::move(a));
  }
  
  // if (region.pos1 == 4287501) {
  //   for (const auto& [_, bbb] : all_AlignedContigs_this_region) {
  //     std::cout << " ALC " << bbb.printToAlignmentsFile(sc.header) << std::endl;
  //   }
  // }
  
  unit.st.stop("as");

  // get the breakpoints
  BreakPointPtrVector bp_glob;
  for (auto& [_, i] : all_AlignedContigs_this_region) {
    BreakPointPtrVector tmp_allbreaks = i.getAllBreakPoints();
    bp_glob.insert(bp_glob.end(),
		   tmp_allbreaks.begin(),
		   tmp_allbreaks.end());
    //debig
    for (const auto& bp : bp_glob)
      assert(bp);
  }

  // set each interal BreakEnd as to whether it overlaps with the
  // "local" assembly window
  for (auto& i : bp_glob)
    i->setLocal(region);

  // add discordant reads (before the MEI grouping, which uses them)
  for (auto& i : bp_glob) {
    i->CombineWithDiscordantClusterMap(dmap);
  }

  // SvABA v8: group mobile-element junction rows into insertion events. Rows
  // whose anchor (insertion-site) breakends lie within kMeiSiteSlop bp of each
  // other are one insertion (its 5' and 3' junctions straddle a target-site
  // duplication of ~5-30 bp, plus any fully assembled row). Deterministic id
  // from the left-most anchor position. Off entirely with --no-mei.
  if (sc.me_index) {
    constexpr int kMeiSiteSlop = 60;
    // A junction whose "element" sequence is also right next to the anchor in
    // the reference is an ordinary SV inside a reference repeat (e.g. a
    // deletion ending in an L1 whose element-side fragment BWA happened to
    // place on another copy), not an insertion. Test: >= 80% of the element
    // segment's 25-mers (period > 6) occur within +-3 kb of the anchor, either
    // strand. An inserted young element near an older reference copy of its
    // family shares far fewer (~5-10% divergence leaves < 30% of 25-mers).
    {
      constexpr int kWin = 3000, kK = 25;
      auto lowc = [](std::string_view s) {
        for (int p = 1; p <= 6; ++p) {
          bool per = true;
          for (size_t j = 0; j + p < s.size(); ++j) if (s[j] != s[j + p]) { per = false; break; }
          if (per) return true;
        }
        return false;
      };
      for (auto& i : bp_glob) {
        if (i->me_side != 1 && i->me_side != 2) continue;
        if (i->me_seq.size() < static_cast<size_t>(kK) + 5) continue;
        const auto& a = i->meAnchor().gr;
        std::string win;
        try {
          win = unit.ref_genome->QueryRegion(sc.header.IDtoName(a.chr),
                                             std::max(0, a.pos1 - kWin), a.pos1 + kWin);
        } catch (const std::exception&) { continue; }
        for (auto& c : win) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        std::string rwin = win; SeqLib::rcomplement(rwin);
        std::unordered_set<std::string_view> ks;
        for (const std::string* w : {&win, &rwin})
          for (size_t j = 0; j + kK <= w->size(); ++j) ks.insert(std::string_view(*w).substr(j, kK));
        std::string q = i->me_seq;
        for (auto& c : q) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        int n = 0, hit = 0;
        for (size_t j = 0; j + kK <= q.size(); ++j) {
          const std::string_view k = std::string_view(q).substr(j, kK);
          if (lowc(k)) continue;
          ++n;
          hit += ks.count(k) > 0;
        }
        if (n >= 5 && hit >= 0.8 * n) { i->me_side = 0; i->me_info.clear(); i->me_tentative = false; }
      }
    }

    // Discordant pairs whose mates map confidently (mean MAPQ >= 30) at the
    // element-side placement mean that placement is a real locus: an ordinary
    // SV whose partner is a reference repeat copy. An inserted element's mates
    // scatter over the genome's copies at MAPQ ~0 (and are usually never looked
    // up: mean MAPQ -1). Measured: HG008 PASS MEI rows <= 16, MEI-sim SVA 25
    // (few young SVA copies); sim SVs into reference L1s 7 / 23 / 37. 30 keeps
    // every real insertion seen so far and catches only the clearest SV.
    constexpr int kMeDiscMapq = 30;
    for (auto& i : bp_glob) {
      if (i->me_side != 1 && i->me_side != 2) continue;
      if (i->dc.tcount + i->dc.ncount <= 0) continue;
      const GenomicRegion& e = (i->me_side == 1 ? i->b1 : i->b2).gr;
      GenomicRegion r1 = i->dc.m_reg1, r2 = i->dc.m_reg2;
      r1.Pad(100); r2.Pad(100);
      const bool in1 = r1.GetOverlap(e) > 0, in2 = r2.GetOverlap(e) > 0;
      if (in1 == in2) continue;   // ambiguous (both regions near the element side)
      if ((in1 ? i->dc.mapq1 : i->dc.mapq2) >= kMeDiscMapq) {
        i->me_side = 0; i->me_info.clear(); i->me_tentative = false;
      }
    }

    // tentative element junctions (element side confidently placed) survive
    // only next to an unambiguous one; otherwise they are ordinary SVs that
    // break inside a reference repeat copy
    std::vector<const BreakPoint*> firm;
    for (auto& i : bp_glob) if (i->me_side && !i->me_tentative) firm.push_back(i.get());
    for (auto& i : bp_glob) {
      if (!i->me_side || !i->me_tentative) continue;
      const auto& a = i->meAnchor().gr;
      bool keep = false;
      for (const auto* f : firm) {
        const auto& g = f->meAnchor().gr;
        if (g.chr == a.chr && std::abs(g.pos1 - a.pos1) <= kMeiSiteSlop) { keep = true; break; }
      }
      if (keep) i->me_tentative = false;
      else { i->me_side = 0; i->me_info.clear(); }
    }
    std::vector<BreakPoint*> me;
    for (auto& i : bp_glob) if (i->me_side) me.push_back(i.get());
    std::sort(me.begin(), me.end(), [](const BreakPoint* a, const BreakPoint* b) {
      const auto& x = a->meAnchor().gr; const auto& y = b->meAnchor().gr;
      return std::tie(x.chr, x.pos1, a->cname, a->me_info) < std::tie(y.chr, y.pos1, b->cname, b->me_info);
    });
    std::string ev;
    int last_chr = -1, last_pos = 0;
    for (auto* b : me) {
      const auto& g = b->meAnchor().gr;
      if (g.chr != last_chr || g.pos1 - last_pos > kMeiSiteSlop)
        ev = "mei_" + sc.header.IDtoName(g.chr) + "_" + std::to_string(g.pos1 + 1);
      b->me_event = ev;
      last_chr = g.chr; last_pos = g.pos1;
    }

    // 3' transductions: the insert carries unique DNA from downstream of a
    // source element, so that junction aligns uniquely (both ends MAPQ 60)
    // and looks like a translocation to the source. A distant-partner row
    // joins an insertion when
    //  (a) one breakend sits at an element junction's site (partnered: the
    //      5' junction is element, the 3' junction is source flank + poly-A), or
    //  (b) two such rows share a site (opposite strands, a TSD apart) and their
    //      partners lie within kTdSrcSlop of each other with opposite strands,
    //      one of them with a poly-A insert (orphan: no element sequence left).
    // The site is the breakend pair that overlaps by a TSD (P+ - P- in
    // [-10, 60]); the source pair spans the transduced segment.
    constexpr int kTdMinDist = 5000, kTdSrcSlop = 5000, kTdMinPolyA = 8;
    auto td_candidate = [&](const BreakPoint* b) {
      if (b->me_side || !b->me_event.empty()) return false;
      if (b->svtype != SVType::ASSMB && b->svtype != SVType::ASDIS &&
          b->svtype != SVType::TSI_LOCAL && b->svtype != SVType::TSI_GLOBAL) return false;
      if (b->b1.gr.chr < 0 || b->b2.gr.chr < 0) return false;
      // transduced DNA is unique, so the source end is placed too (the pair
      // test in (b) and the site test in (a) tighten this)
      if (std::max(b->b1.mapq, b->b2.mapq) < 30 || std::min(b->b1.mapq, b->b2.mapq) < 1) return false;
      return b->b1.gr.chr != b->b2.gr.chr || std::abs(b->b1.gr.pos1 - b->b2.gr.pos1) >= kTdMinDist;
    };
    auto ins_polya = [](const BreakPoint* b) {
      return std::max(svaba::MobileElementIndex::polyARunAtEnd(b->insertion, true),
                      svaba::MobileElementIndex::polyARunAtEnd(b->insertion, false));
    };
    auto src_name = [&](const BreakEnd& s) {
      return sc.header.IDtoName(s.gr.chr) + "_" + std::to_string(s.gr.pos1 + 1);
    };
    // A partnered transduction's source end lies just downstream of the source
    // L1's 3' end: scan +-15 kb of reference around it for an L1 3' end (hit
    // ending within 30 bp of the consensus end) whose sense direction points
    // at the source end. Same test tovcf uses to size the transduction.
    auto l1_3prime_upstream = [&](const BreakEnd& s) {
      constexpr int kWin = 15000, kStep = 150, kQ = 300;
      const int p = s.gr.pos1, lo = std::max(0, p - kWin);
      std::string seq;
      try {
        seq = unit.ref_genome->QueryRegion(sc.header.IDtoName(s.gr.chr), lo, p + kWin);
      } catch (const std::exception&) { return false; }
      for (auto& c : seq) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
      const auto& ix = *sc.me_index;
      for (int off = 0; off + kQ <= static_cast<int>(seq.size()); off += kStep) {
        const auto h = ix.query(std::string_view(seq).substr(off, kQ));
        if (!h.ok() || ix.family(h.elem) != "L1") continue;
        if (h.c_end < ix.length(h.elem) - 30) continue;   // not the element's 3' end
        const int end3 = h.rev ? lo + off + h.q_start : lo + off + h.q_end - 1;
        const int len = h.rev ? end3 - p : p - end3;      // source end downstream
        if (len > 0 && len <= kWin) return true;
      }
      return false;
    };
    // (a) partnered: attach to an existing element event at the same site. A
    // confidently placed distant row at an element site whose partner is NOT
    // downstream of a reference L1 is the real junction of an ordinary SV; the
    // element rows there are that SV's partner seen through a repeat copy, so
    // the event is dissolved (unless a genuine transduction also joined it).
    std::unordered_set<std::string> sv_sites, td_events;
    for (auto& i : bp_glob) {
      BreakPoint* b = i.get();
      if (!td_candidate(b) || std::min(b->b1.mapq, b->b2.mapq) < 30) continue;
      for (int side = 1; side <= 2 && b->me_event.empty(); ++side) {
        const auto& g = (side == 1 ? b->b1 : b->b2).gr;
        for (const auto* m : me) {
          const auto& a = m->meAnchor().gr;
          if (a.chr == g.chr && std::abs(a.pos1 - g.pos1) <= kMeiSiteSlop) {
            const BreakEnd& src = side == 1 ? b->b2 : b->b1;
            if (l1_3prime_upstream(src)) {
              b->setTransduction(3 - side, src_name(src), 0, ins_polya(b));
              b->me_event = m->me_event;
              td_events.insert(m->me_event);
            } else {
              sv_sites.insert(m->me_event);
            }
            break;
          }
        }
      }
    }
    if (!sv_sites.empty()) {
      // ... except where a junction carries a poly-A tail (>= 10): a 3'
      // insertion junction, which a partner seen through a repeat copy is not
      for (const auto* m : me) {
        const auto sl = m->me_info.rfind('/');
        const auto sp = sl == std::string::npos ? sl : m->me_info.rfind('/', sl - 1);
        if (sp != std::string::npos && std::atoi(m->me_info.c_str() + sp + 1) >= 10)
          sv_sites.erase(m->me_event);
      }
      for (auto& i : bp_glob) {
        if (i->me_event.empty() || !sv_sites.count(i->me_event) || td_events.count(i->me_event))
          continue;
        i->me_side = 0; i->me_info.clear(); i->me_tentative = false; i->me_event.clear();
      }
      me.erase(std::remove_if(me.begin(), me.end(),
                              [](const BreakPoint* b) { return b->me_side == 0; }), me.end());
    }
    // (b) orphan: two rows sharing a site and a source
    std::vector<BreakPoint*> td;
    for (auto& i : bp_glob) if (td_candidate(i.get())) td.push_back(i.get());
    for (size_t x = 0; x < td.size(); ++x) {
      for (size_t y = x + 1; y < td.size(); ++y) {
        BreakPoint* P = td[x]; BreakPoint* Q = td[y];
        if (!P->me_event.empty() || !Q->me_event.empty()) continue;
        if (std::max(ins_polya(P), ins_polya(Q)) < kTdMinPolyA) continue;
        int best_sp = -1, best_sq = -1, best_tsd = 1 << 30;
        for (int sp = 1; sp <= 2; ++sp)
          for (int sq = 1; sq <= 2; ++sq) {
            const BreakEnd& ps = sp == 1 ? P->b1 : P->b2;   // site ends
            const BreakEnd& qs = sq == 1 ? Q->b1 : Q->b2;
            const BreakEnd& pr = sp == 1 ? P->b2 : P->b1;   // source ends
            const BreakEnd& qr = sq == 1 ? Q->b2 : Q->b1;
            if (ps.gr.chr != qs.gr.chr || ps.gr.strand == qs.gr.strand) continue;
            // site ends confidently placed; at least one source end too
            if (ps.mapq < 30 || qs.mapq < 30 || std::max(pr.mapq, qr.mapq) < 30) continue;
            if (pr.gr.chr != qr.gr.chr || pr.gr.strand == qr.gr.strand) continue;
            if (std::abs(pr.gr.pos1 - qr.gr.pos1) > kTdSrcSlop) continue;
            const int pplus  = ps.gr.strand == '+' ? ps.gr.pos1 : qs.gr.pos1;
            const int pminus = ps.gr.strand == '+' ? qs.gr.pos1 : ps.gr.pos1;
            const int tsd = pplus - pminus;
            if (tsd < -10 || tsd > 60) continue;
            if (std::abs(tsd) < best_tsd) { best_tsd = std::abs(tsd); best_sp = sp; best_sq = sq; }
          }
        if (best_sp < 0) continue;
        const BreakEnd& ps = best_sp == 1 ? P->b1 : P->b2;
        const BreakEnd& qs = best_sq == 1 ? Q->b1 : Q->b2;
        const BreakEnd& pr = best_sp == 1 ? P->b2 : P->b1;
        const BreakEnd& qr = best_sq == 1 ? Q->b2 : Q->b1;
        const int lo = std::min(pr.gr.pos1, qr.gr.pos1), hi = std::max(pr.gr.pos1, qr.gr.pos1);
        const std::string src = sc.header.IDtoName(pr.gr.chr) + "_" + std::to_string(lo + 1) +
                                "-" + std::to_string(hi + 1);
        const std::string id = "mei_" + sc.header.IDtoName(ps.gr.chr) + "_" +
                               std::to_string(std::min(ps.gr.pos1, qs.gr.pos1) + 1);
        P->setTransduction(3 - best_sp, src, hi - lo + 1, ins_polya(P));
        Q->setTransduction(3 - best_sq, src, hi - lo + 1, ins_polya(Q));
        P->me_event = Q->me_event = id;
      }
    }
  }
  
  //if (dbsnp_filter && opt::dbsnp.length()) {
  //  WRITELOG("...DBSNP filtering", opt::verbose > 1, false);
  //  for (auto & i : bp_glob) 
  //   dbsnp_filter->queryBreakpoint(i);
  //}
  
  // filter against blacklist
  for (auto& i : bp_glob) {
    i->checkBlacklist(sc.blacklist);

    // remove anything in a high-repeat blacklist
    for (const auto& [_, walker] : unit.walkers) {
      if ((i->me_side != 1 && walker->local_blacklist.CountOverlaps(i->b1.gr)) ||
	  (i->me_side != 2 && walker->local_blacklist.CountOverlaps(i->b2.gr)))
	i->confidence = "BLACKLIST";
    }
  }

  // if (region.pos1 == 4287501) {
  //   for (const auto& bbb : bp_glob) {
  //     std::cout << " BPGLOB " << bbb->printSimple(sc.header) << std::endl;
  //   }
  // }

  // add in the discordant clusters as breakpoints
  for (auto& [_, d] : dmap) {

    // dont send DSCRD if FR and below size
    /*bool below_size = 	i.second.m_reg1.strand == '+' && i.second.m_reg2.strand == '-' && 
      (i.second.m_reg2.pos1 - i.second.m_reg1.pos2) < min_dscrd_size_for_variant && 
      i.second.m_reg1.chr == i.second.m_reg2.chr;
    */

    // already associated with an assembly, so don't make a new variant
    // this information should be added to the DiscordantCluster
    // during "BreakPoint::CombineWithDiscordantClusterMap()"
    if (d.hasAssociatedAssemblyContig())
      continue;

    // too little read support, skip
    if ( (d.tcount + d.ncount) < MIN_DSCRD_READS_DSCRD_ONLY)
      continue;

    if (!d.valid())
      continue;
    
    // make the Discordant cluster
    BreakPointPtr tmpbp =
      std::make_shared<BreakPoint>(d, 
				   dmap,
				   region,
				   &sc);
    assert(tmpbp);
    bp_glob.push_back(tmpbp);
  }
  
  // de duplicate the breakpoints
  std::sort(bp_glob.begin(), bp_glob.end(),
	    [](auto const& a, auto const& b){
	      return *a < *b;
	    });
  auto new_end = std::unique(
			     bp_glob.begin(), 
			     bp_glob.end(),
			     [](auto const& a, auto const& b){
			       // return true if *a and *b are "equal" in the sense of your operator<
			       return !(*a < *b) && !(*b < *a);
			     });
  bp_glob.erase(new_end, bp_glob.end()); // remove the duplicates after they are sorted to the back
  
  // if (region.pos1 == 4287501) {
  //   for (const auto& bbb : bp_glob) {
  //     std::cout << " AFTER BPGLOB " << bbb->printSimple(sc.header) << std::endl;
  //   }
  // }
  
  // add the coverage data to breaks for allelic fraction computation
  unordered_map<string, STCoverage*> covs;
  for (auto& [key, walker] : unit.walkers) {
    covs[key] = &walker->cov;
  }
  for (auto& i : bp_glob) {
    assert(i); 
    i->addCovs(covs);
  }

  // check the cigar matches
  for (auto& i : bp_glob) {
    i->indelCigarCheck(cigmap);
  }

  // SvABA2 somatic-safety net: scan reads EXCLUDED from assembly/r2c
  // (adapter read-through, blacklist-self -- see svabaBamWalker::excluded_reads)
  // for each BP's junction kmer. A unique excluded read carrying the kmer
  // (>=19/20 bp, either strand) is junction-spanning evidence that the r2c
  // path never saw. The per-sample unique-read count is stamped onto
  // allele[prefix].kmer_alt and folded into the normal alt count by
  // score_somatic, guaranteeing a junction-spanning NORMAL read can never be
  // invisible to the somatic decision (a missed normal read => false somatic).
  // Must run BEFORE scoreBreakpoint() so operator+ aggregates kmer_alt into n.
  for (auto& i : bp_glob) {
    const std::string kmer = i->junctionKmer(20);
    if (kmer.size() != 20) continue;           // "." sentinel / no clean window
    const std::string rckmer = revcompStr(kmer);

    for (auto& [key, walker] : unit.walkers) {
      if (walker->excluded_reads.empty()) continue;

      const std::string akey = key.substr(0, std::min<size_t>(4, key.size()));
      auto ait = i->allele.find(akey);
      if (ait == i->allele.end()) continue;    // sample has no allele slot

      // Don't double-count reads already credited via r2c/split/disc. A read
      // pair's mate can land in excluded_reads (e.g. the 3' adapter-clipped
      // mate of a recovered 5'-clipped split read) sharing the qname of a read
      // already in supporting_reads -- counting it again would inflate n.alt.
      // supporting_reads stores UniqueName = "prefix_idx_qname"; extract the
      // bare qname the same way UpdateAltCounts does.
      std::unordered_set<std::string> already;
      for (const auto& un : ait->second.supporting_reads) {
        size_t p = un.find('_', 5);
        if (p != std::string::npos) already.insert(un.substr(p + 1));
      }

      // count UNIQUE excluded reads (by qname) carrying the kmer either strand
      std::unordered_set<std::string> hits;
      for (const auto& [qname, seq] : walker->excluded_reads) {
        if (already.count(qname) || hits.count(qname)) continue;
        if (seqHasKmerFuzzy(seq, kmer) || seqHasKmerFuzzy(seq, rckmer))
          hits.insert(qname);
      }
      if (!hits.empty()) {
        ait->second.kmer_alt = static_cast<int>(hits.size());
        SVABA_TRACE(i->cname, "KMER_SCAN " << akey << " kmer=" << kmer
                    << " excluded_pool=" << walker->excluded_reads.size()
                    << " unique_kmer_reads=" << hits.size());
      }
    }
  }

  // SvABA v8: an insertion is one allele, and a read crossing either of its
  // junctions supports it. Pool split support per sample across the rows of
  // each me_event (5' junction, 3' junction, any fully assembled row) so each
  // row is scored on the event's evidence -- a 1 kb L1 at 40x typically has
  // only 4-8 reads per junction, but twice that per event. Applies to the
  // normal too, which only makes germline insertions look more germline.
  {
    std::map<std::string, std::vector<BreakPoint*>> ev;
    for (auto& i : bp_glob)
      if (!i->me_event.empty()) ev[i->me_event].push_back(i.get());
    for (auto& [_, rows] : ev) {
      if (rows.size() < 2) continue;
      std::map<std::string, std::unordered_set<std::string>> pooled;
      for (auto* b : rows) b->poolSupportInto(pooled);
      for (auto* b : rows) b->setPooledSupport(pooled);
      // The DUPREADS gate counts distinct split-read starts. With pooled
      // support it must count the event's starts: a junction that credited
      // 0-1 reads itself (e.g. a transduction row) but carries the event's
      // pooled reads was vetoed as DUPREADS (36 rows with maxlod >= 8 in the
      // osteo7 QC run, germline insertions among them).
      std::unordered_set<int> starts;
      bool live = false;
      for (auto* b : rows)
        if (b->nsplit_starts >= 0) {
          live = true;
          starts.insert(b->split_start_set.begin(), b->split_start_set.end());
        }
      if (live)
        for (auto* b : rows) {
          b->split_start_set = starts;
          b->nsplit_starts = static_cast<int>(starts.size());
        }
    }
  }

  // score the breakpoints
  for (auto& i : bp_glob) {
    i->scoreBreakpoint();
  }
  
  // label somatic breakpoints that intersect directly with normal as NOT somatic
  unordered_set<string> norm_hash;
  for (auto& i : bp_glob) { // hash the normals
    if (i->somatic != SomaticState::SOMATIC_LOD &&
	i->confidence == "PASS") {
      for (const auto& h : i->getBreakEndHashes())
	norm_hash.insert(h);
    }
  }
  
  // find somatic that intersect with norm. Set somatic = 0;
  for (auto& i : bp_glob) {
    // don't need to check normal against normal
    if (i->somatic != SomaticState::SOMATIC_LOD)
      continue;
    
    // if overlaps then turn off somatic
    for (const auto& h : i->getBreakEndHashes())
      if (norm_hash.count(h))
	i->somatic = SomaticState::FAILED; // not somatic
  }
  
  // remove indels at repeats that have multiple variants
  // unordered_map<string, size_t> ccc;
  // for (auto& i : bp_glob) {
  //   if (i->svtype == SVType::INDEL && i->repeat_seq.length() > 6) {
  //     ++ccc[i->b1.hash()];
  //   }
  // }
  // for (auto& i : bp_glob) {
  //   if (i->svtype == SVType::INDEL && ccc[i->b1.hash()] > 1)
  //     i->confidence = "REPVAR";
  // }

  // remove somatic calls if they have a germline normal SV in
  // them or indels with 
  // 2+ germline normal in same contig
  // unordered_set<string> bp_hash;
  // for (auto& i : bp_glob) { // hash the normals
  //   if (!i->somatic_score && i->svtype != SVType::INDEL && i->confidence == "PASS") {
  //     bp_hash.insert(i->cname);
  //   }
  // }
  // for (auto& i : bp_glob)  // find somatic that intersect with norm. Set somatic = 0;
  //   if (i->somatic_score && i->num_align > 1 && bp_hash.count(i->cname)) {
  //     i->somatic_score = -2;
  //   }
  
  // remove somatic SVs that overlap with germline svs
  if (sc.germline_svs.size()) {
    for (auto& i : bp_glob) {

      // don't filter normals or indels
      if (i->somatic != SomaticState::SOMATIC_LOD || i->isIndel())
	continue;

      GenomicRegion gr1 = i->BreakEndAsGenomicRegionLeft();
      GenomicRegion gr2 = i->BreakEndAsGenomicRegionRight();
      gr1.Pad(GERMLINE_CNV_PAD);
      gr2.Pad(GERMLINE_CNV_PAD);
      if (sc.germline_svs.OverlapSameInterval(gr1, gr2)) {
	i->somatic = SomaticState::FAILED;
      }
    }
    
  }

  // add the ref and alt tags
  for (auto& i : bp_glob)
    i->setRefAlt(unit.ref_genome.get(), sc.header); 
  
  // transfer local versions to thread store
  for (const auto& [_, a] : all_AlignedContigs_this_region) {
    if (a.hasVariant()) {
      SVABA_TRACE(a.getContigName(), "TP6 hasVariant=YES, pushing to master_alc");
      unit.master_alc.push_back(a); //std::move(a));
    } else {
      SVABA_TRACE(a.getContigName(), "TP6 hasVariant=NO — contig dropped from output"
                  << " frags=" << a.getFragCount()
                  << " indel_breaks=" << a.getIndelBreakCount());
    }
  }
  all_AlignedContigs_this_region.clear();
  //for (const auto& d : dmap)
  //  unit.m_disc_reads += d.second.reads.size();

  //for (const auto& a : alc)
  //  unit.m_bamreads_count += a.NumBamReads();
  for (auto& i : bp_glob) {
    SVABA_TRACE(i->cname, "TP23 hasMinimal check: dc.t=" << i->dc.tcount
                << " dc.n=" << i->dc.ncount << " t.split=" << i->t.split
                << " n.split=" << i->n.split << " local=" << (int)i->local
                << " confidence=" << i->confidence
                << " result=" << (i->hasMinimal() ? "PASS" : "FAIL"));
    if ( i->hasMinimal() ) {

      // SvABA2.0 (v3): assign this BP a unique, thread-stable ID
      // exactly once in its lifetime. Must happen BEFORE the bi:Z
      // stamping below, since the tag payload is now the bp_id (not
      // the cname). The `id.empty()` guard lets this loop be safely
      // reentered (e.g. across regions) without re-numbering BPs
      // that were finalized in a prior region. Because i is a
      // shared_ptr also referenced by the parent AlignedContig's
      // m_global_bp / m_local_breaks / fragment indel_breaks,
      // setting id here is immediately visible to printToR2CTsv
      // when it walks getAllBreakPoints() during writeUnit.
      if (i->id.empty())
        i->id = deterministicBpId(*i);   // content-derived, run/thread-stable

      // SvABA2.0 (v3): tag every alt-supporting read with this
      // breakpoint's bp_id on the `bi:Z` aux tag. bp_id is a
      // thread-stable per-BP identifier (see SvabaThreadUnit::
      // next_bp_id) and is the same string emitted as col 52 of
      // bps.txt.gz and in the r2c.txt.gz `split_bps` / `disc_bps`
      // columns — so `samtools view | grep bi:Z:<bp_id>` returns
      // exactly the ALT-supporters for that specific variant row.
      // Pre-v3 the tag carried cnames (contig-level); a single
      // contig with multiple BPs (global + multi + indel) couldn't
      // be disambiguated. bz:Z still carries cnames (contig-level
      // "which contigs did this read r2c to") — see the r2c loop
      // above where that map is populated.
      //
      // Two parallel paths for bi:Z:
      //   (a) stamp the `bi:Z` aux tag on the original svabaRead
      //       shared_ptr. This covers weird/discordant BAM outputs,
      //       which share pointer identity with those records.
      //   (b) record UniqueName -> bp_ids in
      //       `unit.alt_bp_ids_by_name` so `writeUnit` can stamp
      //       the tag on all_corrected_reads (newly-aligned
      //       BamRecords from bwa that don't share pointer
      //       identity).
      // A read can support multiple BPs (split reads crossing
      // nearby calls; indel + flanking SV on one contig) so the tag
      // value is a comma-joined list, dedup'd on exact-match
      // boundaries.
      auto append_unique = [](std::string& cur, const std::string& id) {
        if (id.empty()) return false;
        if (cur.empty()) { cur = id; return true; }
        size_t pos = 0;
        while ((pos = cur.find(id, pos)) != std::string::npos) {
          const bool left_ok  = (pos == 0) || cur[pos-1] == ',';
          const bool right_ok = (pos + id.size() == cur.size()) ||
                                 cur[pos + id.size()] == ',';
          if (left_ok && right_ok) return false;
          pos += id.size();
        }
        cur += "," + id;
        return true;
      };

      const std::string& this_bp_id = i->id;

      auto tag_with_bp_id = [&](auto& r) {
        if (!r || this_bp_id.empty()) return;
        SVABA_READ_TRACE(r->Qname(), "OUTPUT TAG bi:Z with bp_id=" << this_bp_id
                    << " contig=" << i->cname
                    << " confidence=" << i->confidence
                    << " somatic=" << (int)i->somatic);
        // (a) stamp the shared_ptr
        std::string cur;
        r->GetZTag("bi", cur);
        if (append_unique(cur, this_bp_id)) {
          r->RemoveTag("bi");
          r->AddZTag("bi", cur);
        }
        // (b) register in name->bp_ids map so the corrected BAM can
        // be tagged at write time
        std::string& entry = unit.alt_bp_ids_by_name[r->UniqueName()];
        append_unique(entry, this_bp_id);
      };

      // Same need_read_tags gate as the bz:Z stamping in the r2c loop
      // above — the bi:Z tag is consumed only by the dump-reads BAM
      // emitters in SvabaOutputWriter, so skipping the per-alt-read
      // GetZTag/RemoveTag/AddZTag triplets under the default (no
      // --dump-reads) path is a measurable CPU win on SVs with many
      // alt supporters. Under --dump-reads nothing changes.
      if (need_read_tags) {
        for (auto& r : i->reads)
          tag_with_bp_id(r);
        for (auto& [_, r] : i->dc.reads)
          tag_with_bp_id(r);
        for (auto& [_, r] : i->dc.mates)
          tag_with_bp_id(r);
      }

      unit.m_bps.push_back(i);
    }
  } // end for bp_glob

  unit.st.bps_count = bp_glob.size();

  // if (region.pos1 == 4287501) {
  //   for (const auto& bbb : unit.m_bps/*bp_glob*/) {
  //     std::cout << " FINAL BPGLOB " << bbb->printSimple(sc.header) << std::endl;
  //   }
  // }
  
  // dump if getting to much memory
  unit.st.stop("pp");
  unit.ss << unit.st.logRuntime(sc.header) << "\n";
  unit.flush();
    
  // display the run time
  if (regions_done % 1000 == 0) {
    sc.logger.log(sc.opts.verbose > 0, true,
		  svabaUtils::runTimeString(read_counts.first,
					    read_counts.second,
					    all_AlignedContigs_this_region.size(),
					    region,
					    sc.header,
					    unit.st, sc.start));
  }
  
  sc.logger.log(sc.opts.verbose > 0, sc.opts.verbose_log, "...done with this region");
  return true;
}
