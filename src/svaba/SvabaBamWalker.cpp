#include "SvabaBamWalker.h"
#include "SvabaRead.h"
#include "SvabaSharedConfig.h"
#include "SvabaOptions.h"
#include "SvabaLogger.h"
#include "SvabaThreadUnit.h"
#include "SvabaDebug.h"
#include <string_view>

#define QNAME "LH00306:129:227V5CLT4:6:1268:41599:27601"
#define QFLAG 147

using SeqLib::AddCommas;
using SeqLib::UnalignedSequenceVector;
using SeqLib::UnalignedSequence;

inline void debug_read(std::string_view msg,
                       const svabaReadPtr read,
                       std::string_view qname_filter = {},
                       int qflag_filter = -1) {

    if (!read) return;
    if (!qname_filter.empty() && read->Qname() != qname_filter) return;
    if (qflag_filter != -1 && read->AlignmentFlag() != qflag_filter) return;

    std::cerr << "DEBUG: " << msg << " read " << read << '\n';
}

static const std::string ILLUMINA_PE_PRIMER_2p0 = "CAAGCAGAAGACGGCAT";

// Detect adapter read-through: the fragment is shorter than the read
// length, so the tail of the read sequences into the adapter.  Returns
// true if the read looks like adapter contamination and should be
// skipped.  Reads with indels or unmapped mates are exempted — those
// might genuinely support an SV even if the geometry looks adapter-ish.
// Length of the soft-clip on the read's 3' END -- the only end where
// adapter read-through can land. You sequence the insert 5'->3' and only
// read through into the 3' adapter once the fragment is shorter than the
// read, so adapter is always a 3' phenomenon. In reference/CIGAR
// orientation that is the TRAILING clip on a forward read and the LEADING
// clip on a reverse read. (Hard-clips are already dropped before this is
// reached, so soft == total clip here.)
static int threePrimeSoftClip(const svabaRead& r) {
  SeqLib::Cigar c = r.GetCigar();
  if (c.size() == 0)
    return 0;
  const SeqLib::CigarField& f = r.ReverseFlag() ? c[0] : c[c.size() - 1];
  return (f.Type() == 'S') ? static_cast<int>(f.Length()) : 0;
}

// minimum 5'-end soft-clip (bp) for a read to count as split-read signal
// rather than adapter. A clip on the 5' end can NEVER be adapter
// read-through; it is the far anchor of a junction-spanning read.
static const int MIN_SPLIT_ANCHOR_CLIP = 10;

// Reference gap (bp) between the two reads of an outward-facing (RF) pair on
// one chromosome: start of the forward (right-hand) read minus the end of the
// reverse (left-hand) read. <= 0 means the reads overlap. For the reverse read
// both numbers are its own. For the forward read the mate's end comes from the
// MC (mate CIGAR) tag; without MC it is taken as mate start + this read's
// length, which is too far right when the mate is soft-clipped, so the gap is
// underestimated and the pair is more likely to be dropped (the old behavior)
// -- the safe direction.
static int rfPairGap(const svabaRead& r) {
  if (r.ReverseFlag())
    return r.MatePosition() - r.PositionEnd();
  int mate_end = -1;
  std::string mc;
  if (r.GetZTag("MC", mc) && !mc.empty()) {
    int ref_len = 0, n = 0;
    bool ok = true;
    for (char c : mc) {
      if (c >= '0' && c <= '9') { n = n * 10 + (c - '0'); continue; }
      if (c == 'M' || c == 'D' || c == 'N' || c == '=' || c == 'X') ref_len += n;
      else if (c != 'I' && c != 'S' && c != 'H' && c != 'P') { ok = false; break; }
      n = 0;
    }
    if (ok && ref_len > 0)
      mate_end = r.MatePosition() + ref_len;
  }
  if (mate_end < 0)
    mate_end = r.MatePosition() + r.Length();
  return r.Position() - mate_end;
}

static bool hasAdapter(const svabaRead& r) {

  // keep reads with indels or unmapped mate — could be real SV signal
  if (r.MaxDeletionBases() || r.MaxInsertionBases() || !r.InsertSize())
    return false;

  // A substantial soft-clip on the read's 5' END is split-read signal (the
  // far anchor of a junction), never adapter read-through (adapter is always
  // 3'). Such a read must NOT be tossed as adapter -- this is what was
  // eating forward 64S86M reads spanning small deletions (aligned 86 ~=
  // isize 87), silently dropping normal junction support and risking false
  // somatic calls. The kmer safety-net is a second backstop, but keep these
  // reads here in the first place.
  const int clip3p = threePrimeSoftClip(r);
  const int clip5p = r.NumClip() - clip3p;
  if (clip5p >= MIN_SPLIT_ANCHOR_CLIP)
    return false;

  // toss if insert size ≈ read length (completely overlapping pair)
  if (std::abs(r.FullInsertSize() - r.Length()) < 5)
    return true;

  // from here, only consider reads that have soft-clips
  if (!r.NumClip())
    return false;

  // toss if insert size explains the clip length (adapter read-through).
  // Only the 3'-end clip can be adapter -- judge the geometry on that clip
  // alone, so a 5'-clipped split read is never mistaken for read-through.
  int exp_ins_size = r.Length() - clip3p;
  if (clip3p > 0 && std::abs(exp_ins_size - std::abs(r.InsertSize())) <= 6)
    return true;

  // toss if literal Illumina adapter sequence is present
  if (r.Sequence().find(ILLUMINA_PE_PRIMER_2p0) != std::string::npos)
    return true;

  return false;
}
//static const std::string REV_ADAPTER = "GCTCTTCCGATCT";

svabaBamWalker::svabaBamWalker(SvabaSharedConfig& sc_) : mr_(sc_.mr), sc(sc_) {}

// somatic-safety net: stash a read excluded from assembly/r2c (adapter /
// blacklist-self) so the post-assembly junction-kmer scan can still detect
// that it spans a breakpoint. Bounded by MAX_EXCLUDED_POOL so a dense
// blacklist/repeat region can't blow up memory (those BPs emit jxn_kmer="."
// and are skipped by the scan anyway).
void svabaBamWalker::stashExcluded(const svabaRead& r) {
  if (excluded_reads.size() >= MAX_EXCLUDED_POOL)
    return;
  excluded_reads.emplace_back(r.Qname(), r.Sequence());
}

void svabaBamWalker::addCigar(const svabaReadPtr& r) {
  
  if (r->CigarSize() == 1)
    return;

  // NB: the -1 is NOT a 0- vs 1-based thing.
  // It's that VCF (and BP) store location of an indel as the base PRIOR to the event.
  // but accumulating positions here has "pos" starting at the first base of the next
  // position - which would be the first base of the indel, so we minus 1 to keep
  // convention c/w BPs file. It's all 0-based as usual
  int pos = r->Position() - 1;  // position ON REFERENCE

  for (const auto& i : r->GetCigar()) {
    if (i.Type() == 'D' || i.Type() == 'I') {
      std::string key = std::to_string(r->ChrID()) + "_" +
	std::to_string(pos) + "_" +
	std::to_string(i.Length()) + i.Type();
      ++cigmap[key];
      // //debug
      // if (pos > 79347219 & pos < 79347403)
      // 	std::cerr << r->Qname() << " pos " << r->Position() << " pos " << pos <<
      // 	  " " << i.Length() << i.Type() << std::endl;
    }
    
    // advance along the reference for alignment types that consume reference
    if (i.Type() != 'I' && i.Type() != 'S' && i.Type() != 'H')
      pos += i.Length();
  }
}

/*bool svabaBamWalker::isDuplicate(const SeqLib::BamRecord &r) {
  
  // deduplicate by query-bases / position
  std::string key = r.Sequence() + std::to_string(r.Position()) + "_" + std::to_string(r.MatePosition()); 
  
  // its not already add, insert
  if (!seq_set.count(key)) {
    seq_set.insert(key);
    return false;
  }
  
  return true;
  }*/

SeqLib::GRC svabaBamWalker::readBam(svabaThreadUnit& unit) {

  // keep track of regions where we hit the weird-read limit
  SeqLib::GRC bad_regions;
  
  // buffer to store reads from a region
  // if we don't hit the limit, then add them to be assembled
  svabaReadPtrVector read_buffer;
  UnalignedSequenceVector train_buffer;
  train_reads.clear();  // member — cleared per readBam call
  
  // if we have a LOT of reads (aka whole genome run), keep track for printing
  size_t countr = 0;
  size_t seen = 0;
  
  // keep track of which region we are in 
  int current_region = this->region_idx_;

  // should just skip regions that have excessive coverage
  // cov = readlength + reads / region_width. So 150 * X / 25000 = 10000 to set max coverage to 10000
  // so 25'000 * 10'000 / 150 = 1'666'667 for max cov 10'000
  const size_t max_coverage_before_ignore_region = 10'000;
  size_t seen_cutoff = regions_.at(current_region).Width() * max_coverage_before_ignore_region / std::max(1, sc.readlen);
  sc.logger.log(sc.opts.verbose > 4, false, "...seen cutoff ", SeqLib::AddCommas(seen_cutoff),
		" region width ", regions_.at(current_region), " read len ", sc.readlen);
  
  // loop the reads
  while ( auto bamrec = this->Next()) {

    // --jabba binned coverage: before any svaba read filter
    if (jabba_on) {
      sc.jabba->count(jabba_sample, *bamrec, jabba_core);
      if (jabba_hets)
	jabba_hets->count(jabba_sample, bamrec->raw(), jabba_core.start, jabba_core.end);
    }
    
    // makes a deep copy. So when bamrec goes out at end of this iteration, s is still safe
    svabaReadPtr s = std::make_shared<svabaRead>(*bamrec, prefix_);

    ++seen;
    if (seen % 100'000 == 0)
      sc.logger.log(sc.opts.verbose > 3, false, "...bamwlker reading read ",
		    s->Brief(), " - ",
		    SeqLib::AddCommas(seen));
    
    // when we move regions, clear the buffer
    if (this->region_idx_ != current_region) {

      seen = 0;
      sc.logger.log(sc.opts.verbose > 3, false, "...svabaBamWalker switched region from ",
		    regions_.at(current_region), " to ", regions_.at(region_idx_));
      
      current_region = region_idx_;
      
      // recalculate seen limit for this region
      if (current_region < regions_.size()) {
	seen_cutoff = regions_.at(current_region).Width() * max_coverage_before_ignore_region / std::max(1, sc.readlen);
	sc.logger.log(sc.opts.verbose > 4, false, "...seen cutoff ", SeqLib::AddCommas(seen_cutoff));	
      } else { // shouldn't really get here
	seen_cutoff = 0;
      }
      
      // cache the reads from the last region into BamWalker cache
      reads.insert(reads.end(), read_buffer.begin(), read_buffer.end());
      read_buffer.clear();
    }

    // if hit the limit of reads, log it and try next region
    if ( (read_buffer.size() > m_limit && m_limit > 0) ||
	 seen > seen_cutoff) { 
      
      // don't train on these
      train_buffer.clear();

      // clear the buffer for this region
      seen = 0;
      
      std::string regstr =
	(regions_.size() ? regions_[region_idx_].ToString(this->Header()) : " whole BAM");
      sc.logger.log(sc.opts.verbose > 1,
		    sc.opts.verbose_log,
		    "\tstopping read lookup at ",
		    s->Brief(), " in window ", regstr, 
		    "with ", AddCommas(read_buffer.size()),
		    " weird reads. Limit: ",
		    AddCommas(m_limit));
      
      // add this region to the bad regions list
      if (regions_.size())
	bad_regions.add(regions_[region_idx_]);
      
      // clear these reads out, not a good region
#ifdef SVABA_READ_TRACING
      // Trace whether the read we're hunting was among the buffered reads that
      // get discarded here — a region read-limit bail (too many weird reads or
      // too-high coverage) silently drops EVERY read buffered for this window,
      // including discordant ones already tagged dd=1. This is asymmetric:
      // if the normal walker has more weird reads in the window than the tumor,
      // the normal's reads vanish while the tumor's survive → false somatic.
      for (const auto& rb : read_buffer)
        SVABA_READ_TRACE(rb->Qname(),
          "DROPPED by region read-limit bail (window=" << regstr
          << " buffered=" << read_buffer.size() << " m_limit=" << m_limit
          << " walker_prefix=" << prefix_ << ")");
#endif
      read_buffer.clear();

      // --jabba: svaba gives up on this window, but the depth counts still
      // need every read in it. Read the rest for counting only.
      if (jabba_on)
	while (auto rest = this->Next()) {
	  sc.jabba->count(jabba_sample, *rest, jabba_core);
	  if (jabba_hets)
	    jabba_hets->count(jabba_sample, rest->raw(), jabba_core.start, jabba_core.end);
	}

      // force it to try the next region, or return if none left
      ++region_idx_; // increment to next region
      if (region_idx_ >= regions_.size()) {/// no more regions left and last one was bad
	return bad_regions; // totally done
      } 
    }

    SVABA_READ_TRACE(s->Qname(),
      "SEEN flag=" << s->AlignmentFlag()
      << " mapq=" << s->MapQuality()
      << " pos=" << s->ChrName(sc.header) << ":" << s->Position()
      << " isize=" << s->InsertSize()
      << " cigar=" << s->CigarString()
      << " len=" << s->Length());

    // check if this read passes the rules for potential SV reads.
    // Mate-blacklist is NOT checked here — a clipped/indel read should
    // still enter assembly even if its mate lands in a blacklisted region.
    // The mate-blacklist only suppresses discordant tagging (TagDiscordant).
    if (s->DuplicateFlag() ||
	s->QCFailFlag() ||
	s->NumHardClip())
      {
	SVABA_READ_TRACE(s->Qname(),
	  "SKIP dup=" << s->DuplicateFlag()
	  << " qcfail=" << s->QCFailFlag()
	  << " hardclip=" << s->NumHardClip());
	continue;
      }

    // Reads whose own alignment overlaps the blacklist must NOT be assembled
    // (we don't want blacklist / simple-repeat reads polluting the local
    // assembly), but they are still real reads covering this locus and MUST
    // count toward depth (DP). Add them to the full-coverage track only, then
    // skip everything downstream (assembly buffer, weird_cov, cigar, training).
    // Previously the blacklist test rode in the hard-drop branch above, which
    // also skipped cov.addRead — deflating DP for any breakend in/near a
    // blacklisted region.
    if (!sc.blacklist.empty() && sc.blacklist.CountOverlaps(s->AsGenomicRegion()))
      {
	SVABA_READ_TRACE(s->Qname(), "BLACKLIST_SELF: counted for depth, not assembled");
	if (get_coverage)
	  cov.addRead(*s, 0);
	// somatic-safety net: this read is excluded from assembly/r2c but may
	// still span a breakpoint junction. Stash (qname, raw seq) so the
	// post-assembly kmer scan can recover its support (see clear()).
	stashExcluded(*s);
	continue;
      }

    // quality score trim read
    s->QualityTrimRead(); // copies sequence into svabaRead.seq_corrected

    // trim a recurrent 5' soft-clip tag (untrimmed UMI/adapter/spacer) detected
    // during learning, before this read can poison the overlap assembly
    if (sc.tag_trim_5p > 0)
      s->TrimTag5p(sc.tag_trim_5p);

    SVABA_READ_TRACE(s->Qname(),
      "AFTER_TRIM corrected_len=" << s->CorrectedSeqLength());

    // this is the main rule check (clips, orientation, unmapped mate, etc.)
    bool rule_pass = mr_.isValid(*s);

    // FR reads with large isize: per-RG discordant cutoff check.
    // This replaces the old ReadFilterCollection FR isize rule and uses
    // the same cutoff as TagDiscordant, so the two are always consistent.
    int  _fr_cutoff = -1;   // diagnostic only (printed in the RULE_CHECK trace)
    long _fr_fullis = -1;   // diagnostic only
    if (!rule_pass &&
        s->PairMappedFlag() &&
        s->PairOrientation() == SeqLib::Orientation::FR) {
      std::string rg;
      if (!s->GetZTag("RG", rg)) rg = "NA";
      _fr_cutoff = getIsizeCutoff(rg);
      _fr_fullis = std::abs(s->FullInsertSize());
      if (_fr_fullis >= _fr_cutoff)
        rule_pass = true;
    }

    SVABA_READ_TRACE(s->Qname(),
      "RULE_CHECK rule_pass=" << rule_pass
      << " mr_isValid="   << mr_.isValid(*s)
      << " orient="       << static_cast<int>(s->PairOrientation())
      << " FR_enum="      << static_cast<int>(SeqLib::Orientation::FR)
      << " PairMapped="   << s->PairMappedFlag()
      << " FRsalv_fullisize=" << _fr_fullis
      << " FRsalv_cutoff="    << _fr_cutoff
      << "  (cutoff=-1 => salvage skipped isize test: not PairMapped or not FR)");

    // special case to also check against high mismatch
    // --no-nm disables this path entirely for maximum efficiency
    if (!rule_pass && !sc.opts.noNmSalvage) {
      int32_t nm_tag = 0;
      s->GetIntTag("NM", nm_tag);
      float nm_frac = static_cast<float>(nm_tag) / static_cast<float>(s->Length());
      bool is_adapter = hasAdapter(*s);
      SVABA_READ_TRACE(s->Qname(),
        "NM_SALVAGE nm=" << nm_tag
        << " nm_frac=" << nm_frac
        << " adapter=" << is_adapter
        << " pass=" << (nm_frac > 0.02 && !is_adapter));
      if (nm_frac > 0.02 && !is_adapter) {
	s->to_assemble = false;
	read_buffer.push_back(s);
	SVABA_READ_TRACE(s->Qname(), "ADDED via NM salvage (to_assemble=false)");
      }
    }

    // if its less than 40, dont even mess with it
    if (s->CorrectedSeqLength() < 40) {
      SVABA_READ_TRACE_IF(rule_pass, s->Qname(),
        "REJECT corrected_len=" << s->CorrectedSeqLength() << " < 40");
      rule_pass = false;
    }

    // Special rule to filter "RF" "discordants" that are just overlapping read
    // pairs: when the fragment is shorter than the read, both reads cover the
    // whole fragment and the reverse read can start left of the forward read,
    // so a concordant pair looks outward-facing (62-10,000 such pairs per Mb
    // in real libraries). In that artifact the two reads always OVERLAP on
    // the reference. The test used to be |isize| < max(200, 2*readlen), which
    // also removed the everted pairs of a small tandem duplication (apparent
    // insert ~ dup length - fragment length, so every dup up to ~700 bp):
    // there the reads do NOT overlap. So test the overlap itself (2.6.5).
    // Intrachromosomal only (see rfPairGap).
    if (s->PairOrientation() == SeqLib::Orientation::RF &&
	!s->Interchromosomal()) {
      const int gap = rfPairGap(*s);
      if (gap < RF_OVERLAP_MIN_GAP) {
	SVABA_READ_TRACE_IF(rule_pass, s->Qname(),
	  "REJECT RF overlap gap=" << gap
	  << " isize=" << s->InsertSize()
	  << " min_gap=" << RF_OVERLAP_MIN_GAP);
	rule_pass = false;
      }
    }

    // for mate regions, be more strict
    if (!get_mate_regions && s->MapQuality() == 0) {
      SVABA_READ_TRACE_IF(rule_pass, s->Qname(),
        "REJECT mapq=0 in non-mate region");
      rule_pass = false;
    }

    // add to all reads pile for kmer correction
    if (get_coverage) {
      cov.addRead(*s, 0);
    }

    // add to weird coverage
    if (rule_pass && get_coverage)
      weird_cov.addRead(*s, 0);

    // add to the cigar map for all non-duplicate reads
    if (get_mate_regions) // only add cigar for non-mate regions
      addCigar(s);

    // add all the reads for kmer correction
    // TODO this will add reads to training even if this entire buffer is rejected, so need to make a training buffer as well before adding them
    if (!sc.opts.ecCorrectType.empty() && sc.opts.ecCorrectType != "0") {

      // if its not a weird read, include for training purposes
      // but can subsample for speed
      if (!rule_pass) {
	uint32_t hashed  = __ac_Wang_hash(__ac_X31_hash_string(s->Qname().c_str()));
	if ((double)(hashed&0xffffff) / 0x1000000 <= kmer_subsample)
	  train_buffer.push_back(UnalignedSequence(s->UniqueName(),
							   s->CorrectedSeq()));
      }
    }

    // if not a weird read, move on
    if (!rule_pass) {
      SVABA_READ_TRACE(s->Qname(), "SKIP not weird (rule_pass=false after all gates)");
      continue;
    }

    // skip adapter read-through (fragment shorter than read length)
    // unless the read has an indel that could indicate real SV signal
    if (hasAdapter(*s)) {
      SVABA_READ_TRACE(s->Qname(),
        "SKIP adapter isize=" << s->InsertSize()
        << " len=" << s->Length()
        << " nclip=" << s->NumClip());
      // somatic-safety net: an adapter-classified read can still carry a
      // junction kmer (small-SV split reads look like read-through). Stash
      // it for the post-assembly kmer scan rather than losing it entirely.
      stashExcluded(*s);
      continue;
    }

    // label as discordant or not
    // modifies r in place
    TagDiscordant(s);

    // message logging
    ++countr;
    if (countr % 25000 == 0) {
      sc.logger.log(sc.opts.verbose > 1, false,
		    "...read in ", AddCommas<size_t>(countr),
		    " weird reads for whole genome read-in. At pos ",
		    s->Brief());
    }

    // adding first to a temp buffer, in case hit limit and then
    // just don't add any reads
    read_buffer.push_back(s);
    SVABA_READ_TRACE(s->Qname(),
      "ADDED as weird read (to_assemble=true) buffer_size=" << read_buffer.size());
  } // end the read loop
  
    // "reads" is total cache for this walker.

    // "read_buffer" was temporary cache in readBam for last region
  /*reads.insert(reads.end(),
    std::make_move_iterator(read_buffer.begin()),
    std::make_move_iterator(read_buffer.end()));
    read_buffer.clear();  */ // shouldn't need to, but avoid "lingering state"
  reads.insert(reads.end(), read_buffer.begin(), read_buffer.end());
  read_buffer.clear();
  // stash training reads as member for the pooled BFC in SvabaRegionProcessor
  train_reads.insert(train_reads.end(), train_buffer.begin(), train_buffer.end());
  train_buffer.clear();
  
  // Subsample weird reads where local weird-read coverage exceeds --max-cov,
  // so pathological high-coverage pileups don't flood BFC + fermi + r2c. This
  // was dead code (call commented out AND max_cov never wired to --max-cov);
  // re-enabled and wired in SvabaRegionProcessor. max_cov <= 0 disables it.
  if (get_coverage && max_cov > 0)
    subSampleToWeirdCoverage(max_cov);

  // calculate the mate region
  if (get_mate_regions && 
      regions_.size() /* don't get mate regions if reading whole bam */) 
    calculateMateRegions();

  return bad_regions;
  
}

void svabaBamWalker::AddBackReadsToCorrect() {
  for (const auto& r : reads) {
    if (!r->to_assemble) continue;   // same filter as Train() side
    bfc.AddSequence(r->CorrectedSeq(), "", r->UniqueName());
  }
}

void svabaBamWalker::ClearTraining() {
  bfc.ClearReads();
}

void svabaBamWalker::Train() {
  bfc.Train();
}

void svabaBamWalker::ErrorCorrect() {
  bfc.ErrorCorrect();
}


void svabaBamWalker::subSampleToWeirdCoverage(double max_coverage) {
  // Where per-position weird-read coverage exceeds the cap, DEMOTE the excess
  // reads to "second-class" (to_assemble = false) rather than deleting them:
  //   - excluded from fermi assembly + BFC error-correction (the costs that
  //     scale with read count) -> the speedup;
  //   - but KEPT in `reads`, so they are still r2c-aligned, discordant-clustered,
  //     and scored. This preserves support for very-high-coverage real events
  //     (amplicons / double-minutes) and -- critical for somatic safety -- never
  //     samples away a normal read that could refute a somatic call.
  // Deterministic hash-by-qname so mate pairs are demoted together and runs are
  // reproducible. Demotion is symmetric across tumor/normal (set per walker).
  static const bool DBG = getenv("SVABA_DEBUG_SUBSAMPLE") != nullptr;
  int n_total = 0, n_demoted = 0; uint32_t maxcov = 0; int maxcov_pos = 0;
  for (auto& r : reads) {
    if (!r->to_assemble) continue;   // already demoted elsewhere
    ++n_total;
    double cov1 = weird_cov.getCoverageAtPosition(r->ChrID(), r->Position());
    double cov2 = weird_cov.getCoverageAtPosition(r->ChrID(), r->PositionEnd());
    double this_cov = std::max(cov1, cov2);
    if (DBG && this_cov > maxcov) { maxcov = (uint32_t)this_cov; maxcov_pos = r->Position(); }
    if (this_cov <= max_coverage)
      continue;
    double sample_rate = 1 - (this_cov - max_coverage) / this_cov;  // fraction to KEEP assembling
    uint32_t k = __ac_Wang_hash(__ac_X31_hash_string(r->Qname().c_str()) ^ m_seed);
    if (((double)(k & 0xffffff) / 0x1000000) > sample_rate) {
      r->to_assemble = false;        // drop from fermi assembly (the super-linear cost)
      r->cov_demoted = true;         // but KEEP in BFC k-mer training (preserve the window error model)
      if (DBG) ++n_demoted;
    }
  }
  if (DBG && n_demoted)
    fprintf(stderr, "[subsample] demoted %d/%d weird reads from assembly; max weird-cov=%u@%d\n",
            n_demoted, n_total, maxcov, maxcov_pos);
}

void svabaBamWalker::calculateMateRegions() {

  assert(regions_.size());

  SeqLib::GenomicRegion main_region = regions_.at(0);

  // hold candidate regions. Later trim based on count
  MateRegionVector tmp_mate_regions;

  // loop the reads and add mate reads to MateRegionVector
  for (const auto& r : reads) {
    
    int dd = r->GetDD(); 
    
    // throw away reads that have too many different discordant mappings
    // or are otherwise bad (dd < 0).
    //
    // maxMateChrID gate: skip mates on decoy/alt/mito chroms in
    // human (default 23 = through chrY). Set to -1 via --non-human
    // or --max-mate-chr to allow all chromosomes.
    //
    // minMateMAPQ gate: skip reads below this MAPQ (default -1 = no
    // gate). Set via --min-mate-mapq to e.g. 1 to exclude MAPQ=0
    // multi-mappers from triggering mate lookups.
    const int maxChr = sc.opts.maxMateChrID;
    const int minMQ  = sc.opts.minMateMAPQ;
    if (!r->PairedFlag() ||
	(maxChr >= 0 && r->MateChrID() > maxChr) ||
	(minMQ  >= 0 && r->MapQuality() < minMQ) ||
	(maxChr >= 0 && r->ChrID() > maxChr) ||
	!r->MappedFlag() ||
	!r->MateMappedFlag() ||
	dd < 0 ||
	dd > MAX_SECONDARY_HIT_DISC)
      continue;

    // get the mate region position, will check next if different
    // from current main region
    MateRegion mate(r->MateChrID(), r->MatePosition(), r->MatePosition());
    mate.Pad(MATE_REGION_PAD);
    mate.partner = main_region;

    // if mate not in main interval, add a padded version
    if (!main_region.GetOverlap(mate) &&
	!local_blacklist.CountOverlaps(mate) &&
	!sc.blacklist.CountOverlaps(mate)) {
      tmp_mate_regions.add(mate);
    }

  }

  // merge it down to get the mate regions
  tmp_mate_regions.MergeOverlappingIntervals();

  // get the counts by overlapping mate-reads with the newly defined
  // mate regions. Same MAPQ gate as above so the count is consistent
  // with the candidate set.
  const int minMQ_count = sc.opts.minMateMAPQ;
  for (const auto& r : reads) {

    SeqLib::GenomicRegion mate(r->MateChrID(), r->MatePosition(), r->MatePosition());

    // if mate not in main interval, check which mate regions it's in
    if (!main_region.GetOverlap(mate) &&
        (minMQ_count < 0 || r->MapQuality() >= minMQ_count)) {

      for (auto& k : tmp_mate_regions)
	if (k.GetOverlap(mate)) {
	  ++k.count;
	  continue;
	}
    }
  }

#ifdef DEBUG_SVABA_BAMWALKER
  std::cerr << "SBW: Mate regions are" << std::endl;
  for (auto& i : tmp_mate_regions)
    std::cerr << "    " << i << " count " << i.count << std::endl;
#endif

  // keep only ones with enough supporting reads
  const int minCount = sc.opts.mateRegionMinCount;
  for (auto& i : tmp_mate_regions) {
    if (i.count >= minCount)
      mate_regions.add(i);
  }
  
#ifdef DEBUG_SVABA_BAMWALKER
  std::cerr << "SBW: Final mate regions are:" << std::endl;
  for (auto& i : mate_regions) 
    std::cerr << "    " << i << " read count " << i.count << std::endl;
#endif
  
  // hard cutoff on mate regions TODO make more elegant
  if (mate_regions.size() > 6) {
    sc.logger.log(sc.opts.verbose > 2, true, "...cutting off mate lookups for region ",
		  regions_.at(0), " with too many mate regions of: ", mate_regions.size());
    mate_regions.clear();
  }
}

// bool svabaBamWalker::hasAdapter(const SeqLib::BamRecord& r) const {

//   // keep it if it has indel or unmapped read
//   if (r.MaxDeletionBases() || r.MaxInsertionBases() || !r.InsertSize()) // || !r.NumClip())
//     return false;
  
//   // toss if isize is basically read length (completely overlaping)
//   if (std::abs(r.FullInsertSize() - r.Length()) < 5)
//     return true;

//   // now only consider reads where clip can be explained by isize
//   if (!r.NumClip())
//     return false;

//   // toss it then if isize explans clip
//   int exp_ins_size = r.Length() - r.NumClip(); // expected isize if has adapter
//   if ((exp_ins_size - 6) < std::abs(r.InsertSize()) && (exp_ins_size + 6) > std::abs(r.InsertSize()))
//     return true;

//   std::string seq = r.Sequence();
//   if (seq.find(ILLUMINA_PE_PRIMER_2p0) != std::string::npos)
//     return true;

//   return false;

// }

void svabaBamWalker::RealignDiscordants(svabaThreadUnit& unit) {

   size_t realigned_count = 0;
   size_t realign_attempted = 0;
   std::unordered_set<std::string> bad_discordant;   
   for (auto& r : reads) {
     
     if (!discordantRealigner.ShouldRealign(r))
       continue;

     ++realign_attempted;
     if (realign_attempted % 10000 == 0)
       sc.logger.log(sc.opts.verbose > 3, false, "Realigning read ",
		     r->Brief(), " - ", SeqLib::AddCommas(realign_attempted), " - ",
		     realigned_count);
     
     // modifies the read in place
     if(discordantRealigner.RealignRead(r, unit.bwa_aligner)) {
       ++realigned_count;
       bad_discordant.insert(r->Qname());
     }
   }
   
   // loop through and set DD < 0 for all read-pairs that have a bad discordant
   for (auto& r : reads)
     if (r->GetDD() >= 0 && bad_discordant.count(r->Qname()))
       r->SetDD(DiscordantRealigner::MATE_BAD_DISC);
   
}

int svabaBamWalker::getIsizeCutoff(const std::string& RG) {

  auto cc = isize_cutoff_per_rg.find(RG);
  if (cc != isize_cutoff_per_rg.end())
    return cc->second;

  // not cached yet — look up from learned params
  const auto it = sc.bamStats.find(this->prefix_);

  if (it == sc.bamStats.end()) {
    bool first_time = false;
    {
      std::lock_guard<std::mutex> lk(sc.warned_mtx);
      first_time = sc.warned.insert(this->prefix_).second;
    }
    if (first_time)
      sc.logger.log(true, true, "SBW: Can't find LearnBamParams for ", this->prefix_);
    isize_cutoff_per_rg[RG] = DEFAULT_ISIZE_THRESHOLD;
    return DEFAULT_ISIZE_THRESHOLD;
  }

  const auto rgg = it->second.bam_read_groups.find(RG);
  if (rgg == it->second.bam_read_groups.end()) {
    {
      std::lock_guard<std::mutex> lk(sc.warned_mtx);
      sc.warned.insert(RG);
    }
    isize_cutoff_per_rg[RG] = DEFAULT_ISIZE_THRESHOLD;
    return DEFAULT_ISIZE_THRESHOLD;
  }

  bool is_normal = (!prefix_.empty() && prefix_[0] == 'n');
  double sd_mult = is_normal ? sc.opts.sdDiscCutoffNormal : sc.opts.sdDiscCutoff;
  int cutoff = static_cast<int>(
    rgg->second.isize_median + rgg->second.sd_isize * sd_mult);
  isize_cutoff_per_rg[RG] = cutoff;
  return cutoff;
}

void svabaBamWalker::TagDiscordant(svabaReadPtr& r) {

  std::string RG;
  if (!r->GetZTag("RG", RG))
    RG = "NA";

  int cutoff = getIsizeCutoff(RG);

  // accept as discordant if not FR, has large enough isize, or is inter-chromosomal
  bool weird_orientation = r->PairOrientation() != SeqLib::Orientation::FR;
  if ( weird_orientation ||
       abs(r->FullInsertSize()) >= cutoff ||
       r->Interchromosomal()
       )
    r->dd = 1; // set as discordant

  // not discordant if read or mate in blacklist
  if (sc.blacklist.CountOverlaps(r->AsGenomicRegion()) ||
      sc.blacklist.CountOverlaps(r->AsGenomicRegionMate()) ||
      local_blacklist.CountOverlaps(r->AsGenomicRegion()) ||
      local_blacklist.CountOverlaps(r->AsGenomicRegionMate()))
    r->dd = 0;

  // Discordant-tagging trace. The per-sample isize cutoff is the usual reason a
  // GERMLINE discordant pair is tagged in the tumor but missed in the normal
  // (normal library wider/shifted → higher absolute cutoff despite the lower
  // sd multiplier), which makes a cluster look falsely somatic. This prints the
  // full decision so you can see exactly why dd ended up 0 vs 1 for the normal.
  SVABA_READ_TRACE(r->Qname(),
    "TAGDISCORDANT prefix=" << prefix_
    << " RG=" << RG << " cutoff=" << cutoff
    << " |isize|=" << std::abs(r->FullInsertSize())
    << " orient=" << static_cast<int>(r->PairOrientation())
    << " weird_orient=" << weird_orientation
    << " interchrom=" << r->Interchromosomal()
    << " bl_self="      << (sc.blacklist.CountOverlaps(r->AsGenomicRegion()) > 0)
    << " bl_mate="      << (sc.blacklist.CountOverlaps(r->AsGenomicRegionMate()) > 0)
    << " localbl_self=" << (local_blacklist.CountOverlaps(r->AsGenomicRegion()) > 0)
    << " localbl_mate=" << (local_blacklist.CountOverlaps(r->AsGenomicRegionMate()) > 0)
    << " => dd=" << r->dd);

  return;
}
 
