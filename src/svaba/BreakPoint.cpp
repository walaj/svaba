#include "BreakPoint.h"
#include "SvabaDebug.h"

#include <getopt.h>
#include <iomanip>
#include <cassert>
#include <tuple>
#include <optional>

#include <sstream>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <cctype>

#include "gzstream.h"
#include "SvabaUtils.h"
#include "STCoverage.h"
#include "SvabaOptions.h"

#include "SeqLib/GenomicRegionCollection.h"
#include "SeqLib/GenomicRegion.h"
#include "SeqLib/BamHeader.h"
#include "SeqLib/SeqLibUtils.h"  // rcomplement (in-place reverse-complement)
#include "AlignmentFragment.h"
#include "AlignedContig.h"
#include "SvabaModels.h"
#include "ContigAlignmentScore.h"

// n is the max integer given the int size (e.g. 255). x is string with int
#define INTNSTOI(x,n) std::min((int)n, std::stoi(x));

// Stand-in for an unknown per-end matchlen (BreakPoint hydrated from a
// bps.txt.gz written before the matchlen1/matchlen2 columns existed). Large
// enough that every matchlen gate passes.
static constexpr int UNKNOWN_MATCHLEN = 1 << 20;

static inline std::string to_string(SVType t) {
  switch(t) {
    case SVType::NOTSET:     return "NOTSET";
    case SVType::TSI_LOCAL:  return "TSI_LOCAL";
    case SVType::TSI_GLOBAL: return "TSI_GLOBAL";
    case SVType::ASSMB:      return "ASSMB";
    case SVType::ASDIS:      return "ASDIS";
    case SVType::DSCRD:      return "DSCRD";
    case SVType::INDEL:      return "INDEL";
  }
  return "UNKNOWN_SVTYPE";
}

static inline std::string to_string(SomaticState s) {
  switch(s) {
  case SomaticState::NOTSET:       return "NOTSET";
  case SomaticState::NORMAL_LOD:   return "0";
  case SomaticState::SOMATIC_LOD:  return "1";
  case SomaticState::FAILED:       return "0";
  }
  return "UNKNOWN_SOMATICSTATE";
}

std::ostream& operator<<(std::ostream& out, const BreakPoint::SampleInfo& a) {
  out << " split: " << a.split << " cigar " << a.cigar << " alt " << a.alt << " cov " << a.cov << " disc " << a.disc;
  return out;
}

GenomicRegion BreakPoint::BreakEndAsGenomicRegionLeft() const {
  return b1.gr;
}

GenomicRegion BreakPoint::BreakEndAsGenomicRegionRight() const {
  return b2.gr;
}

bool BreakPoint::isIndel() const {
  if (svtype == SVType::NOTSET)
    throw std::runtime_error("BreakPoint without an svtype");

  return svtype == SVType::INDEL;
}

// SvABA2.0: printDeletionMarksForAlignmentsFile() was removed along with
// AlignedContig::printToAlignmentsFile / alignments.txt.gz. The deletion-
// mark info is available in the r2c TSV via the bps field (per-breakpoint
// span + kind), so downstream viewers can reconstruct the marker
// positions from structured fields rather than parsing ASCII.

HashVector BreakPoint::getBreakEndHashes() {
  HashVector vec;

  assert(!confidence.empty());
  assert(svtype != SVType::NOTSET);
  
  if (svtype != SVType::INDEL)
    return vec;

  if (b1.gr.pos1 > 0) {
    {
      vec.push_back(b1.hash(0));
      vec.push_back(b1.hash(1));
      vec.push_back(b1.hash(-1));
    }
  }

  return vec;
}

BreakPoint::SampleInfo operator+(const BreakPoint::SampleInfo& a1, const BreakPoint::SampleInfo& a2) {

  BreakPoint::SampleInfo a;
  
  a.disc = a1.disc + a2.disc;
  a.split = a1.split + a2.split;
  a.cigar = a1.cigar + a2.cigar;
  a.cigar_near = a1.cigar_near + a2.cigar_near;
  a.cov = a1.cov + a2.cov;
  a.kmer_alt = a1.kmer_alt + a2.kmer_alt; // somatic-safety net kmer reads
  
  // add the reads
  for (auto& i : a1.supporting_reads)
    a.supporting_reads.insert(i);
  for (auto& i : a2.supporting_reads)
    a.supporting_reads.insert(i);
  
  //a.alt = std::max((int)a.supporting_reads.size(), a.cigar);
  
  if (a.supporting_reads.size()) // we have the read names, so do that (non-refilter run)
    a.UpdateAltCounts();
  else // no read names stored, so just get directly
    a.alt = a1.alt + a2.alt;
  
  return a;
}


static constexpr double scale_factor = 10.0;
static std::unordered_map<int, double> ERROR_RATES =
  {{0, scale_factor * 1e-4}, {1, scale_factor * 1e-4},
   {2,  scale_factor * 1e-4}, {3,  scale_factor * 1e-4},
   {4,  scale_factor * 1e-4}, {5, scale_factor * 2e-4},
   {6, scale_factor * 5e-4}, {7, scale_factor * 1e-3},
   {8, scale_factor * 2e-3}, {9, scale_factor * 3e-3},
   {10, scale_factor * 1e-2}, {11, scale_factor * 2e-2},
   {12, scale_factor * 3e-2}};

double __myround(double x) { return std:: floor(x * 10) / 10; }

BreakPoint::BreakPoint(const SvabaSharedConfig* _sc,
		       const AlignmentFragment* left,
		       const AlignmentFragment* right,
		       const AlignedContig* alc
		       ) : sc(_sc) {

  // this is at least of type ASSMB (can upgrade later to ASDIS or TSI)
  svtype = SVType::ASSMB;

  // instantiate the SampleInfo objects for each BAM
  for (auto const& p : sc->prefixes) {
    // if p isn't already present, constructs SampleInfo(this) in-place
    allele.try_emplace(p);
  }

  assert(alc);

  // transfer AlignedContig level information
  seq = alc->m_seq;
  num_align = alc->m_frag_v.size();
  cname = alc->getContigName();

  // SvABA2.0: record the contig length so splitCoverage can reject r2c
  // reads that soft-clip in the middle of the contig (as opposed to at
  // the contig edge, which is a legitimate geometry). m_seq is already
  // in assembly-native orientation. We don't set flipped_on_contig here
  // because SV breakpoints are composed of two AlignmentFragments with
  // independent flip conventions; splitCoverage's m_seq cpos handling
  // for SVs uses the per-fragment cpos set by transferContigAlignmentData.
  contig_len = static_cast<int>(seq.length());

  // set the local alignment
  // int la = 0;
  // alc->m_frag_v[0].m_align->GetIntTag("LA", la);
  // if (la > 0)
  //   local = LocalAlignment::NONVAR_LOCAL_REALIGNMENT;
  
  // set the break coordinates 
  bool isleft = true;
  b1.transferContigAlignmentData(left,    isleft);
  b2.transferContigAlignmentData(right, !isleft);

  // set the insertion / homology 
  set_homologies_insertions();

  // v9: place the junction exactly (needs the reference)
  refineJunction(left, right, alc->ref_genome);

  // set seconary flag
  secondary = left->m_align->SecondaryFlag() ||
    right->m_align->SecondaryFlag();
  
}

// SvABA v8: single-breakend MEI junction -- see BreakPoint.h.
BreakPoint::BreakPoint(const SvabaSharedConfig* _sc,
		       const AlignmentFragment* anchor,
		       bool element_on_right,
		       int clip_len,
		       const AlignedContig* alc) : sc(_sc) {
  svtype = SVType::ASSMB;
  for (auto const& p : sc->prefixes)
    allele.try_emplace(p);
  seq = alc->m_seq;
  num_align = 2;               // conceptually anchor + element
  cname = alc->getContigName();
  contig_len = static_cast<int>(seq.length());
  me_single = true;

  BreakEnd& an = element_on_right ? b1 : b2;
  BreakEnd& vi = element_on_right ? b2 : b1;
  an.transferContigAlignmentData(anchor, element_on_right);
  vi = an;
  vi.gr.strand = an.gr.strand == '+' ? '-' : '+';
  vi.mapq = 0; vi.nm = 0; vi.as = 0; vi.sub = 0;
  vi.matchlen = clip_len;
  vi.contig_conf = 1.0;
  vi.split.clear();
  set_homologies_insertions();
  secondary = anchor->m_align->SecondaryFlag();
}

// make the file string
std::string BreakPoint::junctionKmer(int window) const {
  // Conservative gates — return "." (the documented "no kmer" sentinel)
  // anywhere the data isn't sufficient for a clean window.
  if (window <= 0)    return ".";
  if (imprecise == 1) return ".";       // DSCRD-only / no precise junction
  if (seq.empty())    return ".";       // no backing contig
  if (b1.cpos < 0)    return ".";       // cpos unset

  // cpos_on_m_seq() converts b1.cpos / b2.cpos from BAM/genome-forward
  // coords to assembly-native coords matching `seq` (== m_seq), handling
  // flipped contigs.
  //
  // EXCEPT for indels: the indel constructor sets `seq = r->Sequence()`, the
  // contig in BAM/genome-forward orientation — the same frame b1.cpos is
  // computed in. Converting with cpos_on_m_seq() there mirrored the position
  // on flipped contigs, so the "junction" kmer was plain reference sequence
  // from elsewhere on the contig. The somatic-safety kmer net (KC) then
  // counted ordinary reference reads in the normal as alt support and
  // flipped true somatic indels to germline.
  const auto [c1, c2] = isIndel() ? std::make_pair(b1.cpos, b2.cpos)
                                  : cpos_on_m_seq();
  if (c1 < 0) return ".";
  (void)c2;  // not used here — see comment below for why we center on c1

  // Window definition: half bases ending at c1 + half bases starting at
  // c1+1. For SVs without inserted novel sequence (the common case)
  // c2 == c1+1, so the window is the contiguous junction kmer that
  // split-supporting reads carry verbatim. For indels with an
  // insertion (c2 > c1+1) the right half lands inside the inserted
  // bases — a deliberate compromise: the kmer stays contig-contiguous
  // and still appears in reads that cross the upstream junction.
  const int half  = window / 2;
  const int start = c1 - half + 1;
  const int end   = start + window;       // exclusive

  if (start < 0 || end > static_cast<int>(seq.size())) return ".";
  std::string kmer = seq.substr(start, window);

  // SvABA2.0 v4: canonicalize to side 1's forward-strand spelling,
  // matching the convention enforced for homology / insertion in
  // set_homologies_insertions(). Same signal — `b1.gr.strand == '-'`
  // means frag_left was reverse-aligned, so the m_seq bytes around
  // c1 are reverse-complement relative to side 1's forward reference.
  // Rev-comp here so the stored kmer is what you'd see scanning the
  // reference + strand at side 1's pos. (Functionally a no-op for
  // extract-pairs queries, which search both orientations anyway —
  // but it keeps cols 27, 28, and 53 of bps.txt internally consistent
  // and grep-friendly.)
  if (b1.gr.strand == '-')
    SeqLib::rcomplement(kmer);

  return kmer;
}

// SvABA2 v6: non-filtering sequence annotations — see header doc.
void BreakPoint::setSequenceAnnotations() {

  // poly-A/T MEI signal: longest A- or T-homopolymer run in the inserted
  // novel sequence. Deterministic from `insertion`, so this is safe to
  // (re)compute on every path including refilter.
  poly_a_len = 0;
  int run_a = 0, run_t = 0;
  for (char ch : insertion) {
    run_a = (ch == 'A' || ch == 'a') ? run_a + 1 : 0;
    run_t = (ch == 'T' || ch == 't') ? run_t + 1 : 0;
    if (run_a > poly_a_len) poly_a_len = run_a;
    if (run_t > poly_a_len) poly_a_len = run_t;
  }

  // per-breakend annotation-track overlap. Only (re)compute when a track is
  // loaded; otherwise preserve the parsed-from-file `repeat_anno` so a
  // refilter/tovcf run without --annotation round-trips unchanged.
  if (sc == nullptr || sc->annotation.size() == 0)
    return;

  auto labels_for = [&](const GenomicRegion& gr) -> std::string {
    std::vector<int> idx = sc->annotation.FindOverlappedIntervals(gr, true);
    std::vector<std::string> labs;            // unique, first-seen order
    for (int j : idx) {
      const std::string& l = sc->annotation[j].label;
      if (std::find(labs.begin(), labs.end(), l) == labs.end())
        labs.push_back(l);
    }
    std::string out;
    for (size_t k = 0; k < labs.size(); ++k) { if (k) out += ','; out += labs[k]; }
    return out;
  };

  const std::string l1 = labels_for(b1.gr);
  const std::string l2 = labels_for(b2.gr);
  repeat_anno = (l1.empty() && l2.empty()) ? std::string() : (l1 + "|" + l2);
}

std::string BreakPoint::toFileString(const BamHeader& header) const {
  
  // make sure we already ran scoring
  assert(confidence.length());
  assert(svtype != SVType::NOTSET);
  
  std::string sep = "\t";
  std::stringstream ss;
  
  double max_lod = 0;
  for (const auto&  [_,al] : allele) 
    max_lod = std::max(max_lod, al.LO);
  
  std::string evidence = to_string(svtype);

  std::string somatic_string = "NA";
  std::string somatic_lod_string = "NA";
  for (const auto& [pref,_] : allele) {
    if (pref.at(0) == 'n') { // need to have one normal to call somatic
      somatic_string = to_string(somatic);
      somatic_lod_string = std::to_string(std::min((double)99,LO_s));
    }
  }
  

  //NB: we are adding +1 to the positions here to be consistent
  // with SAM/VCF which is 1-indexed, while we are using 0-indexed
  // positions internally to be consistent with htslib
  ss << b1.gr.ChrName(header) << sep
     << (b1.gr.pos1 +1) << sep
     << b1.gr.strand << sep //1-3
     << b2.gr.ChrName(header) << sep
     << (b2.gr.pos1 +1) << sep
     << b2.gr.strand << sep //4-6
     << ref << sep << alt << sep //7-8
     << getSpan() << sep //9 
     << a.split << sep
     << a.alt << sep << a.cov << sep
     << a.cigar << sep << a.cigar_near << sep    
     << dc.mapq1 << sep << dc.mapq2 << sep
     << dc.ncount << sep << dc.tcount << sep
     << b1.mapq << sep << b2.mapq << sep 
     << b1.nm << sep << b2.nm << sep
     << b1.as << sep << b2.as << sep
     << b1.sub << sep << b2.sub << sep      
     << (homology.length() ? homology : "x") << sep 
     << (insertion.length() ? insertion : "x") << sep
     << (repeat_seq.length() ? repeat_seq : "x") << sep
     << cname << sep
     << num_align << sep 
     << confidence << sep
     << evidence << sep
     << quality << sep
     << secondary << sep
     << somatic_string << sep
     << somatic_lod_string << sep 
     << max_lod << sep 
    //<< pon << sep
    // << (repeat_seq.length() ? repeat_seq : "x") << sep 
     << (rs.length() ? rs : "x") << sep
     << b1.contig_conf << sep
     << b2.contig_conf << sep
    // --- SvABA2.0 additions for refilter round-trip ------------------------
    // Contig-relative breakend positions. -1 sentinel means "not set" (e.g.
    // DSCRD-only breakpoints with no backing contig alignment).
     << b1.cpos << sep
     << b2.cpos << sep
    // Flanking match lengths at each end (drives SHORTALIGNMENT/LOWMATCHLEN).
     << left_match << sep
     << right_match << sep
    // Extent of split-read coverage on the contig (scov1/scov2). Emitted for
    // inspection; DUPREADS now uses unique split-read starts (nsplit_starts),
    // not this footprint span — see score_assembly_only.
     << split_cov_bounds.first << sep
     << split_cov_bounds.second << sep
    // Per-end LocalAlignment enum, serialized as int to keep the parser
    // identity-simple. See BreakPoint.h for enum values (0..3).
     << static_cast<int>(b1.local) << sep
     << static_cast<int>(b2.local) << sep
    // Contig orientation metadata for cpos_on_m_seq() reconstruction.
     << contig_len << sep
     << (flipped_on_contig ? 1 : 0) << sep
    // SvABA2.0: unique BP identifier. Unset (shouldn't happen if
    // SvabaRegionProcessor hooked next_bp_id() properly) emits "."
    // so the column count stays fixed and awk scripts don't skew.
     << (id.empty() ? "." : id) << sep
    // SvABA2.0 v4: 20-mer contig sequence spanning the breakend
    // junction. "." when no precise junction exists (imprecise BPs,
    // discordant-only clusters, or contigs too short to fit the
    // window). When this BP was hydrated from a bps.txt row (refilter
    // / tovcf), `seq` is empty so we prefer the cached parsed value
    // over recomputing — see BreakPoint::junctionKmer() for the rule.
     << (!jxn_kmer.empty() ? jxn_kmer : junctionKmer(20))
    // SvABA2.0 v5: discordant-cluster id as its own column. Prefer the live
    // cluster (dc.ID()); on a hydrated BP (live dc gone) prefer the parsed
    // cache; "." when this BP has no associated discordant cluster (e.g.
    // pure-assembly ASSMB, or an indel).
     << sep
     << (!dc.ID().empty() ? dc.ID()
                          : (!disc_cluster.empty() ? disc_cluster : "."))
    // SvABA2 v6: per-breakend annotation-track overlap ("b1|b2"), then the
    // poly-A/T MEI run length. Both ':'-free so the parser's colon-test for
    // trailing core columns still distinguishes them from per-sample blocks.
     << sep << (repeat_anno.empty() ? "." : repeat_anno)
     << sep << poly_a_len
    // SvABA2 v7: per-end contig-alignment match length (cols 57-58). Read by
    // the refilter re-scorer's matchlen / AS-fraction gates; -1 = unset
    // (indels, DSCRD-only).
     << sep << b1.matchlen
     << sep << b2.matchlen
    // SvABA v8: mobile-element insertion annotation (cols 59-60)
     << sep << (me_info.empty() ? "." : me_info)
     << sep << (me_event.empty() ? "." : me_event)
    // v9: alignment-overlap homology when it differs from the exact one (col 61)
     << sep << (homology_ne.empty() ? "x" : homology_ne);

  for (const auto& [_,al] : allele)
    ss << sep << al.toFileString(svtype);
  
  return ss.str();
  
}

// make the file string
std::string BreakPoint::printSimple(const SeqLib::BamHeader& h) const {
  
  std::stringstream out;

  // make sure we set everything forthis
  assert(svtype != SVType::NOTSET);
  assert(!cname.empty());
  assert(b1.gr.chr >= 0);
  assert(svtype == SVType::DSCRD || b1.nm >= 0);
  assert(svtype == SVType::DSCRD || b2.nm >= 0);  
  assert(svtype == SVType::DSCRD || b1.as >= 0);
  assert(svtype == SVType::DSCRD || b2.as >= 0);  
    
  if (svtype == SVType::INDEL) {
    out << ">" << (insertion.size() ? "INS: " : "DEL: ") << getSpan() << " " << 
      b1.gr.ToString(h) << " " << cname;
    for (const auto& [pref, al] : allele)
      out << " " << pref << ":" << al.split;  
  } else {
    out << ": " << b1.gr.PointString(h) << " to " << b2.gr.PointString(h) << " SPAN " << getSpan() << " " << cname;
    for (const auto& [pref, al] : allele)
      out << " " << pref << ":" << al.split;  
  }
  
  return out.str();
  
}
  

/*std::ostream& operator<<(std::ostream& out, const BreakPoint& b) {
  
  if (b.isindel) {
	out << ">" << (b.insertion.size() ? "INS: " : "DEL: ") << b.getSpan() << " " << 
	  b.b1.gr << " " << b.cname << " " << b.evidence;
	//<< " T/N split: " << b.t.split << "/" << b.n.split << " T/N cigar: " 
          //  << b.t.cigar << "/" << b.n.cigar << " T/N Cov " << b.t.cov << "/" << b.n.cov << " DBSNP: " << rs_t;
	for (auto& i : b.allele)
	  out << " " << i.first << ":" << i.second.split;  
      } else {
	out << ": " << b.b1.gr.PointString() << " to " << b.b2.gr.PointString() << " SPAN " << b.getSpan() << " " << b.cname << " " << b.evidence;
	//<< " T/N split: " << b.t.split << "/" << b.n.split << " T/N disc: " 
	  //  << b.dc.tcount << "/" << b.dc.ncount << " " << b.evidence;
	for (auto& i : b.allele)
	  out << " " << i.first << ":" << i.second.split;  
      }
      
      return out;
      


      }*/

void BreakPoint::splitCoverage(svabaReadPtrVector& bav) {

  // dummy left-most and right-most positions that have an
  // overlapping read2contig alignment
  split_cov_bounds = {std::numeric_limits<int>::max(), -1};

  // SvABA2: unique genomic start positions of credited split reads. Duplicate
  // reads share a start; independent molecules don't. Drives the DUPREADS gate.
  std::unordered_set<int> split_starts;
  
  // track if first and second mate covers same split. fishy and remove them both
  std::unordered_map<std::string, bool> qname_and_num;
  
  // keep track of which reads already added
  std::unordered_set<std::string> qnames;
  
  // keep track of reads to reject
  std::set<std::string> reject_qnames;
  
  // keep track of which SR tags are valid splits
  std::unordered_set<std::string> valid_reads;
  
  // SvABA2.0: b1.cpos/b2.cpos are in BAM/genome-forward coordinates, but
  // the r2c CIGARs and this_r2c.start_on_contig/end_on_contig that we
  // compare against below are in assembly-native / m_seq coordinates.
  // For reverse-aligned contigs these are mirror images and the old code
  // counted reads at the mirror position as "supporting". Use the m_seq
  // cpos pair everywhere we compare against r2c in this function.
  const auto [m_b1_cpos, m_b2_cpos] = cpos_on_m_seq();

  // SvABA2.0 (v3): homlen is no longer used as a gate input. The old
  // logic required both_split when homlen > 0 and one_split only when
  // homlen == 0. That wiped out legitimate spanning reads when the
  // junction sat inside a long homology region (a common failure mode
  // for repeat-junction LOH events — tumor looked clean because all
  // its split reads fell inside the homology and got rejected).
  // The comparative r2c-vs-native score gate (with per-sample margin)
  // replaces it: in a long-homology junction, neither alignment wins
  // decisively, so such reads fail the gate on their own without
  // special-casing — no "both_split" complication needed.

  // Library-artifact QC (2.6.0): which samples get the strict crediting rule.
  // The rule follows the READ's source BAM (j->Prefix()), not the contig: one
  // contig is scored against every BAM, and each read is judged by the rules of
  // the BAM it came from. Strict = BAM flagged high-chimeric, SV (not indel),
  // and the sample is a tumor. A flagged NORMAL keeps the lenient rule when a
  // tumor is present, because fewer normal ALT reads would turn germline
  // events into somatic calls; with no tumor in the run, flagged normals are
  // strict too.
  std::unordered_set<std::string> strict_samples;
  if (sc && sc->opts.artifactAdjust && num_align > 1) {
    bool any_tumor = false;
    for (const auto& [pref, lp] : sc->bamStats)
      if (!pref.empty() && pref[0] == 't') { any_tumor = true; break; }
    for (const auto& [pref, lp] : sc->bamStats)
      if (lp.high_chimeric && !pref.empty() && (pref[0] == 't' || !any_tumor))
        strict_samples.insert(pref);
  }

  // loop all of the read to contig alignments for this contig
  for (const auto& j : bav) {

    r2c this_r2c = j->GetR2C(cname);
    const bool strict = !strict_samples.empty() && strict_samples.count(j->Prefix());
    SVABA_READ_TRACE(j->Qname(), "SPLIT_COV enter contig=" << cname
                << " r2c_start=" << this_r2c.start_on_contig
                << " r2c_end=" << this_r2c.end_on_contig
                << " r2c_rc=" << this_r2c.rc
                << " r2c_cigar=" << this_r2c.cig
                << " r2c_nm=" << this_r2c.nm
                << " b1_cpos=" << m_b1_cpos << " b2_cpos=" << m_b2_cpos
                << " num_align=" << num_align);

    bool read_should_be_skipped = false;

    // Strict rule: in a chimera-rich BAM a supplementary record is the minor
    // piece of a chimeric read. Its native alignment is mostly clipped, so it
    // beats the r2c-vs-native gate almost for free and lands wherever the
    // contig shares a repeat with it. Count primary records only. (Ablation on
    // osteo7, Nov 2026: this alone removed every residual false somatic SV;
    // adding aligned-fraction / anchor / score-margin conditions removed no
    // more and cost real reads.)
    if (strict && j->SupplementaryFlag()) {
      read_should_be_skipped = true;
      SVABA_READ_TRACE(j->Qname(), "SPLIT_COV STRICT SKIP supplementary contig=" << cname);
    }

    // SvABA2.0: principled "r2c better than native" gate.
    //
    // The fundamental requirement for a read to support a variant is that
    // the read-to-contig (r2c) alignment must be a *better* explanation
    // of the read than the read-to-reference alignment that BWA-MEM gave
    // it in the input BAM. If both alignments are equally clean (the
    // classic "duplicated reference" trap, where a repeat lets BWA align
    // the read to a paralogous copy with no clips and no NM, while the
    // r2c is also clean because the contig was assembled from the same
    // sequence), then the contig provides no extra explanatory power and
    // the read should *not* count as a variant supporter.
    //
    // svaba::readAlignmentScore() (defined in ContigAlignmentScore.h) is
    // an SV-focused score that heavily penalizes soft-clips and counts
    // edit distance, so e.g.
    //
    //   80M70S NM=0 -> aligned_bp 80, clip_bp 70 -> score   10
    //   150M   NM=0 -> aligned_bp 150           -> score  150
    //   90M60S NM=0 ->                          -> score   30
    //   75M5I70M NM=5 -> aligned_bp 150, NM 5   -> score  140
    //
    // and the gate is a strict r2c > native comparison.
    //
    // This replaces an earlier hard cap on non-edge soft-clip length:
    // the score-based comparison is more principled (it lets big edge
    // clips be fine when the native alignment is also bad, and rejects
    // small interior indels in r2c when the native alignment is actually
    // clean) and works for both interior and edge clip cases without
    // needing separate tumor/normal thresholds.
    //
    // Guard only on the r2c CIGAR being populated; if it isn't, there's
    // nothing to score and we let the downstream checks decide.
    //
    // Compile-time kill-switch: `SVABA_R2C_NATIVE_GATE` (SvabaOptions.h).
    // When set to 0, this entire block is elided — reads are no longer
    // compared r2c-vs-native and the old "any r2c-spanning read credits"
    // behavior returns. Reintroduces the homology-trap false-positive
    // somatic bug; flip only to measure the gate's CPU cost. See the
    // macro's doc comment in SvabaOptions.h.
#if SVABA_R2C_NATIVE_GATE
    if (this_r2c.cig.size() > 0) {
      // r2c side: use the cached NM on this_r2c (filled in r2c::AddAlignment).
      // The r2c is computed against the *corrected* read sequence.
      const double r2c_score =
        svaba::readAlignmentScore(this_r2c.cig, this_r2c.nm);

      // Native side: STRONGLY prefer the corrected-read realignment that
      // SvabaRegionProcessor stashed on the svabaRead. That comparison is
      // apples-to-apples: same corrected sequence and same svaba-internal
      // BWA-MEM parameters as the r2c step. Falling back to the original
      // input-BAM CIGAR/NM is a last resort (e.g. for reads with
      // to_assemble == false that never went through correction) and is
      // expected to be biased: pre-correction NM includes sequencing
      // errors that BFC would have fixed, which inflates native edit
      // distance and lets r2c look artificially "better".
      SeqLib::Cigar native_cig;
      int32_t       native_nm = -1;
      if (j->corrected_native_cig.size() > 0) {
        native_cig = j->corrected_native_cig;
        native_nm  = j->corrected_native_nm;
      } else {
        native_cig = j->GetCigar();
        j->GetIntTag("NM", native_nm);
      }

      // If neither path produced a usable native CIGAR, fall back to the
      // read length as a conservative perfect-native upper bound. This
      // prevents a read with no recoverable native alignment from
      // auto-passing the gate just because native_score defaulted to 0.
      double native_score = svaba::readAlignmentScore(native_cig, native_nm);
      if (native_cig.size() == 0) {
        native_score = static_cast<double>(j->Length());
      }

      // SvABA2.0 (v3.1): strict greater-than gate, no percentage margin.
      // r2c must beat native — ties don't credit the read. Both tumor
      // and normal use margin=0.
      //
      // v3 originally had a 10% margin for tumor reads to filter
      // junction-homology borderline cases, but this was read-length-
      // dependent and killed real small indels (1bp del on 150bp read =
      // only 4.9% improvement, impossible to clear 10%; on 250bp read
      // only 2.9%, can't even clear 3%). Junction-homology cases where
      // both samples credit borderline reads equally are handled
      // correctly by the downstream LOD model (similar split support
      // in both → low somlod → not somatic).
      const double margin = j->Tumor() ? T_R2C_MIN_MARGIN : N_R2C_MIN_MARGIN;
      const double threshold = native_score * (1.0 + margin);
      if (r2c_score <= threshold) {
        read_should_be_skipped = true;
        SVABA_TRACE(cname, "TP8 r2c<=native SKIP read=" << j->UniqueName()
                    << " r2c=" << r2c_score << " native=" << native_score
                    << " threshold=" << threshold << " margin=" << margin
                    << " tumor=" << j->Tumor());
        SVABA_READ_TRACE(j->Qname(), "SPLIT_COV TP8 SKIP r2c<=native"
                    << " contig=" << cname
                    << " r2c_score=" << r2c_score << " native_score=" << native_score
                    << " threshold=" << threshold << " margin=" << margin
                    << " tumor=" << j->Tumor()
                    << " r2c_cigar=" << this_r2c.cig
                    << " native_cigar=" << native_cig
                    << " r2c_nm=" << this_r2c.nm << " native_nm=" << native_nm);
      } else {
        SVABA_TRACE(cname, "TP8 r2c>native PASS read=" << j->UniqueName()
                    << " r2c=" << r2c_score << " native=" << native_score
                    << " threshold=" << threshold);
        SVABA_READ_TRACE(j->Qname(), "SPLIT_COV TP8 PASS r2c>native"
                    << " contig=" << cname
                    << " r2c_score=" << r2c_score << " native_score=" << native_score
                    << " r2c_cigar=" << this_r2c.cig
                    << " native_cigar=" << native_cig
                    << " r2c_nm=" << this_r2c.nm << " native_nm=" << native_nm);
      }
    }
#endif  // SVABA_R2C_NATIVE_GATE

    if (num_align == 1) {

      std::vector<int> del_breaks;
      std::vector<int> ins_breaks;

      // SvABA2.0: pos must be in *absolute contig* (m_seq / r2c) coordinates
      // because we compare it below against m_b1_cpos / m_b2_cpos, which are
      // also absolute contig coordinates (cpos_on_m_seq() handles the flip).
      // The previous code initialized pos = 0, which made it relative to the
      // start of this read's CIGAR, so for any read that didn't start at
      // contig position 0 the indel-at-variant-location check could never
      // fire. That allowed the "mirror indel" failure mode through:
      // a REF-supporting read whose r2c CIGAR has an inserted/deleted base
      // exactly at the variant locus (because the contig itself carries the
      // mirror indel) was being credited as variant-supporting.
      int pos = this_r2c.start_on_contig;

      // if this is a nasty repeat, don't trust non-perfect alignmentx on r2c alignment
      // if (checkHomopolymer(j->Sequence()))
      // 	read_should_be_skipped = true;

      // loop through r2c cigar and see positions
      for(auto& i : this_r2c.cig) {

	if (i.Type() == 'D')
	  del_breaks.push_back(pos);
	else if (i.Type() == 'I')
	  ins_breaks.push_back(pos);

	// update position on contig
	if (i.ConsumesReference())
	  pos += i.Length(); // update position on contig

      }

      size_t buff = std::max((size_t)3, repeat_seq.length() + 3);
      // SvABA2.0: the old test was `i > X-buff || i < X+buff`, which is a
      // tautology (for any i, one side is always true), so it would
      // reject every read with any D or I in its r2c CIGAR. The intent
      // is: reject the read if one of its r2c indels lands *at* the
      // breakpoint position +/- buff (indicating its r2c alignment is
      // fishy right at the junction we care about). Use AND. We also
      // check both b1 and b2 so deletions/insertions landing on either
      // side of the (potentially homologous) junction window are caught.
      //
      // NB: copy the structured-binding values (m_b1_cpos, m_b2_cpos) into
      // plain ints before the lambda. Capturing structured bindings is a
      // C++20 extension; svaba builds at C++17 so we'd otherwise warn on
      // -Wc++20-extensions.
      const int b1c    = m_b1_cpos;
      const int b2c    = m_b2_cpos;
      const int ibuff  = static_cast<int>(buff);
      auto near_break = [b1c, b2c, ibuff](int p) {
        return (p >= b1c - ibuff && p <= b1c + ibuff) ||
               (p >= b2c - ibuff && p <= b2c + ibuff);
      };
      for (auto& i : del_breaks) if (near_break(i)) {
        read_should_be_skipped = true;
        SVABA_TRACE(cname, "TP9 r2c DEL near break SKIP read=" << j->UniqueName()
                    << " del_pos=" << i << " b1c=" << b1c << " b2c=" << b2c << " buff=" << ibuff);
        SVABA_READ_TRACE(j->Qname(), "SPLIT_COV TP9 SKIP r2c DEL near break"
                    << " contig=" << cname
                    << " del_pos=" << i << " b1_cpos=" << b1c << " b2_cpos=" << b2c << " buff=" << ibuff);
      }
      for (auto& i : ins_breaks) if (near_break(i)) {
        read_should_be_skipped = true;
        SVABA_TRACE(cname, "TP9 r2c INS near break SKIP read=" << j->UniqueName()
                    << " ins_pos=" << i << " b1c=" << b1c << " b2c=" << b2c << " buff=" << ibuff);
        SVABA_READ_TRACE(j->Qname(), "SPLIT_COV TP9 SKIP r2c INS near break"
                    << " contig=" << cname
                    << " ins_pos=" << i << " b1_cpos=" << b1c << " b2_cpos=" << b2c << " buff=" << ibuff);
      }
    }

    if (read_should_be_skipped) {  // default is r2c does not support var, so don't amend this_r2c
      SVABA_READ_TRACE(j->Qname(), "SPLIT_COV SKIPPED (gate failed) contig=" << cname);
      continue;
    }

    // get read ID
    std::string sample_id = j->Prefix(); //substr(0,4); // maybe just make this prefix
    std::string sr = j->UniqueName();

    // SvABA2.0 (v3): small fixed buffer past each breakend on the
    // contig. The repeat_seq.length() padding on the older code was
    // part of the homology-era logic and is dropped — the comparative
    // r2c-vs-native score gate (with per-sample margin) now handles
    // tandem-repeat ambiguity on its own: when a short indel at the
    // junction can equally well live anywhere in a tandem repeat,
    // r2c and native both fit equivalently and neither wins.
    int this_tbuff = T_SPLIT_BUFF;
    int this_nbuff = N_SPLIT_BUFF;

    // SvABA v8: an MEI junction's element side is shared with every copy of
    // the element (and its poly-A with every poly-A tract), so a read reaching
    // only a few bases past the junction into the anchor can come from
    // anywhere. Require kMeiAnchorOverlap bp on the anchor side (contig-left
    // for me_side 2, contig-right for me_side 1).
    constexpr int kMeiAnchorOverlap = 20;
    const int buff = j->Tumor() ? this_tbuff : this_nbuff;
    const int lbuff = me_side == 2 ? kMeiAnchorOverlap : buff;
    const int rbuff = me_side == 1 ? kMeiAnchorOverlap : buff;
    int rightbreak1 = m_b1_cpos + rbuff; // read must extend this far right of break1
    int leftbreak1  = m_b1_cpos - lbuff; // read must extend this far left of break1
    int rightbreak2 = m_b2_cpos + rbuff;
    int leftbreak2  = m_b2_cpos - lbuff;

    std::string contig_qname; // for sanity checking
    // get the alignment position on contig
    int pos = this_r2c.start_on_contig;
    int te  = this_r2c.end_on_contig;

    int rightend = te;
    int leftend  = pos;
    bool issplit1 = (leftend <= leftbreak1) && (rightend >= rightbreak1);
    bool issplit2 = (leftend <= leftbreak2) && (rightend >= rightbreak2);

    bool one_split  = issplit1 || issplit2;
    SVABA_TRACE(cname, "TP10 span check read=" << j->UniqueName()
                << " leftend=" << leftend << " rightend=" << rightend
                << " b1_cpos=" << m_b1_cpos << " b2_cpos=" << m_b2_cpos
                << " issplit1=" << issplit1 << " issplit2=" << issplit2
                << " one_split=" << one_split);
    SVABA_READ_TRACE(j->Qname(), "SPLIT_COV TP10 span check"
                << " contig=" << cname
                << " leftend=" << leftend << " rightend=" << rightend
                << " b1_cpos=" << m_b1_cpos << " b2_cpos=" << m_b2_cpos
                << " lbreak1=" << leftbreak1 << " rbreak1=" << rightbreak1
                << " lbreak2=" << leftbreak2 << " rbreak2=" << rightbreak2
                << " issplit1=" << issplit1 << " issplit2=" << issplit2
                << " one_split=" << one_split
                << " tumor=" << j->Tumor());
    // SvABA2.0 (v3): previously we required both_split when homlen > 0
    // (tumor *or* normal) and one_split only when homlen == 0. That
    // gate threw out legitimate split-supporters inside long junction
    // homology regions (a common LOH false-somatic pattern). The
    // principled replacement is the per-sample-prefix r2c > native
    // score gate (applied above, before this read ever reaches the
    // valid check). If a read makes it here, its r2c alignment is
    // strictly better than its native alignment (by the tumor margin
    // for t*** reads, strictly greater for n*** reads). So we only
    // need to confirm the read actually spans at least one breakend
    // on the contig — i.e. it's a "split" in the physical sense of
    // crossing a junction — and then credit it.
    //
    // Note: the giant insertion case is subsumed by this rule too — a
    // large insertion usually means one_split on at least one side.
    bool valid = one_split;

    // check that deletion (in read to contig coords) doesn't cover break point
    size_t p = pos; // move along on contig, starting at first non-clipped base
    for (SeqLib::Cigar::const_iterator c = this_r2c.cig.begin(); c != this_r2c.cig.end(); ++c) {
      if (c->Type() == 'D') {
	if ( (p >= leftbreak1 && p <= rightbreak1) || (p >= leftbreak2 && p <= rightbreak2) ) {
	  read_should_be_skipped = true;
	  SVABA_TRACE(cname, "TP11 r2c DEL covers break SKIP read=" << j->UniqueName()
	              << " del_pos=" << p << " lb1=" << leftbreak1 << " rb1=" << rightbreak1
	              << " lb2=" << leftbreak2 << " rb2=" << rightbreak2);
	  SVABA_READ_TRACE(j->Qname(), "SPLIT_COV TP11 SKIP r2c DEL covers break"
	              << " contig=" << cname
	              << " del_pos=" << p);
	}
      }
      if (c->ConsumesReference()) // if it moves it along the contig
	p += c->Length();
    }
    
    // add the split reads for each end of the break
    // a read is split if it is spans both break ends for tumor, one break end for normal (to
    // be more sensitive to germline) and if it spans both ends for deletion (should be next to 
    // each other), or one end for insertions larger than 10, or this is a complex breakpoint
    
    if (!valid) {
      SVABA_READ_TRACE(j->Qname(), "SPLIT_COV NOT CREDITED (failed span check)"
                  << " contig=" << cname << " one_split=" << one_split
                  << " read_should_be_skipped=" << read_should_be_skipped);
    }

    if (valid) {
      std::string qn = j->Qname();
      
      
      // if read seen and other read was other mate, then reject
      if (num_align > 1 && qname_and_num.count(qn) && qname_and_num[qn] != j->FirstFlag()) {
	
	// need to reject all reads of this qname
	// because we saw both first and second in pair hit same split
	
	// 2023 - turning this off -- why? Beacuse for very short
	// insert size distributions, this can still be possible
	//reject_qnames.insert(qn);
	
      } else {
	
	// if haven't seen this read, add here. If have, then dont because want to avoid re-setting first/second convention
	// e.g. if we see a split read with first designation, we want to reject all reads with same qname if at any time
	// we see one with second mate designation. If we don't have this conditional, we can get fooled if the order is 
	// 1, 2, 1
	if (!qname_and_num.count(qn)) 
	  qname_and_num[qn] = j->FirstFlag();
	
	// this is a valid read
	this_r2c.supports_var = true;
	valid_reads.insert(sr);
	SVABA_TRACE(cname, "TP10+ CREDITED read=" << sr
	            << " sample=" << sample_id << " tumor=" << j->Tumor());
	SVABA_READ_TRACE(j->Qname(), "SPLIT_COV CREDITED as variant supporter"
	            << " contig=" << cname << " sample=" << sample_id
	            << " tumor=" << j->Tumor()
	            << " issplit1=" << issplit1 << " issplit2=" << issplit2);
	
	// how much of the contig do these span
	// for a given read QNAME, get the coverage that
	split_cov_bounds.first = std::min(split_cov_bounds.first, pos);
	split_cov_bounds.second = std::max(split_cov_bounds.second, te);
	// unique source-fragment count: PCR/optical duplicates share a genomic
	// start; independent molecules don't. (Marked dups are already dropped at
	// intake; this catches un-marked ones for the DUPREADS gate.)
	//
	// Use the UNCLIPPED 5' end (strand-aware, as duplicate marking does),
	// not Position(). Reads that cross a junction whose far side doesn't map
	// (e.g. a mobile-element insertion, or any one-sided junction) are
	// soft-clipped there, so every read with the clip on its left starts at
	// the junction itself: Position() made them look like one molecule and
	// sent real calls to DUPREADS. Unclipped starts differ per fragment.
	{
	  int us = j->Position();
	  const SeqLib::Cigar cg = j->GetCigar();
	  if (j->MappedFlag() && cg.size()) {
	    if (!j->ReverseFlag()) {
	      if (cg.front().Type() == 'S') us -= static_cast<int>(cg.front().Length());
	    } else {
	      us = j->PositionEnd();
	      if (cg.back().Type() == 'S') us += static_cast<int>(cg.back().Length());
	      us = -us - 1;   // keep the strands apart
	    }
	  }
	  split_starts.insert(us);
	}
      }
    }
    
    // update the counters for each break end
    if (issplit1 && valid)
      ++b1.split[sample_id];
    if (issplit2 && valid)
      ++b2.split[sample_id];	
    
    // add r2c back, but as amended
    //j.AddR2C(cname, this_r2c);

  } // end read loop

  // unique split-read source-fragment count for the DUPREADS gate
  nsplit_starts = static_cast<int>(split_starts.size());
  split_start_set = std::move(split_starts);

    // process valid reads
  for (auto& i : bav) {
    
    r2c this_r2c = i->GetR2C(cname);
    if (valid_reads.count(i->UniqueName())) {
      
      std::string qn = i->Qname();
      if (qnames.count(qn))
	continue; // don't count support if already added and not a short event
      // check that it's not a bad 1, 2 split
      if (reject_qnames.count(qn)) {
	this_r2c.supports_var = false;
	i->AddR2C(cname, this_r2c); // update that this actually does not support
	continue; 
      }
      
      reads.push_back(i);
      
      // keep track of qnames of split reads
      qnames.insert(qn);
      auto prefix = i->Prefix();
      if (auto it = allele.find(prefix); it != allele.end()) {
	auto& sample = it->second;
	sample.supporting_reads.insert(i->UniqueName());
	++sample.split;
      } else {
	throw std::runtime_error("SampleInfo not instantiated with this bam prefix: " + prefix);
      }      
    }
  }
  
  // adjust the alt count
  for (auto& [_,al] : allele) {
    al.UpdateAltCounts();
  }

#ifdef SVABA_TRACING
  {
    int total_split = 0;
    for (const auto& [pref,al] : allele)
      total_split += al.split;
    SVABA_TRACE(cname, "TP_SPLIT_SUMMARY total_split=" << total_split
                << " reads.size=" << reads.size()
                << " valid_reads=" << valid_reads.size()
                << " per_sample:");
    for (const auto& [pref,al] : allele) {
      SVABA_TRACE(cname, "  " << pref << ": split=" << al.split
                  << " alt=" << al.alt << " cov=" << al.cov);
    }
  }
#endif

}

void BreakPoint::checkBlacklist(GRC &grv) {
  // an MEI's element-side breakend is an arbitrary reference copy of the
  // element (often in a blacklisted repeat); only the insertion site counts
  const bool chk1 = me_side != 1, chk2 = me_side != 2;
  if ((chk1 && grv.CountOverlaps(b1.gr)) || (chk2 && grv.CountOverlaps(b2.gr))) {
    confidence = "BLACKLIST";
    SVABA_TRACE(cname, "TP14 BLACKLIST hit");
  }
}

void BreakPoint::set_homologies_insertions() {
  try {
    if (b1.cpos > b2.cpos)
      homology = seq.substr(b2.cpos, b1.cpos-b2.cpos);
    else if (b2.cpos > b1.cpos)
      insertion = seq.substr(b1.cpos, b2.cpos-b1.cpos);

    // SvABA2.0 v4: canonicalize to side 1's forward-strand spelling.
    //
    // `seq` is m_seq — the contig as the assembler emitted it, with no
    // inherent strand. When BWA aligns the contig and reports the left
    // fragment with ReverseFlag=true, the bytes of m_seq covering that
    // fragment's region are the reverse-complement of side 1's forward-
    // strand reference. The homology / insertion bytes we just sliced
    // sit at the junction inside that region, so they inherit the same
    // orientation.
    //
    // BreakEnd::transferContigAlignmentData (isleft=true branch, line
    // ~880) sets `b1.gr.strand = ReverseFlag ? '-' : '+'` directly, so
    // `b1.gr.strand == '-'` is exactly the "frag_left was reverse-
    // aligned" signal. Reverse-complement to canonicalize.
    //
    // After this the stored homology/insertion is always the spelling
    // you'd see scanning the reference forward strand at side 1.
    // Downstream consumers (extract-pairs queries, bps_explorer,
    // tovcf's INFO/HOMSEQ + INFO/INSSEQ) get a single unambiguous
    // representation regardless of which way the contig happened to
    // come off the assembler. For SVs where both ends share a strand
    // (deletions, tandem dups, simple inversions where contig aligns
    // forward) this is a no-op; the fix kicks in for SVs where the
    // contig was reverse-aligned to side 1.
    if (b1.gr.strand == '-') {
      if (!homology.empty())  SeqLib::rcomplement(homology);
      if (!insertion.empty()) SeqLib::rcomplement(insertion);
    }
  } catch (...) {
    std::cerr << "cname: " << cname << " b1.cpos " << b1.cpos << " b2.cpos " << b2.cpos << " seq.length " << seq.length() << std::endl;
    std::cerr << "Caught error with contig on global-getBreakPairs: " << cname << std::endl;
    std::cerr << b1.cpos << " " << b2.cpos << " seq.length() " << seq.length() << " num_align " << num_align << std::endl;
  }
}

// v9 junction refinement. The two contig fragments are aligned independently,
// so where they overlap on the contig the overlap is whatever the aligner's
// scoring let through (imperfect homology included), and where the aligner
// clipped a fragment at a SNP near the junction the bases in between are
// reported as an insertion. Here the junction is re-placed base by base: with
// the left fragment covering contig [.., k) and the right one [k, ..), the cost
// of k is the number of contig bases that mismatch the reference they are
// assigned to (each fragment continued without gaps from its last / first
// aligned base). The exact homology is the longest run of k at the minimum
// cost; per the svaba convention the left breakend then sits at the right end
// of that run and the right breakend at its left end.
void BreakPoint::refineJunction(const AlignmentFragment* left, const AlignmentFragment* right,
                                const SeqLib::RefGenome* ref) {
  static const int kMaxGap = 30;      // longest uncovered stretch we try to close
  static const int kMinGapMatch = 6;  // matched bases needed to close one (1 mismatch allowed)
  static const int kMaxExtend = 300;

  if (!ref || !left || !right || seq.empty() || b1.cpos < 0 || b2.cpos < 0)
    return;
  const int n = static_cast<int>(seq.length());
  const int eL = b1.cpos;   // left fragment covers contig [.., eL)
  const int sR = b2.cpos;   // right fragment covers contig [sR, ..)
  if (eL <= 0 || eL > n || sR < 0 || sR >= n)
    return;

  // ungapped runs next to the junction (contig orientation)
  auto edge_run = [](const AlignmentFragment* f, bool last) {
    const auto cig = f->flipped ? f->m_align->GetReverseCigar() : f->m_align->GetCigar();
    int run = 0;
    for (const auto& c : cig)
      if (c.Type() == 'M') { run = c.Length(); if (!last) break; }
    return run;
  };
  const int runL = edge_run(left, true);
  const int runR = edge_run(right, false);
  const int ov = eL - sR;             // > 0 overlap, < 0 gap
  if (ov > runL || ov > runR || -ov > kMaxGap)
    return;

  const int dL = b1.gr.strand == '+' ? 1 : -1;  // reference direction as the contig index grows
  const int dR = b2.gr.strand == '-' ? 1 : -1;
  const int lo_min = std::max(0, std::max(eL - runL, std::min(eL, sR) - kMaxExtend));
  const int hi_max = std::min(n, std::min(sR + runR, std::max(eL, sR) + kMaxExtend));
  if (lo_min >= hi_max)
    return;

  // reference bases under contig [lo_min, hi_max) for each side's ungapped continuation
  auto fetch = [&](const BreakEnd& b, int anchor_c, int d, std::string& out) {
    const int g_a = b.gr.pos1 + d * (lo_min - anchor_c);
    const int g_b = b.gr.pos1 + d * (hi_max - 1 - anchor_c);
    const int g0 = std::min(g_a, g_b), g1 = std::max(g_a, g_b);
    if (g0 < 0) return false;
    try {
      out = ref->QueryRegion(sc->header.IDtoName(b.gr.chr), g0, g1);
    } catch (...) { return false; }
    if (static_cast<int>(out.length()) != g1 - g0 + 1) return false;
    for (auto& ch : out) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    if (d < 0) SeqLib::rcomplement(out);   // now indexed by contig position - lo_min
    return true;
  };
  std::string refL, refR;
  if (!fetch(b1, eL - 1, dL, refL) || !fetch(b2, sR, dR, refR))
    return;
  auto mL = [&](int i) { return std::toupper(static_cast<unsigned char>(seq[i])) != refL[i - lo_min]; };
  auto mR = [&](int i) { return std::toupper(static_cast<unsigned char>(seq[i])) != refR[i - lo_min]; };

  // frame check: the aligned bases just outside the junction must agree with
  // the reference, otherwise the coordinate model above does not hold here
  {
    int bad = 0, tot = 0;
    for (int i = std::max(lo_min, std::min(eL, sR) - 12); i < std::min(eL, sR); ++i, ++tot) bad += mL(i);
    for (int i = std::max(eL, sR); i < std::min(hi_max, std::max(eL, sR) + 12); ++i, ++tot) bad += mR(i);
    if (tot >= 8 && bad * 4 > tot)
      return;
  }

  // best placement over [lo, hi]
  auto best_run = [&](int lo, int hi, int& k0, int& k1) {
    int cost = 0;
    for (int i = lo; i < hi; ++i) cost += mR(i);        // k = lo: right covers everything
    int best = cost, cur0 = lo, b0 = lo, b1_ = lo, bestlen = -1;
    std::vector<int> costs(hi - lo + 1);
    costs[0] = cost;
    for (int k = lo + 1; k <= hi; ++k) {
      cost += mL(k - 1) - mR(k - 1);
      costs[k - lo] = cost;
      best = std::min(best, cost);
    }
    for (int k = lo; k <= hi; ++k) {
      if (costs[k - lo] != best) { cur0 = k + 1; continue; }
      if (k - cur0 > bestlen) { bestlen = k - cur0; b0 = cur0; b1_ = k; }
    }
    k0 = b0; k1 = b1_;
    return best;
  };

  int lo = std::min(eL, sR), hi = std::max(eL, sR);
  if (ov < 0) {
    // an uncovered stretch: close it only when it reads as reference with at
    // most one mismatch; otherwise it stays an insertion
    int k0, k1;
    const int m = best_run(lo, hi, k0, k1);
    if (m > 1 || (hi - lo) - m < kMinGapMatch)
      return;
  }
  // exact matches can continue past the window on either side
  while (hi < hi_max && !mL(hi) && !mR(hi)) ++hi;
  while (lo > lo_min && !mL(lo - 1) && !mR(lo - 1)) --lo;

  int k0, k1;
  best_run(lo, hi, k0, k1);
  if (k1 == eL && k0 == sR)
    return;   // the alignment was already exact

  const std::string legacy = homology;   // already on side 1's forward strand
  b1.cpos = k1;
  b1.gr.pos1 += dL * (k1 - eL);
  b1.gr.pos2 = b1.gr.pos1;
  b2.cpos = k0;
  b2.gr.pos1 += dR * (k0 - sR);
  b2.gr.pos2 = b2.gr.pos1;
  homology = seq.substr(k0, k1 - k0);
  insertion.clear();
  if (b1.gr.strand == '-' && !homology.empty())
    SeqLib::rcomplement(homology);
  homology_ne = (legacy != homology) ? legacy : std::string();
}

// isleft - this is the left-sided AlignmentFragment, so take the right break
//          as the breakpoint (and vice versa)
void BreakEnd::transferContigAlignmentData(const AlignmentFragment* f,
					   bool isleft) {

  const BamRecordPtr &r = f->m_align;
  
  // get number of suboptimal alignments
  r->GetIntTag("XS", sub);  
  // sub could be 0
  
  // get number of !SNV! mismatches
  // this is a svaba internal trick, since we are interested in
  // indels, so just track number of point mutation differences
  r->GetIntTag("NM", nm);
  assert(nm >= 0);
  nm = std::max(nm
              - static_cast<int>(r->MaxInsertionBases())
              - static_cast<int>(r->MaxDeletionBases()),
              0);

  // get alignment score
  r->GetIntTag("AS", as);
  assert(as >= 0);
  // --bw-ms: keep AS / XS on the match-score-1 scale the gates assume
  as  = svaba::normContigScore(as);
  sub = svaba::normContigScore(sub);

  // SvABA2.0: pull the contig-alignment confidence tag. If `zc` wasn't
  // written recompute
  // from the record directly so behavior is consistent either way.
  double cc = svaba::readContigConfTag(*r);
  if (cc < 0.0) cc = svaba::scoreContigAlignment(*r).confidence;
  contig_conf = cc;  
  
  // transfer mapq and match length
  mapq     = r->MapQuality();
  matchlen = r->NumMatchBases();

  // set the coordinates as right-most (for an isleft=true fragment)
  // or left-most (for an isleft = false fragment)
  if (isleft) {
    gr = GenomicRegion(r->ChrID(), f->gbreak2, f->gbreak2);
    gr.strand = r->ReverseFlag() ? '-' : '+';     
    cpos = f->break2; 
  } else {
    gr = GenomicRegion(r->ChrID(), f->gbreak1, f->gbreak1);
    gr.strand = r->ReverseFlag() ? '+' : '-';
    cpos = f->break1;
  }
}
 
// construct an indel BreakPoint
BreakPoint::BreakPoint(const AlignmentFragment* f,
		       const int idx, 
		       const SvabaSharedConfig* _sc) : sc(_sc)
{

  svtype = SVType::INDEL;
  
  // instantiate the SampleInfo objects for each BAM
  for (auto const& p : sc->prefixes) {
    allele.try_emplace(p);
  }
  
  b1.transferContigAlignmentData(f, true);
  b2.transferContigAlignmentData(f, true);

  // re-zero the positions, not set yet
  b1.gr.pos1 = b1.gr.pos2 = -1;
  b2.gr.pos1 = b2.gr.pos2 = -1;

  // this alignment fragemnt underlying alignment
  const BamRecordPtr &r = f->m_align;

  // SvABA2.0: record the flip-convention of this fragment so that
  // b1.cpos/b2.cpos (which are computed from the un-flipped BAM CIGAR below,
  // i.e. in BAM / genome-forward orientation) can be converted to m_seq /
  // r2c (assembly-native) orientation via BreakPoint::cpos_on_m_seq() at
  // the sites that need it (split-coverage counting and alignments.txt
  // rendering). This does NOT change the arithmetic done against
  // r->Sequence() in this constructor (insertion, homology, repeat_seq),
  // which legitimately lives in BAM/genome-forward coordinates.
  flipped_on_contig = f->flipped;
  contig_len        = static_cast<int>(r->Sequence().length());

  // assign the contig-wide properties
  cname = r->Qname();
  seq = r->Sequence();
  assert(cname.length());
  assert(seq.length());
  
  num_align = 1;
  
  b1.gr.strand = '+'; // always the case for indels
  b2.gr.strand = '-';
  
  // set seconary flag
  secondary = r->SecondaryFlag();

  int curr = 0;     // current position on the contig (starting at zero)
  int gcurrlen = 0; // current position on the genome (starting at zero)

  //debugprint
  // if (cname == "c_1_49001_74001_14C")
  //   std::cerr << "...constructing... " << idx <<
  //     " m_align " << *r << " flipped " << f->flipped << std::endl;

  //NB: curr is the counter for number of based traversed on the contig
  // this is actually 1-based in how we use it, since e.g. if we have
  // a cigar like 1M... then right away curr is 1 and we are looking at the
  // first based of the contig. A bit confusing since C is 0-based, but
  // this is effectively how this is used below. 1-based is good since
  // this is what we want the output to be for VCF / SAM spec

  // NB: contig position and genome position internally are 0-based
  // similar to HTSlib
  size_t count = 0; // count to make sure we are reporting the right indel
  // NB: don't worry about "flip"" stuff from AlignedContig,
  // that's only important for comparing across different alignments/
  // Since we are parsing indels from a single alignment, which is always
  // referenced to the forward strand, just go with the raw BamRecord data
  for (auto& i : f->m_align->GetCigar()) { 

    // update the left match side
    if (i.Type() == 'M' && count < idx)
      left_match += i.Length();
    
    // update the right match side
    if (i.Type() == 'M' && count > idx)
      right_match += i.Length();

    // std::cerr << "LM " << left_match << " RM " << right_match << " count " <<
    //   count << " idx " << idx << std::endl; //debug
    
    //////
    // set the breakpoint positions on the contig
    //////
    
    // for either insertion or deletion, first base is the one before the
    // actual variant
    // NB: recall that curr is the number of bases thus far
    //     that have consumed the contig/query e.g. for 140M5D, curr will be 140 since
    //     the 5D does not consume the query/contig. So in a 0-based system like
    //     we use here internally to be consistent with htslib and C-rules,
    //     we add a -1 so that we count the last base of the contig before the deletion
    //     (e.g. the 140th base, or position 139 in 0-based system) as the first
    //     base on the contig for the deletion (or insertion).
    if (count == idx && (i.Type() == 'D' || i.Type() == 'I')) {
      b1.cpos = curr - 1; // 0-based position of first base before the deletion/insertion
    }
    
    // if deletion
    if (i.Type() == 'D' && count == idx) {
      b2.cpos = curr;     // 0-based position of first base after the deletion
    } 
    
    // if insertion
    if (i.Type() == 'I' && count == idx) {
      b2.cpos = b1.cpos + i.Length();
      // here, we add the +1 to start so that the actual insertion sequence is
      // at the first base of the insertion. For VCF reporting in the ALT
      // column, I'll add the leading reference base later
      // e.g. for a 2 bp insertion, insertion becomes e.g. AG while
      // in the ALT column of the VCF/bps it is GAG (if G is last reference match)
      insertion = f->m_align->Sequence().substr(b1.cpos + 1, i.Length()); 
    }
    
    // update the contig position traversal -- consumes query
    // M,I,S
    if (i.ConsumesQuery()) 
      curr += i.Length();
    
    //////
    // set the breakpoint positions on the genome
    //////
    
    // set the genome breakpoint

    if (b1.cpos >= 0 && count == idx) {

      if (i.Type() != 'I' && i.Type() != 'D')
	throw std::runtime_error("BreakPoint indel parsing - unexpected to get non del/ins CIGAR field");
      
      // Stays 0-based (the +1 to 1-based happens only at emission in
      // toFileString / tovcf). r->Position() is the 0-based alignment start;
      // gcurrlen is the reference bases consumed up to this CIGAR field, so
      // Position()+gcurrlen is the first base OF the indel; the -1 steps back to
      // the last matching base BEFORE it (the anchor), e.g. for 140M5D the
      // anchor is the last M base before the deletion. (-1 is NOT a 0->1
      // conversion — it just picks the anchor base.)
      b1.gr.pos1 = r->Position() + gcurrlen - 1;

      // for deletions, it's the opposite to contig, so deletion consumes the genome
      if (i.Type() == 'D')
	b2.gr.pos1 = b1.gr.pos1 + i.Length();
      
      if (i.Type() == 'I') 
	b2.gr.pos1 = b1.gr.pos1 + 1;
    }
    
    // update the position on the genome
    // D,M
    if (i.ConsumesReference()) { 
      gcurrlen += i.Length();
    }
    
    // if (cname == "c_1_122501_141530_11C") {
    //   std::cerr << " count " << count << "    curr " << curr << " gcurr " << gcurrlen <<
    // 	" C " << i << " insertion " << insertion << " cname " << cname << std::endl;
    //   std::cerr << f->m_seq << std::endl;
    //   std::cerr << "FIPPED " << f->flipped << std::endl;
    //   std::cerr << " b1.gr " << b1.gr << " b2.gr " << b2.gr << std::endl;
    // }

    ++count;
    
  } // end cigar loop
  
    // set the dummy other end
  b1.gr.pos2 = b1.gr.pos1; 
  b2.gr.pos2 = b2.gr.pos1;
  
  // should have been explicitly ordered in the creation above
  if (!(b1.gr < b2.gr)) {
    std::cerr << "B1 " << b1.gr << " - " << b2.gr << " " << cname << " b1.cpos " << b1.cpos << " b2.cpos " << b2.cpos << std::endl;
    std::cerr << f->printToAlignmentsFile() << std::endl;
    throw std::runtime_error("invalid BreakPoint creation in indels in AlignmentFragment");
  }


  //// add the repeat sequence
  const std::string& seq = f->m_align->Sequence();
  const int REPBUFF = 3;
  for (const auto& [start, end, rep] : svabaUtils::find_long_homopolymers(seq)) {
    bool crosses_breakpoint = start < (b1.cpos + REPBUFF) && (b2.cpos - REPBUFF) < end;
    if (rep.length() > repeat_seq.length() && crosses_breakpoint) 
      repeat_seq = rep;
  }
  
  for (const auto& [start, end, rep] : svabaUtils::find_long_dinuc_repeats(seq)) {
    bool crosses_breakpoint = start < (b1.cpos + REPBUFF) && (b2.cpos - REPBUFF) < end;
    if (rep.length() > repeat_seq.length() && crosses_breakpoint)
      repeat_seq = rep;
  }
  ///////////
}

void BreakPoint::CombineWithDiscordantClusterMap(DiscordantClusterMap& dmap)
{

  // don't operate on indels
  if (svtype == SVType::INDEL)
    return;

  // since discordant clusters are ordered with the
  // m_reg1 being more left on the genome, we want to
  // match that convention for the breakpoint. However,
  // we can't actually change the bp1 and bp2 ordering
  // since this is set by the alignment orderings on the contig
  // not on the genome. So can make a dummy swap just for purposes of
  // finding the matching discorantcluster
  // on the GENOME
  const int PAD = 100;
  GenomicRegion bp1 = (b1.gr < b2.gr) ? b1.gr : b2.gr;
  GenomicRegion bp2 = (b1.gr < b2.gr) ? b2.gr : b1.gr;
  bp1.Pad(PAD);
  bp2.Pad(PAD);
  assert(! (bp1 > bp2) );
    
  for (auto& [_,d] : dmap) {

    // checks basic things about discordant cluster
    if (!d.valid())
      continue;

    assert(d.m_reg1 < d.m_reg2);
      
    // do either breakends overlap
    bool bp1reg1 = bp1.GetOverlap(d.m_reg1) > 0;
    bool bp2reg2 = bp2.GetOverlap(d.m_reg2) > 0;
    
    bool s1 = bp1.strand == d.m_reg1.strand;
    bool s2 = bp2.strand == d.m_reg2.strand;
    
    // get the edge of the cluster
    // if its a forward alignment discordant read, then get "right" most
    // if its a reverse alignment discordant read, then get "left" most
    int pos1 = d.m_reg1.strand == '+' ? d.m_reg1.pos2 : d.m_reg1.pos1;
    int pos2 = d.m_reg2.strand == '+' ? d.m_reg2.pos2 : d.m_reg2.pos1;

    // both sides overlap and both orientions agree
    bool pass = bp1reg1 && bp2reg2 && s1 && s2;

    // check that the ends are not way off
    // if (std::abs(pos1 - b1.gr.pos1) > PAD ||
    // 	std::abs(pos2 - b2.gr.pos1) > PAD)
    //   pass = false;

    // std::cerr << b1.gr << " - " << b2.gr << std::endl;
    // std::cerr << " cname " << cname << " pad " << PAD << " pass " << pass << " DC pos1 " << pos1 << " DC pos2 " << pos2 << 
    //   " s1 " << s1 << " s2 " << s2 << " bp1reg1 " << bp1reg1 << " bp2reg2 " << bp2reg2 << " diff1 " << std::abs(pos1 - b1.gr.pos1) <<
    //   " diff2 " << std::abs(pos2 - b2.gr.pos1) << " bp pos1 " << b1.gr.pos1 << " bp pos2 " << b2.gr.pos1 << " " <<
    //   d.toFileString(sc->header, false) << std::endl;
    
    if (!pass)
      continue;
    
    // check that we haven't already added a cluster to this breakpoint
    // if so, chose the one with more normal support first, then more
    // tumor support second
    if (dc.isEmpty() || (dc.ncount < d.ncount) || (dc.ncount==d.ncount && dc.tcount < d.tcount)) {

      dc = d;
      d.m_contig = cname;
      
      // add the read counts from DiscordantCluster to this BreakPoint
      // the DiscordantCluster "counts" are created at DiscordantCluster constructor
      assert(!d.counts.empty());      
      for (auto& c : d.counts) {
	allele.at(c.first).disc = c.second;
      }

      // add the discordant reads names to supporting reads for each sampleinfo
      // reads
      for (auto& [_, read] : d.reads) {
	allele.at(read->Prefix())
          .supporting_reads
          .insert(read->UniqueName());
      }
      
      // mates (and fix the typo in your assert)
      for (auto& [_, mate] : d.mates) {
	allele.at(mate->Prefix())
          .supporting_reads
          .insert(mate->UniqueName());
      }      

      // update the variant support read counts per bam
      // (i.e. per SampleInfo object in our BreakPoint "alleles" structure)
      for (auto& [_,al] : allele)
       	al.UpdateAltCounts();
    }
  }


  // Only label ASDIS if a discordant cluster was actually associated above
  // (dc has real read support, tcount+ncount > 0). Otherwise the contig is
  // assembly-only → ASSMB. The small forward-deletion case stays ASSMB even
  // when a cluster matched, since at < ~2 insert sizes a +/- "discordant"
  // pair isn't distinguishable from a concordant one.
  //
  // BUGFIX: this previously set ASDIS unconditionally for any non-small span,
  // so every assembly breakpoint was labeled ASDIS even with zero supporting
  // discordant reads (DR=0 in the genotype, nothing discordant in IGV).
  const bool has_disc = (dc.tcount + dc.ncount) > 0;
  const bool small_fwd_del =
    (getSpan() < 2 * sc->insertsize && getSpan() >= 0) &&
    b1.gr.strand == '+' && b2.gr.strand == '-';
  svtype = (has_disc && !small_fwd_del) ? SVType::ASDIS : SVType::ASSMB;

  // Contig-keyed trace (SVABA_TRACE_CONTIG): the discordant cluster's final
  // per-sample counts on this BP. If ncount==0 here but you see normal
  // discordant reads in IGV, the normal reads were lost upstream — trace the
  // specific read with SVABA_TRACE_READ to see whether TagDiscordant gave it
  // dd=0 (per-sample isize cutoff) or clustering dropped it.
  SVABA_TRACE(cname, "TP-DISC combine: dc.id=" << dc.ID()
    << " dc.tcount=" << dc.tcount << " dc.ncount=" << dc.ncount
    << " svtype=" << static_cast<int>(svtype));

}

// void BreakPoint::set_evidence() {
  
//   // if we are in refilter, then this is already set
//   if (!evidence.empty())
//     return;
  
//   bool isdisc = (dc.tcount + dc.ncount) != 0;
  
//   if (num_align == 1)
//     evidence = "INDEL";
//   else if ( isdisc && svtype == SVType::REARRANGEMENT) //!complex && num_align > 0)
//     evidence = "ASDIS";
//   else if ( isdisc && num_align < 3)
//     evidence = "DSCRD";
//   else if (svtype == SVType::REARRANGEMENT)
//     evidence = "ASSMB";
//   else if (svtype == SVType::TSI_GLOBAL) ///complex && !complex_local) // is A-C of an ABC
//     evidence = "TSI_G";
//   else if (svtype == SVType::TSI_LOCAL)
//     //else if (complex && complex_local) // is AB or BC of an ABC 
//     evidence = "TSI_L";
  
//   assert(evidence.length());
  
// }


void BreakPoint::score_assembly_only() {

  assert(local != LocalAlignment::NOTSET);
  assert(secondary != -1);
  
  int span = getSpan();
  int num_split = t.split + n.split;
  // (cov_span / split_cov_bounds still emitted to bps for inspection; the
  // DUPREADS gate now uses nsplit_starts instead — see below.)

  // check for high repeats
  // bool hi_rep = false;
  // for (auto& rr : hirepr)
  //   if (seq.find(rr) != std::string::npos)
  //     hi_rep = true;

  // matchlen is -1 when this BreakPoint was hydrated from a bps.txt.gz that
  // predates the matchlen1/matchlen2 columns (refilter / tovcf on an old dump).
  // Treat it as unknown: the matchlen and AS-fraction gates below then pass
  // rather than firing on the sentinel.
  const int m1 = b1.matchlen >= 0 ? b1.matchlen : UNKNOWN_MATCHLEN;
  const int m2 = b2.matchlen >= 0 ? b2.matchlen : UNKNOWN_MATCHLEN;
  float as_frac1  = b1.matchlen > 0 ? static_cast<float>(b1.as)  / static_cast<float>(b1.matchlen) : 1.0f;
  float sub_frac1 = b1.matchlen > 0 ? static_cast<float>(b1.sub) / static_cast<float>(b1.matchlen) : 0.0f;
  float as_frac2  = b2.matchlen > 0 ? static_cast<float>(b2.as)  / static_cast<float>(b2.matchlen) : 1.0f;
  float sub_frac2 = b2.matchlen > 0 ? static_cast<float>(b2.sub) / static_cast<float>(b2.matchlen) : 0.0f;
  // Contig length: `seq` is not serialized, so a hydrated BreakPoint has it
  // empty and must use the dumped ctglen column. 0 = unknown (pre-v2 dump).
  const int ctg_len = seq.empty() ? contig_len : static_cast<int>(seq.length());
  const double min_cc = std::min(b1.contig_conf, b2.contig_conf);
    
  if (local == LocalAlignment::FROM_DISTANT_REGION && svtype != SVType::TSI_LOCAL)  // added this back in v71
    // issue is that if a read is secondary aligned, it could be 
    // aligned to way off region. Saw cases where this happend in tumor
    // and not normal, so false-called germline event as somatic.
    confidence = "NOLOCAL";
  else if (local == LocalAlignment::NONVAR_LOCAL_REALIGNMENT)
    confidence = "LOCALMATCH";
  // DUPREADS: split support that collapses to a single source fragment -- the
  // true duplicate-read signature. Measured by UNIQUE split-read genomic start
  // positions (nsplit_starts), NOT the old contig-footprint-span proxy
  // (cov_span <= readlen+5), which false-flagged real low-coverage / short-
  // contig / dup-free (ART-simulated) somatic SVs whose few independent reads
  // happen to cluster within ~one read length. svaba already drops
  // MarkDuplicates-flagged reads at intake (SvabaBamWalker.cpp), so this is a
  // thin secondary guard for un-marked duplicate inputs and now fires only when
  // 2+ split reads share one start (i.e. no independent molecule). nsplit_starts
  // < 0 means it wasn't computed live (refilter) -> gate disabled.
  else if ( num_split > 1 && nsplit_starts >= 0 && nsplit_starts <= 1 )
    confidence = "DUPREADS";
  else if (gateHomologyLen() >= 20 && (span > 1500 || span == -1) && std::max(b1.mapq, b2.mapq) < 60)
    confidence = "NODISC";
  else if (ctg_len > 0 && ctg_len < sc->readlen + 30)
    confidence = "TOOSHORT";
  // REMOVED hard read-count gate: `a.split < 7 && (span > 1500 || span == -1)`
  // → NODISC. Whether there are "enough" split reads is the LOD model's job
  // (somlod/maxlod), which the user titrates downstream; svaba shouldn't veto a
  // large/interchrom assembly-only event to non-PASS purely on split count.
  // The alignment-quality gates below (mapq / NM / AS / matchlen / homology /
  // contig-confidence) still apply, since those flag artifacts the LOD can't.
  else if (std::max(b1.mapq, b2.mapq) <= 40 || std::min(b1.mapq, b2.mapq) <= 10)
    confidence = "LOWMAPQ";
  else if ( std::min(b1.mapq, b2.mapq) <= 30 && a.split <= 8 ) 
    confidence = "LOWMAPQ";
  else if (std::max(b1.nm, b2.nm) >= 10 || std::min(as_frac1, as_frac2) < 0.8) 
    confidence = "LOWAS";
  else if ( (std::max(b1.nm, b2.nm) >= 3 || std::min(as_frac1, as_frac2) < 0.85) && getSpan() < 0 )
    confidence = "LOWAS";      
  //else if ((double)aligned_covered / (double)seq.length() < 0.80) // less than 80% of read is covered by some alignment
  //  confidence = "LOWAS";        
  else if ( (m1 < 50 && b1.mapq < 60) || (m2 < 50 && b2.mapq < 60) )
    confidence = "LOWMAPQ";
  else if ( std::min(b1.nm, b2.nm) >= 10)
    confidence = "LOWMAPQ";
  // REMOVED hard read-count gate: `a.split <= 3 && span <= 1500` → LOWSPLITSMALL
  // (small SV with few split reads). Read-count sufficiency is the LOD's job
  // (somlod/maxlod), titrated downstream — not a hard PASS veto.
  else if (b1.gr.chr != b2.gr.chr && std::min(m1, m2) < 60) // inter-chr, but no disc reads, weird alignment
    confidence = "LOWICSUPPORT";
  else if (b1.gr.chr != b2.gr.chr && std::max(b1.nm, b2.nm) >= 3 && std::min(m1, m2) < 150) // inter-chr, but no disc reads, and too many nm
    confidence = "LOWICSUPPORT";
  // Strong-anchor floor for INTERCHROM assembly-only SVs (no discordant
  // support, two different chromosomes → need a long unique anchor on both
  // ends). This used to lack the `b1.gr.chr != b2.gr.chr` guard, so it fired
  // on intra-chrom events too and mislabeled them LOWICSUPPORT (inter-chrom
  // support) even though no chromosome boundary was crossed — vetoing real
  // intra-chrom SVs whose anchor was merely < 0.6*readlen. Intra-chrom anchor
  // sufficiency is handled by the LOWMATCHLEN gates below (< 40), with read-
  // count adequacy left to the downstream LOD (somlod/maxlod).
  else if (b1.gr.chr != b2.gr.chr && std::min(m1, m2) < 0.6 * sc->readlen)
    confidence = "LOWICSUPPORT";
  else if (std::min(b1.mapq, b2.mapq) < 50 && b1.gr.chr != b2.gr.chr) // interchr need good mapq for assembly only
    confidence = "LOWMAPQ";
  else if (std::min(m1, m2) < 40 ||
	   (svtype == SVType::TSI_LOCAL && std::min(m1, m2) < 100)) // not enough evidence
    confidence = "LOWMATCHLEN";    
  else if (std::min(m1, m2) - static_cast<int>(gateHomologyLen()) < 40)
    confidence = "LOWMATCHLEN";          
  else if ((/*b1.sub_n && */b1.mapq < 30) || (/*b2.sub_n && */b2.mapq < 30)) 
    confidence = "LOWMAPQ";
  else if (secondary && std::min(b1.mapq, b2.mapq) < 30)
    confidence = "SECONDARY";
  // else if ((repeat_seq.length() >= 10 && std::max(t.split, n.split) < 7) || hi_rep)
  //   confidence = "WEAKSUPPORTHIREP";
  else if (num_split < 6 && getSpan() < 300 && b1.gr.strand==b2.gr.strand) 
    confidence = "LOWQINVERSION";
  // else if ( (b1.matchlen - b1.simple < 15 || b2.matchlen - b2.simple < 15) )
  //   confidence = "SIMPLESEQUENCE";
  else if ((int)gateHomologyLen() * HOMOLOGY_FACTOR > sc->readlen) // if homology is too high, tough to tell from mis-assemly
    confidence = "HIGHHOMOLOGY";
  else if (min_cc < svaba::kContigConfPassThreshold) 
    confidence = "WEAKCONTIG";
  else
    confidence = "PASS";
  
  assert(confidence.length());
  
}

void BreakPoint::score_somatic(double error_fwd) {
  
  // this is LOD of normal being REF vs AF = 0.5+
  // We want this to be high for a somatic call
  // NB: this is almost the flip of LOD alt vs ref.
  //     where high log-odds is more likely there is
  //     a variant. It makes sense, you always think of
  //     log-odds as "higher-is-better", but are asking
  //     two different things:
  //        LO - is this variant versus ref
  //        LO_n - is this ref *in the normal* = somatic

  // this is a fully Bayesian approach -- if all normals strongly support ref, the sum is huge.
  // Cons: one bad normal (low or negative LO_n) can be overwhelmed by many good normals.
  // Commented out since favor conservative approach
  // double somatic_lod = 0.0;
  // for (const auto& [pref, al] : allele) {
  //   if (pref[0] == 'n') {
  //     somatic_lod += al.LO_n;
  //   }
  //}

  // SvABA2 somatic-safety net: fold junction-kmer-spanning normal reads that
  // were EXCLUDED from assembly/r2c (adapter read-through, blacklist-self)
  // into the normal alt count before it feeds the somatic LOD. These are
  // unique reads disjoint from n.alt (never r2c-counted), so the sum is
  // net-new. A normal read that spans the junction can thus never be
  // invisible to the somatic decision; over-counting the normal can only
  // make a call LESS somatic, which is the safe direction. n.alt is a
  // post-aggregation local here (the emitted core `a.alt`/per-sample AD are
  // already fixed before score_somatic), so this does not corrupt AD.
  n.alt += n.kmer_alt;

  // this is a more conservative approach - if any normal BAM shows evidence for
  // variant, then get the somatic score from that
  int thiscov_n = n.cov;
  if (n.alt >= n.cov)
    thiscov_n = n.alt;
  int thiscov_t = t.cov;
  if (t.alt >= t.cov)  
    thiscov_t = t.alt;

  // now to be conservative, also count normal near-cigar matches
  // as alt reads
  int normal_cigar = n.cigar + n.cigar_near;
  
  // adjust the alt count
  if (n.alt < normal_cigar)
    n.alt = normal_cigar;
  if (t.alt < t.split)
    t.alt = t.split;
  if (t.alt < t.cigar)
    t.alt = t.cigar;
  if (t.alt < t.split)
    t.alt = t.split;
  
  double a_cov_n = (double)thiscov_n * (double)(sc->readlen - 2 * T_SPLIT_BUFF)/sc->readlen;
  double a_cov_t = (double)thiscov_t * (double)(sc->readlen - 2 * T_SPLIT_BUFF)/sc->readlen;  
  double scaled_alt_n = std::min((double)n.alt, a_cov_n);  
  double scaled_ref_n = a_cov_n- scaled_alt_n;
  double scaled_alt_t = std::min((double)t.alt, a_cov_t);  
  double scaled_ref_t = a_cov_t- scaled_alt_t;
  double error_rev = 1e-6;
  
  LO_s =
    SvabaModels::SomaticLOD(scaled_alt_n, a_cov_n,
			    scaled_alt_t, a_cov_t,
			    error_fwd, error_rev);

  if (false)
  std::cerr << std::fixed << std::setprecision(6)
	    << "[DEBUG] somatic_lod=" << LO_s
	    << " | n.cov=" << n.cov
	    << " | n.alt=" << n.alt
	    << " | n.cigar=" << n.cigar
	    << " | t.cov=" << t.cov
	    << " | t.alt=" << t.alt
	    << " | t.cigar=" << t.cigar
	    << " | t.split=" << t.split
	    << " | thiscov_n=" << thiscov_n
	    << " | thiscov_t=" << thiscov_t
	    << " | readlen=" << sc->readlen
	    << " | T_SPLIT_BUFF=" << T_SPLIT_BUFF
	    << " | a_cov_n=" << a_cov_n
	    << " | a_cov_t=" << a_cov_t
	    << " | scaled_alt_n=" << scaled_alt_n
	    << " | scaled_ref_n=" << scaled_ref_n
	    << " | scaled_alt_t=" << scaled_alt_t
	    << " | scaled_ref_t=" << scaled_ref_t
	    << " | error_fwd=" << error_fwd
	    << " | error_rev=" << error_rev
	    << " | somatic_LOD=" << LO_s
	    << std::endl;
  
  /*for (const auto& [pref, al] : allele) {
    if (pref[0] == 'n') {
      LO_s = std::min(somatic_lod, al.LO_n);
    }
    }*/
  
  // find the somatic to normal ratio
  double ratio = n.alt > 0 ?
    (double)t.alt / (double)n.alt : 100;    
  
  if (svtype == SVType::INDEL) {
    
    // somatic score is just true or false for now
    // use the specified cutoff for indels, taking into account whether at dbsnp site
    double cutoff = (rs.empty() || rs=="x") ? sc->opts.lodSomatic : sc->opts.lodSomaticDb;
    somatic = LO_s > cutoff ? SomaticState::SOMATIC_LOD : SomaticState::NORMAL_LOD;
    
    // can't call somatic with 5+ normal reads or <5x more tum than norm ALT
    //if ((ratio <= 12 && n.cov > 10) || n.alt > 5)
    //if (n.alt > 5)
    // for SVs, use LOD and then also a hard cutoff
    // for gauging somatic vs germline
  } else {
    
    // passes
    somatic = (LO_s > sc->opts.lodSomatic) ? SomaticState::SOMATIC_LOD : SomaticState::NORMAL_LOD;
    
    // require no reads in normal or MAX 1 read and tons of tumor reads
    if (ratio < MIN_SOMATIC_RATIO ||
	n.split > 2 && dc.ncount > 1)
      somatic = SomaticState::FAILED;
  }
  
  // set germline if single normal read in discordant clsuter
  if (svtype == SVType::DSCRD && n.alt > 0 && somatic == SomaticState::SOMATIC_LOD)
    somatic = SomaticState::FAILED;
  
}

// Contig-alignment confidence of a breakend with Rule E (XS/AS uniqueness,
// ContigAlignmentScore.cpp) taken out. Rebuilt from the dumped columns
// (contig_conf, as, sub) so a refilter re-scores identically. Exact only when
// contig_conf > 0: at 0 the penalties were clamped (dead tie XS == AS, a local
// competitor, or other rules on top), and 0 is returned.
static double contigConfWithoutXs(const BreakEnd& b) {
  if (b.contig_conf <= 0.0) return 0.0;
  double pen = 0.0;
  if (b.as > 0 && b.sub >= 0) {
    const double r = static_cast<double>(b.sub) / static_cast<double>(b.as);
    if (r > 0.80) pen = (r - 0.80) / 0.20;
  }
  return std::min(1.0, b.contig_conf + pen);
}

void BreakPoint::score_assembly_dscrd() {

  int this_mapq1 = b1.mapq;
  int this_mapq2 = b2.mapq;
  int max_a_mapq = std::max(this_mapq1, dc.mapq1);
  int max_b_mapq = std::max(this_mapq2, dc.mapq2);

  const double min_cc = std::min(b1.contig_conf, b2.contig_conf);
  // see score_assembly_only: -1 = unknown (hydrated from a pre-matchlen dump)
  const int m1 = b1.matchlen >= 0 ? b1.matchlen : UNKNOWN_MATCHLEN;
  const int m2 = b2.matchlen >= 0 ? b2.matchlen : UNKNOWN_MATCHLEN;

  // NB: the read-count locals that used to live here (total alt-read count,
  // discordant count, split-coverage span, germline flag, event span) were
  // removed along with the two LOWSUPPORT gates below — evidence sufficiency is
  // now titrated downstream via somlod/maxlod, not hard-gated here.

  if ( (max_a_mapq < 30 && b1.local == LocalAlignment::FROM_DISTANT_REGION) ||
       (max_b_mapq < 30 && b2.local == LocalAlignment::FROM_DISTANT_REGION) ||
       (/*b1.sub_n > 7 && */b1.mapq < 10 && b1.local == LocalAlignment::FROM_DISTANT_REGION) ||
       (/*b2.sub_n > 7 && */b2.mapq < 10 && b2.local == LocalAlignment::FROM_DISTANT_REGION) )
    confidence = "LOWMAPQ";
  else if ( std::min(b1.nm, b2.nm) >= 10)
    confidence = "LOWMAPQ";
  else if ( std::min(b1.mapq, b2.mapq) < 10/* && std::min(dc.mapq1, dc.mapq2) < 10 */)
    confidence = "LOWMAPQ";
  // REMOVED hard read-count gates (both were LOWSUPPORT):
  //   total_count < 4 || (max(t.split,n.split) <= 5 && cov_span < readlen+5 && disc_count < 7)
  //   total_count < 15 && germline && interchrom
  // Evidence sufficiency for assembly+discordant SVs is now the LOD's job
  // (somlod/maxlod), titrated downstream — not a hard PASS veto.
  else if ( std::min(m1, m2) < 50 && b1.gr.chr != b2.gr.chr )
    confidence = "LOWICSUPPORT";
  else if (secondary && getSpan() < 1000) // local alignments are more likely to be false for alignemnts with secondary mappings
    confidence = "SECONDARY";	
  /*else if (dc.tcount_hq + dc.ncount_hq < 3) { // multimathces are bad if we don't have good disc support too
    if ( ((b1.sub_n && dc.mapq1 < 1) || (b2.sub_n && dc.mapq2 < 1))  )
    confidence = "MULTIMATCH";
    else if ( ( (secondary || b1.sub_n > 1) && !b1.local) && ( std::min(max_a_mapq, max_b_mapq) < 30 || std::max(dc.tcount, dc.ncount) < 10)) 
    confidence = "SECONDARY";
    else 
    confidence = "PASS";
    }*/
  else if (min_cc < svaba::kContigConfPassThreshold) {
    // 2.7.1: a near-equal second placement (Rule E) is not, alone, a reason to
    // veto here. This path has a discordant cluster joining the same two loci
    // (independent of the contig placement) and both ends already have
    // MAPQ >= 10 (LOWMAPQ above). Still vetoed: any other rule pushing the
    // confidence under the threshold, a dead tie, or a local competitor.
    const double cc_no_xs = std::min(contigConfWithoutXs(b1), contigConfWithoutXs(b2));
    confidence = cc_no_xs >= svaba::kContigConfPassThreshold ? "PASS" : "WEAKCONTIG";
  }
  else 
    confidence = "PASS";
}
 
void BreakPoint::score_dscrd() { 
  
  t.alt = dc.tcount;
  n.alt = dc.ncount;

  int nm_count = std::max(dc.nm1, dc.nm2);
  // REMOVED hard read-count floor: the `disc_count < 8` requirement (was part of
  // LOWMAPQDISC, plus the now-dead WEAKDISC gate). Whether there are "enough"
  // discordant pairs is the LOD's job (somlod/maxlod), titrated downstream.
  // The min(mapq) < 15 mapping-quality check below stays (artifact, not count).

  const int min_dscrd_size = 2000;
  // FR (deletion-type) clusters below ~insert size aren't resolvable from the
  // normal insert spread. Use >= 0 (NOT > 0): a same-position cluster has
  // getSpan()==0 (a degenerate zero-length "deletion" -- always an artifact from
  // mildly-over-insert FR pairs collapsing to one base), which the old `> 0`
  // guard let leak to PASS. Interchromosomal events return -1 and stay excluded.
  if (getSpan() >= 0 && getSpan() < min_dscrd_size && b1.gr.strand == '+' && b2.gr.strand == '-')
    confidence = "LOWSPANDSCRD";
  else if (std::min(dc.mapq1, dc.mapq2) < 15)
    confidence = "LOWMAPQDISC";
  else if (nm_count >= 4)
    confidence = "HIGHNM";
  else if (!dc.m_id_competing.empty())
    confidence = "COMPETEDISC";
  else
    confidence = "PASS";
  
  assert(confidence.length());
}

void BreakPoint::score_indel() {
  
  assert(b1.mapq == b2.mapq);
  
  bool is_refilter = !confidence.empty(); // act differently if this is refilter run
  
  // for refilter, only consider ones that were low lod or PASS
  // ie ones that with a different lod threshold may be changed
  // if confidence is empty, this is original run so keep going
  if (confidence != "LOWLOD" &&
      confidence != "PASS" &&
      is_refilter)
    return;
  
  double max_lod = 0;
  for (const auto& [_,al] : allele) 
    max_lod = std::max(max_lod, al.LO);

  const double min_cc = std::min(b1.contig_conf, b2.contig_conf);
 
  // check if homozygous reference is most likely GT
  // bool homozygous_ref = true;
  // for (auto& [_,al] : allele) {
  //   if (al.genotype_likelihoods[0] > al.genotype_likelihoods[1] ||
  // 	al.genotype_likelihoods[0] > al.genotype_likelihoods[2])
  //     homozygous_ref = false;
  // }
  
  // get the allelic ractions, just for VLOWAF filter
  double af_t = t.cov > 0 ? (double)t.alt / (double)t.cov : 0;
  double af_n = n.cov > 0 ? (double)n.alt / (double)n.cov : 0;
  double af = std::max(af_t, af_n);

  assert(b1.local != LocalAlignment::NOTSET);  
  if (b1.local != LocalAlignment::FROM_LOCAL_REGION)
    confidence="NOLOCAL";
  if (b1.mapq < 10) 
    confidence="LOWMAPQ";
  //else if (!is_refilter && (double)aligned_covered / (double)seq.length() < 0.80) // less than 80% of read is covered by some alignment
  //  confidence = "LOWAS";  
  else if ((/*b1.sub_n && */b1.mapq < 30) || (/*b2.sub_n && */b2.mapq < 30)) 
    confidence = "LOWMAPQ";      
  else if (max_lod < sc->opts.lod && rs.empty())        // non db snp site
    confidence = "LOWLOD";
  else if (max_lod < sc->opts.lodDb && !rs.empty()) // be more permissive for dbsnp site
    confidence = "LOWLOD";
  else if (!is_refilter && std::min(left_match, right_match) < 20) 
    confidence = "SHORTALIGNMENT"; // no conf in indel if match on either side is too small
  else if (min_cc < svaba::kContigConfPassThreshold)
    confidence = "WEAKCONTIG";
  else
    confidence="PASS";

  SVABA_TRACE(cname, "TP16 score_indel: confidence=" << confidence
              << " mapq=" << b1.mapq << " max_lod=" << max_lod
              << " left_match=" << left_match << " right_match=" << right_match
              << " min_cc=" << min_cc << " af_t=" << af_t << " af_n=" << af_n
              << " t.split=" << t.split << " n.split=" << n.split
              << " t.alt=" << t.alt << " t.cov=" << t.cov
              << " n.alt=" << n.alt << " n.cov=" << n.cov);
  for (const auto& [pref,al] : allele) {
    SVABA_TRACE(cname, "  " << pref << ": LO=" << al.LO
                << " split=" << al.split << " alt=" << al.alt
                << " cov=" << al.cov);
  }

  //debugprint
  // std::cerr <<" MAPQ " << b1.mapq << " b1.sub_n " << b1.sub_n <<
  //   " b2.sub_n " << b2.sub_n << " max_lod " << max_lod << " af " << af << " is_refilter " << is_refilter <<
  //   std::endl;
  // for (const auto& [pref,al] : allele) {
  //   std::cerr << " LOD SCORES " << pref << " - " << al.LO << std::endl;
  //   std::cerr << " PL likelihood 0/0 " << al.phred_likelihoods[0] <<
  //     " PL likelihood 0/1 " << al.phred_likelihoods[1] <<
  //     " PL likelihood 1/1 " << al.phred_likelihoods[2] << std::endl;
  // }
  // std::cerr << "AF T " << af_t << " AF N " << af_n << " AF " << af << std::endl;
  // std::cerr << " confidene " << confidence << std::endl;
  
}

// LOD cutoff is just whether this is ref / alt
// LOD cutoff dbsnp is same, but at DBSNP site (should be lower threshold since we have prior)
// LOD SOM cutoff is cutoff for whether NORMAL BAM(s) are AF = 0
// LOD SOM DBSNP cutoff same as above, but at DBSNP site (should be HIGHER threshold,
//   since we have prior that it's NOT somatic
void BreakPoint::scoreBreakpoint() {

  // some sanity checking
  assert(svtype != SVType::NOTSET);
  if (!confidence.empty() && confidence != "BLACKLIST")
    throw std::runtime_error("BreakPoint confidence already set (unexpected)");

  // set the error rate
  // depends on teh repeat context
  double error_rate = (repeat_seq.length() > 10) ?
    MAX_ERROR : ERROR_RATES[repeat_seq.length()];

  // first calculate log-odds and genotype likelihoods for each individual bam
  std::vector<double> lods;
  for (auto& [pref,al] : allele) {
    // Library-artifact QC (2.6.0): in a BAM flagged for a high chimeric-read
    // fraction, a split/discordant read is that likely to be a random chimera,
    // so that fraction is the per-read error floor for SV evidence from it.
    // Indels are not chimera-driven and keep the repeat-context rate.
    double er = error_rate;
    if (svtype != SVType::INDEL && sc->opts.artifactAdjust) {
      auto bs = sc->bamStats.find(pref);
      if (bs != sc->bamStats.end() && bs->second.high_chimeric)
        er = std::max(er, bs->second.chimeric_frac);
    }
    al.modelSelection(er, sc->readlen);
    lods.push_back(al.LO);
  }

  /////
  // Calculate a site-level quality score
  ///// 
  // Sum the LODs across all your BAMs (assuming independence) to get a combined log-odds
  double lod_site = std::accumulate(lods.begin(), lods.end(), 0.0);
  // Convert that back to an error probability
  double p_err = 1.0 / (1.0 + std::pow(10.0, lod_site));
  // Phred-scale (-log10) to get a QUAL score
  int qual_calc  = static_cast<int>(std::lround(-10.0 * std::log10(p_err)));
  // Cap at 99 
  quality = std::min({qual_calc, 99});
  
  // combine the all tumor bam support and normal bam support
  for (auto& [pref, al] : allele) {
    if (pref.at(0) == 't') {
      t = t + al;
    } else {
      n = n + al;
    }
  }

  // combine all read support regardless of tumor / normal
  a = t + n;

  // std::cerr << " T MODEL " << error_rate << std::endl;
  // t.modelSelection(error_rate, sc->readlen);
  // std::cerr << " N MODEL " << error_rate << std::endl;  
  // n.modelSelection(error_rate, sc->readlen);
  
  // kludge. make sure we have included the DC counts (should have done this arleady...)
  if (svtype == SVType::DSCRD || svtype == SVType::ASDIS) {
    t.disc = dc.tcount;
    n.disc = dc.ncount;
  }
  
  // provide a scaled LOD that accounts for MAPQ. Heuristic, not really used
  //int mapqr1 = b1.local ? std::max(30, b1.mapq) : b1.mapq; // if local, don't drop below 30
  //int mapqr2 = b2.local ? std::max(30, b2.mapq) : b2.mapq; // if local (aligns to within window), don't drop below 30
  //double scale = (double)( std::min(mapqr1, mapqr2) - 2 * b1.nm) / (double)60;
  //for (auto& i : allele) 
  //  i.second.SLO = i.second.LO * scale;
  //t.SLO = t.LO * scale;
  //n.SLO = n.LO * scale;
  //a.SLO = a.LO * scale;
  
  // // sanity check
  // int split =0;
  // for (auto& i : allele) 
  //   split += i.second.split;
  // assert( (split == 0 && t.split == 0 && n.split==0) ||
  // 	  (split > 0 && (t.split + n.split > 0)));

  SVABA_TRACE(cname, "TP13 scoreBreakpoint: svtype=" << (int)svtype
              << " confidence=" << confidence
              << " t.split=" << t.split << " n.split=" << n.split
              << " dc.t=" << dc.tcount << " dc.n=" << dc.ncount
              << " quality=" << quality);

  // if already overlapping blacklist, then we're done
  if (confidence == "BLACKLIST")
    return;

  // do the scoring
  bool iscomplex =
    svtype == SVType::TSI_LOCAL ||
    svtype == SVType::TSI_GLOBAL; 

  // score rearrangements of various kinds
  if ((me_side == 1 || me_side == 2) && svtype != SVType::DSCRD && svtype != SVType::INDEL)
    score_mei();
  else if (svtype == SVType::ASSMB || (iscomplex  && (dc.ncount + dc.tcount)==0))
    score_assembly_only();
  
  else if (svtype == SVType::ASDIS || (iscomplex && (dc.ncount + dc.tcount))) 
    score_assembly_dscrd();
  
  else if (svtype == SVType::DSCRD) 
    score_dscrd();
  
  // it failed assembly filters, but might pass discordant filters
  // if (evidence == "ASDIS" && confidence != "PASS") { 
  //   evidence = "DSCRD";
  //   score_dscrd(min_dscrd_size);
  // }
  else if (svtype == SVType::INDEL) 
    score_indel(); 
  else
    throw std::runtime_error("no scoring method called in BreakPoint::score_breakpoints");
  
  // set the somatic_score field to true or false
  score_somatic(error_rate);

  // SvABA2 v6: non-filtering sequence annotations (repeat_anno from the
  // --annotation track, poly_a MEI run). Purely informational; does not
  // affect confidence or somatic state.
  setSequenceAnnotations();

  // quality score is odds that read is
  // non-homozygous reference (max 99)
  // quality = 0;
  // for (auto& a : allele)
  //   quality = std::max(a.second.NH_GQ, (double)quality); 
  
}

void BreakPoint::setRefAlt(const RefGenome* main_rg,
			   const BamHeader& header) {
  
  assert(!main_rg->IsEmpty());
  assert(ref.empty());
  assert(alt.empty());
  assert(svtype != SVType::NOTSET);
  
  if (svtype != SVType::INDEL) {
    
    try {
      // get the reference for BP1
      ref = main_rg->QueryRegion(b1.gr.ChrName(header), b1.gr.pos1, b1.gr.pos1);
    } catch (const std::invalid_argument& ia) {}
    
    try {
      alt = main_rg->QueryRegion(b2.gr.ChrName(header), b2.gr.pos1, b2.gr.pos1);
    } catch (const std::invalid_argument& ia) {}
    
    
  } else {

    // insertion
    if (!insertion.empty()) {
      
      try {
	// we store b1.gr internally as zero-indexed,
	// to be consistent with htslib, so since this passed
	// to htslib query, keep as zero-indexed
	ref = main_rg->QueryRegion(b1.gr.ChrName(header),
				   b1.gr.pos1,
				   b1.gr.pos1);
      } catch (const std::invalid_argument& ia) {
	ref = "N";
	std::cerr << "Caught exception in BreakPoint:setRefAlt for indel ref: " << ia.what() << std::endl;
      }

      // alt 
      alt = ref + insertion;
      
    // deletion
    } else {	
      
      // reference
      assert(b2.gr.pos1 - b1.gr.pos1 - 1 >= 0);
      try {

	// again, 0-based, see above comment
	ref = main_rg->QueryRegion(b1.gr.ChrName(header),
				   b1.gr.pos1,
				   b2.gr.pos2);

	// if (cname == "c_1_49001_74001_14C")
	//   std::cerr << " REF : " << ref << " b1 " << b1.gr <<
	//     " b2 " << b2.gr << " cname " << cname << std::endl;
	
      } catch (const std::invalid_argument& ia) {
	ref = std::string(std::abs(b1.gr.pos1 - b2.gr.pos1), 'N');
	std::cerr << "Caught exception in BreakPoint:setRefAlt for indel ref: " << ia.what() << std::endl;	  
      }
      alt = ref.substr(0,1);
    }
  }
  
  if (ref.empty()) {
    ref = "N";
  }
  if (alt.empty()) {
    alt = "N";
  }
  
}

int BreakPoint::getSpan() const {

  assert(svtype != SVType::NOTSET);
  if (svtype == SVType::INDEL && insertion.empty())
    return b2.gr.pos1 - b1.gr.pos1;

  if (svtype == SVType::INDEL && !insertion.empty())
    return insertion.length();
  
  if (b1.gr.chr == b2.gr.chr)
    return abs(b2.gr.pos1-b1.gr.pos1);

  // interchromosomal
  else
    return -1;
}

// ReducedBreakPoint::ReducedBreakPoint(const std::string &line, const SeqLib::BamHeader& h) {

//   if (h.isEmpty()) {
//     std::cerr << "ReducedBreakPoint::ReducedBreakPoint - Must supply non-empty header" << std::endl;
//     exit(EXIT_FAILURE);
//   }

//   std::istringstream iss(line);
//   std::string val;
//   size_t count = 0;
  
//   ref = nullptr;
//   alt = nullptr;
//   cname = nullptr;
//   evidence = nullptr;
//   confidence = nullptr;
//   insertion = nullptr;
//   homology = nullptr;
  
//   //float afn, aft;
//   std::string ref_s, alt_s, cname_s, insertion_s, homology_s, evidence_s, confidence_s, read_names_s, bxtable_s;
  
//   std::string chr1, pos1, chr2, pos2, repeat_s; 
//   char strand1 = '*', strand2 = '*';
//   while (std::getline(iss, val, '\t')) {
//     try{
//       switch(++count) {
//       case 1: chr1 = val; break;
//       case 2: pos1 = val; break; 
//       case 3: assert(val.length()); strand1 = val.at(0); break;
//       case 4: chr2 = val; break;
//       case 5: pos2 = val; break; 
//       case 6: assert(val.length()); strand2 = val.at(0); break;
//       case 7: 
// 	ref_s = val;
// 	break; 
//       case 8: 
// 	alt_s = val;
// 	break;
//       case 9: break; //span = stoi(val); break; // automatically calculated
//       case 10: //mapq1
// 	b1 = ReducedBreakEnd(GenomicRegion(chr1, pos1, pos1, h), std::stoi(val)); b1.gr.strand = strand1; break;
//       case 11: //mapq2
// 	b2 = ReducedBreakEnd(GenomicRegion(chr2, pos2, pos2, h), std::stoi(val)); b2.gr.strand = strand2; break;
//       case 12: b1.nm = INTNSTOI(val,255); break;
//       case 13: b2.nm = INTNSTOI(val,255); break;
//       case 14: dc.mapq1 = INTNSTOI(val, 255); break;
//       case 15: dc.mapq2 = INTNSTOI(val, 255); break;
//       case 16: break; //split (not needed, since in genotype) 
//       case 17: break; //cigar (not needed, since in genotype) 
//       case 18: break; //alt (not needed, since in genotype)
//       case 19: cov = INTNSTOI(val,65535); break;
//       case 20: b1.sub_n = INTNSTOI(val,255); break;
//       case 21: b2.sub_n = INTNSTOI(val,255); break;
//       case 22: 
// 	homology_s = val;
// 	break; 
//       case 23: 
// 	insertion_s = val;
// 	break; 
//       case 24: cname_s = val; break;
//       case 25: num_align = std::min((int)31, std::stoi(val)); break;
//       case 26: 
// 	pass = val == "PASS";
// 	confidence_s = val;
// 	break;
//       case 27: 
// 	evidence_s = val;
// 	indel = val == "INDEL"; 
// 	imprecise = val == "DSCRD"; 
// 	break; 
//       case 28: quality = std::stod(val); break; //std::min((int)255,std::stoi(val)); break;
//       case 29: secondary = val == "1" ? 1 : 0;
//       case 30: somatic_score = std::stod(val); break;
//       case 31: LO_s = std::stod(val); break;
//       case 32: true_lod = std::stod(val); break;
//       case 33: pon = std::min(255,std::stoi(val)); break;
//       case 34: repeat_s = val; break; // repeat_seq
//       case 35: blacklist = (val=="1" ? 1 : 0); break;
//       case 36: dbsnp = val != "x"; break;
//       case 37: read_names_s = val; break; //reads
//       case 38: bxtable_s = val; break; //bx tags
//       default:
// 	format_s.push_back(val);
//       }
      
//     } catch(...) {
//       std::cerr << "caught stoi/stod/stof error on: " << val << " for count " << count << std::endl;
//       std::cerr << line << std::endl;
//       exit(1);
//     }
//   }
  
//   confidence = __string_alloc2char(confidence_s, confidence);
//   evidence   = __string_alloc2char(evidence_s, evidence);
//   insertion  = __string_alloc2char(insertion_s, insertion);
//   homology   = __string_alloc2char(homology_s, homology);
//   cname      = __string_alloc2char(cname_s, cname);
//   ref        = __string_alloc2char(ref_s, ref);
//   alt        = __string_alloc2char(alt_s, alt);
//   repeat     = repeat_s.empty() ? nullptr : __string_alloc2char(repeat_s, repeat);
//   if (somatic_score && confidence_s == "PASS")
//     read_names     = read_names_s; // == "x" ? nullptr : __string_alloc2char(read_names_s, read_names);
//   bxtable = bxtable_s;
  
// }


void BreakPoint::SampleInfo::modelSelection(double er, int readlen) {
  
  // can't have more alt reads than total reads
  // well you can for SVs...

  
  // adjust the coverage to be more in line with restrictions on ALT.
  // namely that ALT reads must overlap the variant site by more than T_SPLIT_BUFF
  // bases, but the raw cov calc does not take this into account. Therefore, adjust here
  //  if (readlen) {
  double a_cov = (double)cov * (double)(readlen - 2 * T_SPLIT_BUFF)/readlen;
  a_cov = a_cov < 0 ? 0 : a_cov;
  //  } else {
  //    a_cov = thiscov;
  //  }
  af = a_cov > 0 ? (double)alt / (double)a_cov : 1;
  af = af > 1 ? 1 : af;
  
  // mutect log liklihood against error
  // how likely to see these ALT counts if true AF is af
  // vs how likely to see these ALT counts if true AF is 0
  // and all the ALTs are just errors. 
  // The higher the error rate, the more negative ll_alt will go,
  // which will drive LO lower and decrease our confidence.
  // A high er will also drive ll_err up (or less negative), since
  // it will be more likely to see ALT reads generated by errors
  // As ALT and COV go higher, we should see LO go higher because
  // the indiviual calcs will have more confidence. Ultimately,
  // LO will represent the log likeihood that the variant is AF = af
  // vs AF = 0
  double scaled_alt = std::min((double)alt, a_cov);  
  double scaled_ref = a_cov - scaled_alt;

  // assume indels don't back-mutate as a sequencing error back to ref
  // but it's good to have this non-zero, so that with the scaling
  // tricks above, if we do get a non-zero ref count but var af = 1
  // (which technically isn't mathematically allowed), then having some
  // non-zero chance that the ref is a back-mutate makes the LO not
  // become uncomputable (which would revert to -1e12 which is not really what we want)
  double er_back = 0.000001; 
  double ll_alt = SvabaModels::LogLikelihood(scaled_ref, scaled_alt, af, er, er_back);
  double ll_err = SvabaModels::LogLikelihood(scaled_ref, scaled_alt, 0 , er, er_back); // likelihood that variant is actually true REF

  //std::cerr << "scaled_ref " << scaled_ref << " scaled_alt " << scaled_alt << " af " << af << " er " << er << " er back " << er_back << " ll_alt " << ll_alt << " ll_err " << ll_err << std::endl;
  // std::cerr << "SCALD REF " << scaled_ref << " scaled alt " <<
  //   scaled_alt << " af " << af << " ll_ALT " << ll_alt <<
  //   " ll_err " << ll_err << " scaled af " << scaled_af << std::endl;
  
  LO = ll_alt - ll_err; 
  
  // mutetct log likelihood normal
  // er = 0.0005; // make this low, so that ALT in REF is rare and NORM in TUM gives low somatic prob
  // actually, dont' worry about it too much. 3+ alt in ref excludes somatic anyways.
  // so a high LO_n for the normal means that we are very confident that site is REF only in 
  // normal sample. This is why LO_n from the normal can be used as a discriminant for 
  // germline vs somatic. eg if somatic_lod = normal.LO_n is above a threshold X
  // or above a larger threshold XX if at DBSNP site, then we accept as somatic
  // LO_n should not be used for setting the confidence that something is real, just the 
  // confidence that it is somatic
  // NB: the likelihood that the variant is actually a ref, and any alt reads are explained by errors, is ll_err.
  //     so ll_err = ll_ref_norm
  // NB: so it's a bit confusing here, but even though we are calculating the LO_n for
  //     any sample (tumor, normal, combined) that is passed, we are only interested in (and will use)
  //     normal.LO_n. This becomes the somatic score, as higher LO_n means it is more likely that the
  //     variant, specifically in the normal, is explained by sequencing errors with a ground-truth of not-present
  //     than by a germline indel. For the tumor, LO_n is not really meaningful, so we look at LO in general for
  //     whether the mutation is around AT ALL.
  double ll_alt_norm = SvabaModels::LogLikelihood(scaled_ref, scaled_alt, std::max(af, 0.5), er, er_back); // likelihood that variant is at AF >= 0.5 (as expected for germline)
  LO_n = ll_err - ll_alt_norm; // higher number means more likely to be AF = 0 (ref) than AF = 0.5 (alt). 

  // genotype calculation as provided in 
  // http://bioinformatics.oxfordjournals.org/content/early/2011/09/08/bioinformatics.btr509.full.pdf+html
  //int scaled_cov = std::floor((double)cov * 0.90);
  //int this_alt = std::min(alt, scaled_cov);
  genotype_likelihoods[0] = SvabaModels::GenotypeLikelihoods(2, er, scaled_alt, a_cov); // 0/0
  genotype_likelihoods[1] = SvabaModels::GenotypeLikelihoods(1, er, scaled_alt, a_cov); // 0/1
  genotype_likelihoods[2] = SvabaModels::GenotypeLikelihoods(0, er, scaled_alt, a_cov); // 1/1
  
  //debugprint
  //std::cerr << " ALT " << alt << " scaled alt " << scaled_alt << " ER " << er << " A_COV " << a_cov << 
  //  " 0/0 " << genotype_likelihoods[0] << " 0/1 " << genotype_likelihoods[1] << 
  //  " 1/1 " << genotype_likelihoods[2] << " LOD " << LO << " LO_n " << LO_n << 
  //  " af " << af << std::endl;

  double max_likelihood = *std::max_element(genotype_likelihoods.begin(), genotype_likelihoods.end());
  if (max_likelihood == genotype_likelihoods[0])
    genotype = "0/0";
  else if (max_likelihood == genotype_likelihoods[1])
    genotype = "0/1";
  else 
    genotype = "1/1";
  
  // compute PLs (phred-scaled likelihoods) 
  for(int i = 0; i < 3; ++i) {
    // PL = 10 * (GL_i  maxGL), rounded to nearest integer
    phred_likelihoods[i] = int(std::round( -10.0 * (genotype_likelihoods[i] - max_likelihood) ));
  }
  
  //debugprint
  // std::cerr << " thiscov " << thiscov << " alt " << alt << " cigar " << cigar << " split " << split <<
  //   " a_cov " << a_cov << " af " << af << " scaled_alt " << scaled_alt << " ll_alt " << ll_alt <<
  //   " ll_err " << ll_err << " LO " << LO << " ll_alt_norm " <<
  //   ll_alt_norm << " LO_n " << LO_n << " GT 0/0 " <<
  //   genotype_likelihoods[0] << " GT 0/1 " << genotype_likelihoods[1] <<
  //   " GT 1/1 " << genotype_likelihoods[2] << std::endl;
  
  // get the genotype quality
  GQ = SvabaModels::GenotypeQuality(phred_likelihoods);
  
  // get the genotype quality that it is not hom ref
  NH_GQ   = std::min(phred_likelihoods[0], 99);  
  
}

void BreakPoint::addCovs(const std::unordered_map<std::string, STCoverage*>& covs) {
  
  const int W = COVERAGE_AVG_BUFF * 2 + 1;
  for (auto& [pref,i] : covs)  {
    int c1 = 0, c2 = 0;
    for (int j = -COVERAGE_AVG_BUFF; j <= COVERAGE_AVG_BUFF; ++j) {
      c1 += i->getCoverageAtPosition(b1.gr.chr, b1.gr.pos1 + j);
      c2 += i->getCoverageAtPosition(b2.gr.chr, b2.gr.pos1 + j);
    }
    // Average the two breakends, but only over ends whose coverage track was
    // actually populated. An end with zero coverage in `covs` is almost
    // always one that was never walked with get_coverage=true (e.g. an SV
    // mate region, or an interchromosomal partner), NOT a true zero-depth
    // locus — averaging it in would spuriously halve DP. Fall back to
    // whichever end has data; if neither does, depth is 0.
    const int ends = (c1 > 0 ? 1 : 0) + (c2 > 0 ? 1 : 0);
    allele.at(pref).cov = ends ? (c1 + c2) / ends / W : 0;
  }
  
}

// std::string BreakEnd::print(const SeqLib::BamHeader& h) const {
//   return gr.ToString(h) + " - " + id + " mapq " + std::to_string(mapq) + " subn " + std::to_string(sub_n);
// }

/*  std::ostream& operator<<(std::ostream& out, const BreakEnd& b) {
    out << b.gr << " - " << b.id << " mapq " << b.mapq << " subn " << b.sub_n << std::endl;
    return out;
    }*/
  

std::string BreakPoint::SampleInfo::toFileString(SVType svtype) const {

  std::stringstream pl;
  pl << phred_likelihoods[0] << ',' 
     << phred_likelihoods[1] << ',' 
     << phred_likelihoods[2];
  
  // std::stringstream gt;
  // gt << genotype_likelihoods[0] << ',' 
  //    << genotype_likelihoods[1] << ',' 
  //    << genotype_likelihoods[2];
  
  std::stringstream ss;

  //GT:AD:DP:SR:DR:GQ:PL:LO:LO_n:KC
  // KC (trailing) = SvABA2 somatic-safety net kmer-spanning read count:
  // unique reads carrying this BP's junction kmer that were excluded from
  // assembly/r2c (adapter/blacklist). Appended last so existing positional
  // parsing of fields 1-9 is unaffected (FillFromString case 10).
  if (svtype == SVType::INDEL)
    ss << std::setprecision(4)
       << genotype << ":"
       << std::max(alt, cigar) << ":"
       << cov << ":"
       << split << ":"
       << cigar << ":"
       << GQ << ":"
       << pl.str() << ":"
       << LO << ":"
       << LO_n << ":"
       << kmer_alt << ":"
       << cigar_near;   // CN: indel CIGARs within 4bp (normal: somatic veto)
  else
    ss << std::setprecision(4)
       << genotype << ":"
       << alt << ":"
       << cov << ":"
       << split << ":"
       << disc << ":"
       << GQ << ":"
       << pl.str() << ":"
       << LO << ":"
       << LO_n << ":"
       << kmer_alt;

  return ss.str();
  
}

void BreakPoint::SampleInfo::FillFromString(const std::string& s,
					    SVType svtype) { 
  
  std::string val;
  int count = 0;
  std::istringstream input(s);

  while (std::getline(input, val, ':')) {
    
    // tmp fix
    if (val.find("nan") != std::string::npos)
      val = "0";
    
    switch(++count) {

    case 1: genotype = val; break;      
    case 2: alt = std::stoi(val); break;
    case 3: cov = std::stoi(val); break;
    case 4: split = std::stoi(val); break;
    case 5: 
      if (svtype == SVType::INDEL)
	cigar = std::stoi(val);
      else
	disc = std::stoi(val);
      break;
    case 6: GQ = std::stod(val);  break;
    case 7: phred_likelihoods = svabaUtils::parsePLString(val);  break;
    case 8: LO =   std::stod(val); break;
    case 9: LO_n = std::stod(val); break;
    // SvABA2 somatic-safety net: trailing KC (kmer-spanning read count).
    // Optional for back-compat with pre-KC bps.txt rows (older files just
    // won't have a 10th field, so this case never fires and kmer_alt stays 0).
    case 10: kmer_alt = std::stoi(val); break;
    // Indel-only trailing CN (reads with an indel CIGAR within 4bp of this
    // one). Feeds the normal-side somatic veto, so refilter needs it.
    case 11: if (svtype == SVType::INDEL) cigar_near = std::stoi(val); break;
    }
  }

}

// void BreakPoint::__rep(int rep_num, std::string& rseq, bool fwd) {
  
//   // move left and right from breakend 1
//   //int replen = 0;
//   //int curr_replen = 1;
//   rseq = "";
  
//   // return if we are too close to the edge for some reason
//   if (b1.cpos > (int)seq.length() - 5)
//     return;
  
//   const int REP_BUFF = 50;
  
//   std::string sss = seq;
//   if (!fwd)
//     std::reverse(sss.begin(), sss.end());
//   int cpos = b1.cpos + 1;
//   if (!fwd)
//     cpos = seq.length() - b1.cpos;
  
//   int i = cpos; //b1.cpos + 1;
//   int stop = std::min((int)seq.length() - 1, cpos + REP_BUFF); //fwd ? std::min((int)seq.length() - 1, b1.cpos + REP_BUFF) : std::max(0, b1.cpos - REP_BUFF);
//   int end = -1;
  
//   bool no_rep = true;
  
//   assert(stop - i < 80);
  
//   std::string c = sss.substr(cpos, std::min(rep_num, (int)seq.length() -  cpos));
  
//   i += rep_num; //*fr;
  
//   for (; i < stop; i+= rep_num) {
    
//     if (i >= (int)seq.length() - 1 || i + rep_num > (int)seq.length()) // shouldn't happen, but ensures no substr errors
//       break;
    
//     // terminating
//     if (c != sss.substr(i,rep_num)) { // || i >= (stop - rep_num)) {
      
//       end = i;
//       break;
      
//     } else {
      
//       no_rep = false;
//       //curr_replen += rep_num;
//     }
//   }
  
//   if (end == -1)
//     end = stop;
  
//   if (!no_rep)
//     rseq = sss.substr(cpos, std::min(end - cpos, (int)seq.length() - cpos));
// }

std::string BreakEnd::hash(int offset) const {
  
  return (std::to_string(gr.chr) + ":" + std::to_string(gr.pos1 + offset));
  
}

bool BreakPoint::hasMinimal() const {
  int count;
  count = dc.tcount + dc.ncount + t.split + n.split;
  
  if (local == LocalAlignment::FROM_DISTANT_REGION)
    return false;
  
  if (count >= 2)
    return true;
  
  return false;
}

std::string BreakPoint::getHashString() const {

  if (!isIndel())
    return "";

  bool isdel = insertion.length() == 0;
  std::string st = std::to_string(b1.gr.chr) +
    "_" + std::to_string(b1.gr.pos1) +  
    "_" + std::to_string(this->getSpan()) +
    (isdel ? "D" : "I");
  
  return st;
  
}

void BreakPoint::setLocal(const GenomicRegion& window) {
  
  b1.setLocal(window);
  b2.setLocal(window);

  assert(b1.local != LocalAlignment::NOTSET);
  assert(b2.local != LocalAlignment::NOTSET);

  // if this was already set as a non-variant local re-alignment
  // during alignedContig construction, then that has precedent
  if (local == LocalAlignment::NONVAR_LOCAL_REALIGNMENT)
    return;
  
  // set the BreakPoint level local flag
  if (b1.local == LocalAlignment::FROM_LOCAL_REGION ||
      b2.local == LocalAlignment::FROM_LOCAL_REGION)
    local = LocalAlignment::FROM_LOCAL_REGION;
  else
    local = LocalAlignment::FROM_DISTANT_REGION;
}

void BreakEnd::setLocal(const GenomicRegion& window) {

  assert(local == LocalAlignment::NOTSET);
  if (gr.GetOverlap(window))
    local = LocalAlignment::FROM_LOCAL_REGION;
  else
    local = LocalAlignment::FROM_DISTANT_REGION;
}

void BreakPoint::SampleInfo::UpdateAltCounts() {
  
  // get unique qnames
  std::unordered_set<std::string> qn;
  for (auto& r : supporting_reads) {
    size_t posr = r.find("_", 5) + 1; // extract the qname from tXXX_XXX_QNAME
    qn.insert(r.substr(posr, r.length() - posr));
  }
  
  // alt count is max of cigar or unique qnames (includes split and discordant)
  alt = std::max((int)qn.size(), cigar);
  
}


// bool ReducedBreakPoint::operator<(const ReducedBreakPoint& bp) const { 

//   //ASDIS > ASSMB > COMP > DSCRD
//   if (std::strcmp(evidence,bp.evidence) < 0) // <
//     return true;
//   else if (std::strcmp(evidence, bp.evidence) > 0) // >
//     return false;
  
//   if (cov > bp.cov)
//     return true;
//   else if (cov < bp.cov)
//     return false;

//   //if (nsplit > bp.nsplit) 
//   //  return true;
//   //else if (nsplit < bp.nsplit)
//   //  return false;
  
//   //if (tsplit > bp.tsplit)
//   //  return true;
//   //else if (tsplit < bp.tsplit)
//   //  return false;
  
//   //if (dc.ncount > bp.dc.ncount)
//   //  return true;
//   //else if (dc.ncount < bp.dc.ncount)
//   //  return false;
  
//   //if (dc.tcount > bp.dc.tcount)
//   // return true;
//   //else if (dc.tcount < bp.dc.tcount)
//   // return false;

//   // break the tie somehow
//   if (cname > bp.cname)
//     return true;
//   else if (cname < bp.cname)
//     return false;
  
//   return false;
// }

// std::ostream& operator<<(std::ostream& os, const ReducedBreakEnd& rbe) {
//     // Example format: [Chr Name: genomic_region (MapQ, SubN, NM)]
//     // Adjust formatting as needed
//      os << rbe.gr << " ("
//        << "MapQ: " << static_cast<int>(rbe.mapq) << ", "
//        << "SubN: " << static_cast<int>(rbe.sub_n) << ", "
//        << "NM: " << static_cast<int>(rbe.nm) << ")]";
//     return os;
// }

// make a breakpoint from a discordant cluster 
BreakPoint::BreakPoint(DiscordantCluster& tdc,
		       DiscordantClusterMap& dmap, 
		       const GenomicRegion& region,
		       const SvabaSharedConfig* sc_) : sc(sc_) {

  svtype = SVType::DSCRD;

  // instantiate the SampleInfo objects for each BAM
  for (auto const& p : sc->prefixes) {
    allele.try_emplace(p);
  }  
  
  num_align = 0;
  dc = tdc;
  
  std::string chr_name1, chr_name2;

  // not based on aligmnent of contig, so set as NA (-1)
  secondary = -1;
  
  try {
    // if this throw error, it means that there are more chr in 
    // reads than in reference
    chr_name1 = sc->header.IDtoName(dc.m_reg1.chr);
    chr_name2 = sc->header.IDtoName(dc.m_reg2.chr);      
    //	chr_name1 = bwa->ChrIDToName(dc.m_reg1.chr); //bwa->ChrIDToName(tdc.reads.begin()->second.ChrID());
    //      chr_name2 = bwa->ChrIDToName(dc.m_reg2.chr); //bwa->ChrIDToName(tdc.reads.begin()->second.ChrID());
  } catch (...) {
    std::cerr << "Warning: Found mismatch between reference genome and BAM genome for discordant cluster " <<
      dc.print(sc->header) << std::endl;
    chr_name1 = "Unknown";
    chr_name2 = "Unknown";
  }
  
  assert(chr_name1.length());
  assert(chr_name2.length());
  
  int pos1 = (dc.m_reg1.strand == '+') ? dc.m_reg1.pos2 : dc.m_reg1.pos1;
  int pos2 = (dc.m_reg2.strand == '+') ? dc.m_reg2.pos2 : dc.m_reg2.pos1;

  b1.gr = GenomicRegion(dc.m_reg1.chr, pos1, pos1);
  b2.gr = GenomicRegion(dc.m_reg2.chr, pos2, pos2);
  b1.mapq = dc.mapq1;
  b2.mapq = dc.mapq2;
  b1.gr.strand = dc.m_reg1.strand;
  b2.gr.strand = dc.m_reg2.strand;
  
  // set the alt counts, counting only unique qnames
  std::unordered_map<std::string, std::unordered_set<std::string>> alt_counts;
  for (auto const& p : sc->prefixes) {
    alt_counts.try_emplace(p);
}
  
  // add the supporting read info to alleles
  auto process = [this, &alt_counts](auto& container){
    for (auto& [_, rec] : container) {
      const auto& prefix = rec->Prefix();
      
      auto ait = allele.find(prefix);
      ait->second.supporting_reads.insert(rec->UniqueName());
      
      auto act = alt_counts.find(prefix);
      act->second.insert(rec->Qname());
    }
  };
  process(dc.reads);
  process(dc.mates);  
  
  // add the alt counts
  for (auto& [pref,al] : allele) {
    al.disc = alt_counts[pref].size(); //allele[i.first].supporting_reads.size();
    al.UpdateAltCounts();
    //i.second.alt = i.second.disc;
  }
  
  // Use the discordant cluster's own ID as the contig-column identifier for
  // DSCRD breakpoints. This makes the bps.txt contig column join 1:1 with the
  // `id` column of discordant.txt.gz AND the `DC:Z` read tag in
  // discordant.bam, so a cluster can be traced across all three outputs by one
  // string. (Previously this used toRegionString()+region suffix, a different
  // spelling that matched neither — see scripts/discordant_for_cluster.sh.)
  cname = dc.ID().empty()
    ? (dc.toRegionString(sc->header) + "__" + std::to_string(region.chr+1) + "_" +
       std::to_string(region.pos1) + "_" + std::to_string(region.pos2) + "D")
    : dc.ID();
  
  // check if another cluster overlaps, but different strands
  if (getSpan() > 800 || getSpan() == -1) { // only check for large events.
    for (auto& [_,d] : dmap) {
      
      // don't overlap if on different chr, or same event
      if (dc.m_reg1.chr != d.m_reg1.chr || dc.m_reg2.chr != d.m_reg2.chr || d.ID() == dc.ID())
	continue;
      
      // isolate and pad
      GenomicRegion gr1 = d.m_reg1;
      GenomicRegion gr2 = d.m_reg2;
      gr1.Pad(100);
      gr2.Pad(100);
      
      if (dc.m_reg1.GetOverlap(gr1) && dc.m_reg2.GetOverlap(gr2))
	if (dc.m_reg1.strand != d.m_reg1.strand || dc.m_reg2.strand != d.m_reg2.strand) {
	  dc.m_id_competing = d.ID();
	  tdc.m_id_competing = d.ID();
	  d.m_id_competing = dc.ID();
	}
    }
  }
}


void BreakPoint::indelCigarCheck(const CigarMapMap& cmap) {

  if (!isIndel())
    return;

  // get the hash count for this
  std::string hash = getHashString();

  // tally the number of reads that have cigar that support this
  // NB: the totalling for tumor, normal occur late in scoreBreakpoints
  for (auto& [sample,si] : allele) {
    size_t val = cmap.at(sample).count(hash) ? cmap.at(sample).at(hash) : 0;
    //std::cerr << " OG HASH VAL " << val << " hash " << hash << " sample " << sample << std::endl;
    si.cigar += val;
  }

  // "Nearby" CIGAR indels (CN): normal reads carrying the SAME kind of indel
  // (D vs I) of about the same length (±CIGAR_NEAR_LEN_TOL) within
  // ±CIGAR_NEAR_BUFFER bp of this one. These are the same event placed a few
  // bp differently by the aligner (repeat/left-alignment ambiguity), so in the
  // normal they count as evidence for the variant (somatic veto, see
  // score_somatic). The exact position+length match is already in `cigar`.
  //
  // Until 2.5.1 this matched ANY indel type of ANY length 1..span+4 within
  // ±4 bp. At homopolymers / microsatellites one or two normal reads with an
  // unrelated slippage indel are routine, so true somatic indels with zero
  // normal alt reads were flipped to germline (≈57 lost events on the
  // 10,917-SV simulation; the main cause of the 2025-09 release's recall
  // collapse).
  const int span = getSpan();
  const bool isdel = insertion.empty();
  const char kind = isdel ? 'D' : 'I';
  const int CIGAR_NEAR_BUFFER = 4;
  const int CIGAR_NEAR_LEN_TOL = 1;
  const std::string thischr = std::to_string(b1.gr.chr) + "_";
  for (int i = -CIGAR_NEAR_BUFFER; i <= CIGAR_NEAR_BUFFER; i++) {
    for (int len = std::max(1, span - CIGAR_NEAR_LEN_TOL);
         len <= span + CIGAR_NEAR_LEN_TOL; len++) {
      const std::string st = thischr + std::to_string(b1.gr.pos1 + i) + "_" +
                             std::to_string(len) + kind;
      if (hash == st)
        continue; // exact match already counted in `cigar`
      for (auto& [sample, si] : allele) {
        auto f = cmap.at(sample).find(st);
        if (f != cmap.at(sample).end())
          si.cigar_near += f->second;
      }
    }
  }

  // alt = max(unique supporting qnames, cigar-supported reads). The cigar
  // counts were only just added above, so recompute alt now: otherwise the
  // LOD model scores the pre-cigar alt while the bps/VCF AD column prints
  // max(alt, cigar), and `svaba refilter` (which can only read AD) re-scores
  // a different count than the run did.
  for (auto& [sample, si] : allele)
    si.UpdateAltCounts();
}













namespace {
// split a tab-delimited line (keeps empty fields)
inline std::vector<std::string> split_tabs(const std::string& s) {
    std::vector<std::string> out;
    out.reserve(48);
    std::string cur;
    cur.reserve(64);
    for (char c : s) {
        if (c == '\t') { out.push_back(cur); cur.clear(); }
        else if (c != '\r' && c != '\n') { cur.push_back(c); }
    }
    out.push_back(cur);
    return out;
}

inline long to_long(const std::string& s) {
    if (s.empty()) return 0;
    return std::stol(s);
}
inline int to_int(const std::string& s) {
    if (s.empty()) return 0;
    return std::stoi(s);
}
inline double to_double(const std::string& s) {
    if (s.empty()) return 0.0;
    return std::stod(s);
}
inline char parse_strand(const std::string& s) {
    return s.empty() ? '.' : s[0]; // expect '+' or '-'
}

inline std::string upper(std::string v){
    std::transform(v.begin(), v.end(), v.begin(),
                   [](unsigned char c){ return std::toupper(c); });
    return v;
}

// Map type string to SVType enum; adjust cases to match your enum names.
inline SVType parse_svtype(const std::string& s_in) {
    const std::string s = upper(s_in);
    if (s == "NOTSET") return SVType::NOTSET;
    if (s == "TSI_LOCAL") return SVType::TSI_LOCAL; 
    if (s == "TSI_GLOBAL") return SVType::TSI_GLOBAL;
    if (s == "ASSMB") return SVType::ASSMB;
    if (s == "ASDIS") return SVType::ASDIS;
    if (s == "DSCRD") return SVType::DSCRD;
    if (s == "INDEL") return SVType::INDEL;
    return SVType::NOTSET;
}

// Map somatic field to SomaticState enum; tweak to match your enum.
inline SomaticState parse_somatic(const std::string& s_in) {
    const std::string s = upper(s_in);
    if (s_in == "1") return SomaticState::SOMATIC_LOD;
    // NOTSET is written for rows that were never somatic-scored (BLACKLIST:
    // scoreBreakpoint returns before score_somatic). Keep it so refilter /
    // tovcf round-trip the column instead of turning it into "0".
    if (s == "NOTSET") return SomaticState::NOTSET;
    return SomaticState::NORMAL_LOD;
}

// stod that tolerates "NA", ".", "".
inline double stod_safe(const std::string& s) {
    if (s.empty()) return 0.0;
    std::string u; u.reserve(s.size());
    for (char c: s) u.push_back(std::toupper(static_cast<unsigned char>(c)));
    if (u == "NA" || u == ".") return 0.0;
    return std::stod(s);
}
  
} // namespace


BreakPoint::BreakPoint(const std::string& line, const SvabaSharedConfig* _sc)
: sc(_sc)
{
  if (!line.empty() && line[0] == '#') {
    throw std::invalid_argument("BreakPoint: header/comment line cannot be parsed as data");
  }
  
  const auto tok = split_tabs(line);
  // Minimum supported = 41 (legacy pre-SvABA2.0 dumps: core columns through
  // contig_conf2, no refilter-roundtrip additions). When we see >= 51 we
  // know the file carries the SvABA2.0 cpos/match/cov/local/flip columns
  // and we parse them in. This keeps the parser backward-compatible with
  // bps.txt.gz files produced by older svaba builds.
  if (tok.size() < 41) {
    throw std::runtime_error("BreakPoint parse error: expected at least 41 columns, got " + std::to_string(tok.size()));
  }
  int i = 0;
  // Lambda to safely parse an int from a token, tolerating empty / "x" / non-
  // numeric values that older dumps sometimes emit for unset sentinels.
  auto to_int_safe = [](const std::string& s, int def) -> int {
    if (s.empty() || s == "x" || s == "NA" || s == "nan") return def;
    try { return std::stoi(s); } catch (...) { return def; }
  };
  auto to_double_safe = [](const std::string& s, double def) -> double {
    if (s.empty() || s == "x" || s == "NA" || s == "nan") return def;
    try { return std::stod(s); } catch (...) { return def; }
  };
  
  // ---- fixed columns (1..39) ----
  const std::string chr1 = tok[i++];
  const long pos1_1idx   = to_long(tok[i++]);
  const char s1          = tok[i++].empty() ? '.' : tok[i-1][0];
  
  const std::string chr2 = tok[i++];
  const long pos2_1idx   = to_long(tok[i++]);
  const char s2          = tok[i++].empty() ? '.' : tok[i-1][0];
  
  ref = tok[i++];                          // 7
  alt = tok[i++];                          // 8
    /* span */ (void)to_int(tok[i++]);       // 9

    a.split      = to_int(tok[i++]);         // 10
    a.alt        = to_int(tok[i++]);         // 11
    a.cov        = to_int(tok[i++]);         // 12
    a.cigar      = to_int(tok[i++]);         // 13
    a.cigar_near = to_int(tok[i++]);         // 14

    dc.mapq1 = to_int(tok[i++]);             // 15
    dc.mapq2 = to_int(tok[i++]);             // 16
    dc.ncount = to_int(tok[i++]);            // 17
    dc.tcount = to_int(tok[i++]);            // 18

    b1.mapq = to_int(tok[i++]);              // 19
    b2.mapq = to_int(tok[i++]);              // 20
    b1.nm   = to_int(tok[i++]);              // 21
    b2.nm   = to_int(tok[i++]);              // 22
    b1.as   = to_int(tok[i++]);              // 23
    b2.as   = to_int(tok[i++]);              // 24
    b1.sub  = to_int(tok[i++]);              // 25
    b2.sub  = to_int(tok[i++]);              // 26

    homology   = tok[i++]; if (homology   == "x") homology.clear();      // 27
    insertion  = tok[i++]; if (insertion  == "x") insertion.clear();     // 28
    repeat_seq = tok[i++]; if (repeat_seq == "x") repeat_seq.clear();    // 29

    cname      = tok[i++];                    // 30
    num_align  = to_int(tok[i++]);            // 31
    confidence = tok[i++];                    // 32

    svtype    = parse_svtype(tok[i++]);       // 33
    quality   = to_int(tok[i++]);             // 34
    secondary = to_int(tok[i++]);             // 35

    somatic = parse_somatic(tok[i++]);        // 36
    LO_s    = stod_safe(tok[i++]);            // 37
    max_lod = stod_safe(tok[i++]);            // 38

    rs = tok[i++]; if (rs == "x") rs.clear(); // 39

    // ---- contig-confidence columns (40..41) -- previously skipped by this
    // ---- parser, which caused the first two trailing tokens to be misread
    // ---- as sample blocks. Now round-tripped correctly.
    b1.contig_conf = to_double_safe(tok[i++], 1.0);  // 40
    b2.contig_conf = to_double_safe(tok[i++], 1.0);  // 41

    // ---- SvABA2.0 refilter-roundtrip columns (42..51). Optional: only
    // ---- parse if present, so we remain backward-compatible with older
    // ---- bps.txt.gz files (which stop at 41 + per-sample blocks).
    // ----
    // ---- Detection heuristic: per-sample blocks are colon-delimited
    // ---- (GT:AD:DP:SR:...) and start with a genotype. So we use: "if
    // ---- tok[41] is not a sample block (is_sample_tok) AND there are at
    // ---- least 10 more tokens, it's the new format". The optional columns
    // ---- below use the same test ("colon-test" in older comments). Robust
    // ---- against unusual sample counts and doesn't need to know n_bams
    // ---- at parse time.
    // A per-sample block always starts with a genotype and a colon
    // ("0/1:", "1/1:", "./.:"). Core columns are told apart from it by that
    // prefix, not by "contains no ':'": contig names can contain colons
    // (GRCh38 HLA alts, e.g. disc_cluster FR_chr1_19473016___HLA-DQB1*02:02:01_3513).
    auto is_sample_tok = [](const std::string& t) {
      auto gt = [](char c) { return c == '.' || (c >= '0' && c <= '9'); };
      return t.size() >= 4 && gt(t[0]) && (t[1] == '/' || t[1] == '|') && gt(t[2]) && t[3] == ':';
    };
    const bool has_new_core_cols =
      (tok.size() >= static_cast<size_t>(i) + 10) &&
      (!is_sample_tok(tok[static_cast<size_t>(i)]));

    if (has_new_core_cols) {
      b1.cpos                = to_int_safe(tok[i++], -1);  // 42
      b2.cpos                = to_int_safe(tok[i++], -1);  // 43
      left_match             = to_int_safe(tok[i++], -1);  // 44
      right_match            = to_int_safe(tok[i++], -1);  // 45
      split_cov_bounds.first  = to_int_safe(tok[i++], 0);  // 46
      split_cov_bounds.second = to_int_safe(tok[i++], 0);  // 47
      const int l1           = to_int_safe(tok[i++], 0);   // 48
      const int l2           = to_int_safe(tok[i++], 0);   // 49
      auto to_local = [](int v) -> LocalAlignment {
        switch (v) {
          case 1:  return LocalAlignment::NONVAR_LOCAL_REALIGNMENT;
          case 2:  return LocalAlignment::FROM_LOCAL_REGION;
          case 3:  return LocalAlignment::FROM_DISTANT_REGION;
          default: return LocalAlignment::NOTSET;
        }
      };
      b1.local               = to_local(l1);
      b2.local               = to_local(l2);
      contig_len             = to_int_safe(tok[i++], 0);   // 50
      flipped_on_contig      = (to_int_safe(tok[i++], 0) != 0); // 51

      // SvABA2.0 v3: optional col 52 = bp_id. Same "no colons" test used
      // above for cols 42..51: per-sample blocks are colon-delimited
      // (GT:AD:DP:SR:...), while bp_id is a plain `bpTTTNNNNNNNN` string.
      // If the next token is non-colon AND there are >= n_samples_expected
      // tokens left after it, we treat it as the bp_id column. Older dumps
      // (pre-v3, 51 core cols) skip this and leave bp->id empty; the VCF
      // emitter falls back to its legacy hash-based id in that case.
      if (static_cast<size_t>(i) < tok.size() &&
          !is_sample_tok(tok[static_cast<size_t>(i)])) {
        const std::string& maybe_bp_id = tok[static_cast<size_t>(i)];
        // bp_id always starts with "bp" or is "." (unset sentinel). Guard
        // against a malformed input that happens to have a non-colon
        // token here that isn't actually a bp_id.
        if (maybe_bp_id == "." ||
            (maybe_bp_id.size() >= 2 && maybe_bp_id[0] == 'b' && maybe_bp_id[1] == 'p')) {
          id = (maybe_bp_id == "." ? std::string() : maybe_bp_id);  // 52
          ++i;

          // SvABA2.0 v4: optional col 53 = jxn_kmer. Same colon-test:
          // a 20bp ACGTN string (or ".") never contains ':'. Cached
          // verbatim onto bp->jxn_kmer so re-emission round-trips
          // correctly (we don't have `seq` post-parse, so we can't
          // recompute the window).
          if (static_cast<size_t>(i) < tok.size() &&
              !is_sample_tok(tok[static_cast<size_t>(i)])) {
            const std::string& maybe_kmer = tok[static_cast<size_t>(i)];
            const bool looks_like_kmer = (maybe_kmer == ".") ||
              std::all_of(maybe_kmer.begin(), maybe_kmer.end(),
                          [](char c){ return c == 'A' || c == 'C' ||
                                              c == 'G' || c == 'T' || c == 'N'; });
            if (looks_like_kmer) {
              jxn_kmer = (maybe_kmer == ".") ? std::string() : maybe_kmer;
              ++i;

              // SvABA2.0 v5: optional col 54 = disc_cluster id. Same colon
              // test — a cluster id (e.g. FR_chr1_100___chr5_200) or "."
              // never contains ':', while per-sample blocks always do. Cached
              // so re-emission round-trips (the live `dc` is gone post-parse).
              if (static_cast<size_t>(i) < tok.size() &&
                  !is_sample_tok(tok[static_cast<size_t>(i)])) {
                const std::string& maybe_dc = tok[static_cast<size_t>(i)];
                disc_cluster = (maybe_dc == ".") ? std::string() : maybe_dc;
                ++i;

                // SvABA2 v6: optional col 55 = repeat_anno, col 56 = poly_a.
                // Same colon-test (both are ':'-free; per-sample blocks always
                // contain ':'). Cached so refilter/tovcf round-trip even
                // without --annotation loaded.
                if (static_cast<size_t>(i) < tok.size() &&
                    !is_sample_tok(tok[static_cast<size_t>(i)])) {
                  const std::string& maybe_anno = tok[static_cast<size_t>(i)];
                  repeat_anno = (maybe_anno == ".") ? std::string() : maybe_anno;
                  ++i;
                  if (static_cast<size_t>(i) < tok.size() &&
                      !is_sample_tok(tok[static_cast<size_t>(i)])) {
                    poly_a_len = to_int_safe(tok[static_cast<size_t>(i)], 0);
                    ++i;

                    // SvABA2 v7: optional cols 57-58 = matchlen1, matchlen2.
                    // Plain integers (':'-free). Absent in older dumps, which
                    // leave matchlen at -1 (= unknown; the scorer's matchlen
                    // gates then pass instead of firing).
                    if (static_cast<size_t>(i) + 1 < tok.size() &&
                        !is_sample_tok(tok[static_cast<size_t>(i)]) &&
                        !is_sample_tok(tok[static_cast<size_t>(i) + 1])) {
                      b1.matchlen = to_int_safe(tok[static_cast<size_t>(i)], -1);
                      b2.matchlen = to_int_safe(tok[static_cast<size_t>(i) + 1], -1);
                      i += 2;

                      // SvABA v8: optional cols 59-60 = me_info, me_event
                      // (both ':'-free). me_side is recovered from me_info's
                      // last field so refilter re-scores MEI rows the same way.
                      if (static_cast<size_t>(i) + 1 < tok.size() &&
                          !is_sample_tok(tok[static_cast<size_t>(i)]) &&
                          !is_sample_tok(tok[static_cast<size_t>(i) + 1])) {
                        const std::string& mi = tok[static_cast<size_t>(i)];
                        const std::string& me = tok[static_cast<size_t>(i) + 1];
                        me_info  = (mi == ".") ? std::string() : mi;
                        me_event = (me == ".") ? std::string() : me;
                        me_side = 0;
                        if (!me_info.empty()) {
                          const auto sl = me_info.find_last_of('/');
                          if (sl != std::string::npos)
                            me_side = to_int_safe(me_info.substr(sl + 1), 0);
                        }
                        i += 2;

                        // v9: optional col 61 = homol_ne (':'-free)
                        if (static_cast<size_t>(i) < tok.size() &&
                            !is_sample_tok(tok[static_cast<size_t>(i)])) {
                          homology_ne = tok[static_cast<size_t>(i)];
                          if (homology_ne == "x" || homology_ne == ".") homology_ne.clear();
                          ++i;
                        }
                      }
                    }
                  }
                }
              }
            }
          }
        }
      }
    } else {
      // Legacy dump: leave the new fields at their defaults. The PASS /
      // assembly-only filters that depend on these will degrade gracefully
      // (e.g. local=NOTSET, cpos=-1, split_cov_bounds={0,0}), and the
      // refilter flow should prefer the dumped `confidence` string in that
      // case rather than recomputing.
      b1.cpos = -1; b2.cpos = -1;
      left_match = -1; right_match = -1;
      split_cov_bounds = {0, 0};
      b1.local = LocalAlignment::NOTSET;
      b2.local = LocalAlignment::NOTSET;
      contig_len = 0;
      flipped_on_contig = false;
    }

    // Genomic regions (file is 1-based; internal is 0-based)
    b1.gr.chr    = sc->header.Name2ID(chr1); b1.gr.pos1 = static_cast<int>(pos1_1idx - 1);
    b1.gr.pos2   = b1.gr.pos1; b1.gr.strand = s1;
    b2.gr.chr    = sc->header.Name2ID(chr2); b2.gr.pos1 = static_cast<int>(pos2_1idx - 1);
    b2.gr.pos2   = b2.gr.pos1; b2.gr.strand = s2;

    // Top-level `local` is a summary derived from (b1.local, b2.local). The
    // original scorer sets it as: FROM_LOCAL_REGION if either end is local,
    // else FROM_DISTANT_REGION (see ~line 2045 in scoreBreakpoint path).
    // We only set it here if we read a valid per-end local from the dump;
    // otherwise leave NOTSET so the caller can rescore.
    if (b1.local != LocalAlignment::NOTSET || b2.local != LocalAlignment::NOTSET) {
      if (b1.local == LocalAlignment::FROM_LOCAL_REGION ||
          b2.local == LocalAlignment::FROM_LOCAL_REGION)
        local = LocalAlignment::FROM_LOCAL_REGION;
      else
        local = LocalAlignment::FROM_DISTANT_REGION;
    } else {
      local = LocalAlignment::NOTSET;
    }
    imprecise = 0;
    pass      = 0;  // unreliable — downstream code should gate on confidence

    // ---- trailing per-sample fields (map by order to sc->opts.bams) ----
    const size_t rem = tok.size() - static_cast<size_t>(i);
    std::vector<std::string> bam_list;
    for (const auto& [pref,_] : sc->opts.bams)
      bam_list.push_back(pref);
    const size_t nsamples_expected = bam_list.size();
    
    if (rem < nsamples_expected) {
      std::cerr << "Warning: BreakPoint parse: trailing sample fields fewer than expected ("
		<< rem << " < " << nsamples_expected << ").\n";
    }
    
    const size_t nsamples = std::min(rem, nsamples_expected);
    for (size_t j = 0; j < nsamples; ++j) {
      // sample key = first 4 chars of sc->opts.bams[j]
        const std::string& bam = bam_list[j];
        const size_t key_len = std::min<size_t>(4, bam.size());
        const std::string key = bam.substr(0, key_len);

        SampleInfo si;
        si.FillFromString(tok[i + static_cast<int>(j)], svtype);
        allele[key] = std::move(si);
    }

    // Optionally warn if there are extra tokens beyond expected samples
    if (rem > nsamples_expected) {
        std::cerr << "Warning: BreakPoint parse: " << (rem - nsamples_expected)
                  << " extra trailing token(s) ignored.\n";
    }
}

// SvABA v8: mobile-element insertion annotation -- see BreakPoint.h.
void BreakPoint::setMobileElement(int side, const std::string& family, const std::string& name,
                                  int cstart, int cend, char strand, int polya) {
  me_side = side;
  me_info = family + "/" + name + "/" + std::to_string(cstart) + "-" + std::to_string(cend) +
            "/" + std::string(1, strand) + "/" + std::to_string(polya) + "/" + std::to_string(side);
}

// SvABA v8: assembly call whose one side is mobile-element sequence (me_side 1
// or 2). That side's alignment is to an arbitrary reference copy of the
// element, so its MAPQ / NM / AS / match length / blacklist status say nothing
// about the call and are not gated; every alignment gate is applied to the
// anchor (insertion-site) side instead. Read-count sufficiency stays with the
// LOD model, as for every other SV.
void BreakPoint::score_mei() {
  const BreakEnd& an = meAnchor();
  const int num_split = t.split + n.split;
  const int ma = an.matchlen >= 0 ? an.matchlen : UNKNOWN_MATCHLEN;
  const float asf = an.matchlen > 0 ? static_cast<float>(an.as) / static_cast<float>(an.matchlen) : 1.0f;
  const int ctg_len = seq.empty() ? contig_len : static_cast<int>(seq.length());

  if (an.local == LocalAlignment::FROM_DISTANT_REGION)
    confidence = "NOLOCAL";
  else if (num_split > 1 && nsplit_starts >= 0 && nsplit_starts <= 1)
    confidence = "DUPREADS";
  else if (ctg_len > 0 && ctg_len < sc->readlen + 30)
    confidence = "TOOSHORT";
  else if (an.mapq < 30)
    confidence = "LOWMAPQ";
  else if (an.nm >= 10 || asf < 0.8f)
    confidence = "LOWAS";
  else if (ma < 40)
    confidence = "LOWMATCHLEN";
  else if (an.contig_conf < svaba::kContigConfPassThreshold)
    confidence = "WEAKCONTIG";
  else
    confidence = "PASS";
}

void BreakPoint::poolSupportInto(std::map<std::string, std::unordered_set<std::string>>& pooled) const {
  for (const auto& [pref, al] : allele)
    pooled[pref].insert(al.supporting_reads.begin(), al.supporting_reads.end());
}

void BreakPoint::setPooledSupport(const std::map<std::string, std::unordered_set<std::string>>& pooled) {
  for (auto& [pref, al] : allele) {
    auto it = pooled.find(pref);
    if (it == pooled.end()) continue;
    al.supporting_reads = ReadNameSet(it->second.begin(), it->second.end());
    al.split = static_cast<int>(al.supporting_reads.size());
    al.UpdateAltCounts();
  }
}

void BreakPoint::setTransduction(int src_side, const std::string& src, int len, int polya) {
  me_side = src_side;
  me_info = "TD/" + src + "/1-" + std::to_string(len) + "/./" + std::to_string(polya) + "/" +
            std::to_string(src_side);
}
