#include "AlignedContig.h"
#include "SvabaUtils.h"
#include "ContigAlignmentScore.h"
#include "R2CDatabase.h"
#include "MobileElement.h"

#include <cctype>
#include <iomanip>
#include <sstream>
#include <unordered_set>

// SvABA2.0: the old ASCII emitter (printToAlignmentsFile → alignments.txt.gz)
// and its support header PlottedRead.h have been removed. The intermediate
// TSV emitter (printToR2CTsv / r2cTsvHeader) is also gone in v4 — r2c data
// now writes directly into per-thread SQLite databases via writeToR2cDb,
// which postprocess merges into ${ID}.r2c.db. The viewer is
// docs/r2c_db_explorer.html (sql.js, runs queries client-side).

// bav is all of the alignments of the contig to the reference
AlignedContig::AlignedContig(BamRecordPtrVector& bav,
			     const GenomicRegion& region, 
			     const SvabaSharedConfig* sc_,
			     const SeqLib::RefGenome* ref) : ref_genome(ref), sc(sc_) {
  
  if (!bav.size())
    return;
  
  // find the longest sequence, taking the first one.
  // make sure sequence dir is set to same as first alignment
  for (const auto& i : bav) {
    if (i->Sequence().length() > m_seq.length()) {
      if (i->ReverseFlag() == bav.front()->ReverseFlag()) {
	m_seq = i->Sequence();
      } else {
	m_seq = i->Sequence();
	SeqLib::rcomplement(m_seq);
      }
    }
  }
  
  // set the sequence. Convention is store as it came off
  // the assembler for first alignment
  if (bav.front()->ReverseFlag()) 
    SeqLib::rcomplement(m_seq);

  // instantiate coverage of reads on the contig
  aligned_coverage = std::vector<int>(m_seq.length(), 0);
  
  // find the number of primary alignments
  size_t num_align = 0;
  for (const auto& i : bav)
    if (!i->SecondaryFlag())
      ++num_align;
  
  // make the individual alignments and add
  for (auto& i : bav) {
    bool flip = (m_seq != i->Sequence()); // if the seq was flipped, need to flip the AlignmentFragment
    if (!i->SecondaryFlag()) {
      m_frag_v.emplace_back(AlignmentFragment(i, flip, region, sc));
      m_frag_v.back().num_align = num_align;
    } else if (m_frag_v.size()) {
      m_frag_v.back().secondaries.emplace_back(AlignmentFragment(i, flip, region, sc));
    } else {
      throw std::runtime_error("Secondary alignment encountered with no primary.");
    }

    // set the sequence for the aligned contig in the flipped (or not) orientation
    //m_frag_v.back().m_seq = m_seq;
    
    // set the aligned coverage
    SeqLib::Cigar cig = i->GetCigar();
    size_t p = 0;
    if (!i->SecondaryFlag())
      for (auto& c : cig) {
	for (size_t j = 0; j < c.Length(); ++j) {
	  if (c.Type() == 'M' || c.Type() == 'I')  // consumes contig and not clip
	    ++aligned_coverage[p];
	  if (c.ConsumesQuery() || c.Type() == 'H') // consumes contig, move iterator
	    ++p;
	}
      }
  }
  
  if (!m_frag_v.size())
    throw std::runtime_error("AlignedContig - no AlignmentFragments made");

  // extract the indels on primary alignments
  for (auto& f : m_frag_v) 
    f.SetIndels();

  // sort fragments by order on fwd-strand contig
  // underneath this calls AlignmentFragment::operator<
  // which is defined based on the "flip-convention"
  // alignment position on the contig, NOT on the genome
  std::sort(m_frag_v.begin(), m_frag_v.end());
  
  // get rearrangement breaks out of it
  setMultiMapBreakPairs();

  // SvABA v8: tag mobile-element insertion junctions (before blacklist/scoring)
  annotateMobileElements();
  
  // filter indels that land too close to a multi-map break
  //filterIndelsAtMultiMapSites(5);
}

// void AlignedContig::filterIndelsAtMultiMapSites(size_t buff) {
  
//   if (m_frag_v.size() < 2)
//     return;
  
//   // make the ranges ON CONIG for the multimaps
//   SeqLib::GRC grc;
//   if (m_global_bp->b1.cpos > m_global_bp->b2.cpos) {
//     grc.add(SeqLib::GenomicRegion(0, m_global_bp->b2.cpos-buff, m_global_bp->b1.cpos+buff)); // homology
//   }
//     else {
//       grc.add(SeqLib::GenomicRegion(0, m_global_bp->b1.cpos-buff, m_global_bp->b2.cpos+buff)); // insertion	
//     }    
    
//     for (auto& i : m_local_breaks) {
//       if (i.b1.cpos > i.b2.cpos) {
// 	grc.add(SeqLib::GenomicRegion(0, i.b2.cpos-buff, i.b1.cpos+buff)); // homology
//       }
//       else {
// 	grc.add(SeqLib::GenomicRegion(0, i.b1.cpos-buff, i.b2.cpos+buff)); // insertion	
//       }
//     }
//     grc.CreateTreeMap();

//     // check if 
//     for (auto& i : m_frag_v) {
//       BPVec new_indel_vec;
//       for (auto& b : i.m_indel_breaks) {
// 	if (!grc.CountOverlaps(SeqLib::GenomicRegion(0, b.b1.cpos, b.b2.cpos)))
// 	  new_indel_vec.push_back(b);
//       }
//       i.m_indel_breaks = new_indel_vec;
//     }
    
//   }
  
SeqLib::GenomicRegionVector AlignedContig::getAsGenomicRegionVector() const {
  SeqLib::GenomicRegionVector g;
  for (auto& i : m_frag_v)
    g.push_back(i.m_align->AsGenomicRegion());
  return g;
}

// void AlignedContig::printContigFasta(std::ofstream& os) const {
//   os << ">" << getContigName() << std::endl;
//   os << getSequence() << std::endl;
// }

void AlignedContig::blacklist(SeqLib::GRC &grv) {
  
  // loop through the indel breaks and blacklist
  for (auto& i : m_frag_v) 
    for (auto& j : i.m_indel_breaks) 
      j->checkBlacklist(grv);
}

void AlignedContig::splitCoverage() { 
  
  // for (auto& i : m_local_breaks_secondaries) 
  //   i.splitCoverage(m_bamreads);
  
  // for (auto& i : m_global_bp_secondaries) 
  //   i->splitCoverage(m_bamreads);
  
  for (auto& i : m_frag_v) 
    for (auto& j : i.m_indel_breaks) 
      j->splitCoverage(m_bamreads);
  
  for (auto& i : m_local_breaks) 
    i->splitCoverage(m_bamreads);
  
  if (m_global_bp) 
    m_global_bp->splitCoverage(m_bamreads);
  
}

// ---------------------------------------------------------------------------
// SvABA2.0: structured re-plot format.
//
// writeToR2cDb persists this contig's info into a SQLite database via
// the per-thread R2CDatabase emitter. Schema (defined in R2CDatabase.cpp):
//
//   contigs(cname PK, contig_len, seq, frags, bps, n_reads)
//   reads  (cname FK, read_id, chrom, pos, flag, r2c_cigar, r2c_start,
//           r2c_rc, r2c_nm, support, split_bps, disc_bps, r2c_score,
//           native_score, seq)
//
// `frags` and `bps` retain the same nested-string encoding the older TSV
// used (so viewers can decode them with the same parser) — `|`-separated
// rows, `:`-separated fields within a row. We could promote those to
// proper relational tables in a follow-up, but the current shape works
// well for the typical query "give me everything on this contig".
//
// Per-thread isolation: this is called with the worker's own R2CDatabase,
// so SQLite never sees cross-thread access. Postprocess later merges the
// per-thread .db files via R2CDatabase::merge_from() (ATTACH + INSERT).
//
// Replaces the older printToR2CTsv emitter (which produced gzipped TSV
// rows for an ogzstream) and the even older printToAlignmentsFile ASCII
// art; same information content, just in a queryable form.
// ---------------------------------------------------------------------------

namespace {
// Serialize a SeqLib::Cigar to the standard string form (e.g. "30M1D15M")
// without relying on the overload of operator<< (which is fine but writes
// through a stream; we want a plain std::string for cell composition).
std::string r2cCigarString(const SeqLib::Cigar& c) {
  std::ostringstream oss;
  for (auto it = c.begin(); it != c.end(); ++it)
    oss << it->Length() << static_cast<char>(it->Type());
  return oss.str();
}
}  // namespace

void AlignedContig::writeToR2cDb(R2CDatabase& db,
                                 const SeqLib::BamHeader& h) const {
  const std::string cname = this->getContigName();

  // --- per-contig fields ------------------------------------------------

  // frags: "|"-separated rows; within a row, ":"-separated 10 fields:
  //   chr:pos:strand:cigar:mapq:cpos_break1:cpos_break2:gpos_break1:gpos_break2:flipped
  // Same encoding the legacy TSV used so existing viewer-side parsers
  // (frag chips in r2c_db_explorer / bps_explorer) work unchanged.
  std::string frags;
  for (size_t i = 0; i < m_frag_v.size(); ++i) {
    const auto& frag = m_frag_v[i];
    const auto& a = frag.m_align;
    if (!a) continue;
    if (!frags.empty()) frags.push_back('|');
    frags += a->ChrName(sc->header);
    frags += ':'; frags += std::to_string(a->Position());
    frags += ':'; frags += (a->ReverseFlag() ? '-' : '+');
    frags += ':'; frags += a->CigarString();
    frags += ':'; frags += std::to_string(a->MapQuality());
    frags += ':'; frags += std::to_string(frag.break1);
    frags += ':'; frags += std::to_string(frag.break2);
    frags += ':'; frags += std::to_string(frag.gbreak1);
    frags += ':'; frags += std::to_string(frag.gbreak2);
    frags += ':'; frags += (frag.flipped ? '1' : '0');
  }

  // bps: "|"-separated rows; within a row, ":"-separated 10 fields:
  //   kind:bp_id:chr1:pos1:strand1:chr2:pos2:strand2:span:insertion
  // kind ∈ {global, multi, indel}. bp_id is the unique BP identifier
  // assigned by svabaThreadUnit::next_bp_id() ("." if unset). insertion
  // is "." if none. Field count stays fixed at 10 regardless of row.
  auto bpCell = [&](const char* kind, const BreakPoint& bp) -> std::string {
    std::ostringstream os;
    os << kind << ':'
       << (bp.id.empty() ? std::string(".") : bp.id) << ':'
       << bp.b1.gr.ChrName(h) << ':' << bp.b1.gr.pos1 << ':'
       << (bp.b1.gr.strand ? bp.b1.gr.strand : '.') << ':'
       << bp.b2.gr.ChrName(h) << ':' << bp.b2.gr.pos1 << ':'
       << (bp.b2.gr.strand ? bp.b2.gr.strand : '.') << ':'
       << bp.getSpan() << ':'
       << (bp.insertion.empty() ? std::string(".") : bp.insertion);
    return os.str();
  };

  std::string bps;
  auto appendBp = [&](const std::string& cell) {
    if (!bps.empty()) bps.push_back('|');
    bps += cell;
  };
  if (m_global_bp) appendBp(bpCell("global", *m_global_bp));
  for (const auto& b : m_local_breaks) if (b) appendBp(bpCell("multi", *b));
  for (const auto& frag : m_frag_v)
    for (const auto& b : frag.m_indel_breaks)
      if (b) appendBp(bpCell("indel", *b));

  // --- contig row -------------------------------------------------------
  db.insert_contig(cname,
                   static_cast<int>(m_seq.length()),
                   m_seq,
                   frags,
                   bps,
                   static_cast<int>(m_bamreads.size()));

  // --- per-BP support tracking -----------------------------------------
  //
  // For each BP on this contig we collect:
  //   - bp_id: the unique identifier (may be "." if unset)
  //   - split_reads: UniqueNames credited as split-supporters for this
  //     specific BP by BreakPoint::splitCoverage
  //   - disc_reads:  UniqueNames (of reads or mates) appearing in this
  //     BP's own DiscordantCluster (populated by
  //     CombineWithDiscordantClusterMap)
  //
  // Per-read insertion then walks this vector and concatenates the
  // bp_ids this read shows up under into `split_bps` / `disc_bps`.
  struct BpSupportEntry {
    std::string bp_id;
    std::unordered_set<std::string> split_reads;
    std::unordered_set<std::string> disc_reads;
  };
  std::vector<BpSupportEntry> per_bp_support;
  per_bp_support.reserve(8);
  for (const auto& bp : getAllBreakPoints()) {
    if (!bp) continue;
    BpSupportEntry e;
    e.bp_id = bp->id.empty() ? std::string(".") : bp->id;
    for (const auto& un : bp->getAllSupportingReads()) e.split_reads.insert(un);
    for (const auto& kv : bp->dc.reads) e.disc_reads.insert(kv.first);
    for (const auto& kv : bp->dc.mates) e.disc_reads.insert(kv.first);
    per_bp_support.push_back(std::move(e));
  }

  // --- read rows --------------------------------------------------------
  for (const auto& i : m_bamreads) {
    const std::string sr       = i->UniqueName();
    const r2c         this_r2c = i->GetR2C(getContigName());

    // r2c CIGAR: empty when no r2c alignment is present (shouldn't
    // happen for reads listed here, but guard anyway). We emit empty
    // string rather than a sentinel so SQL queries can filter via
    // `WHERE r2c_cigar != ''`.
    const std::string r2c_cig_str = r2cCigarString(this_r2c.cig);

    // Scores: same precedence BreakPoint::splitCoverage uses for its
    // "r2c better than native" gate — reproduced here so the database
    // lets you diagnose split-coverage decisions by row inspection.
    // 0.0 when the underlying CIGAR is empty (no alignment to score).
    double r2c_score = 0.0;
    if (this_r2c.cig.size() > 0)
      r2c_score = svaba::readAlignmentScore(this_r2c.cig, this_r2c.nm);

    double native_score = 0.0;
    {
      SeqLib::Cigar native_cig;
      int32_t       native_nm = -1;
      if (i->corrected_native_cig.size() > 0) {
        native_cig = i->corrected_native_cig;
        native_nm  = i->corrected_native_nm;
      } else {
        native_cig = i->GetCigar();
        i->GetIntTag("NM", native_nm);
      }
      if (native_cig.size() > 0)
        native_score = svaba::readAlignmentScore(native_cig, native_nm);
    }

    // Build the per-BP support lists for this specific read. Comma-
    // joined bp_ids, empty string if this read doesn't support any BP
    // in that category on this contig. The categorical `support` is
    // derived from whether either list is non-empty, so the support
    // tag remains consistent with the old TSV semantics.
    std::string split_bps_str;
    std::string disc_bps_str;
    bool any_split = false, any_disc = false;
    for (const auto& e : per_bp_support) {
      if (e.split_reads.count(sr)) {
        if (!split_bps_str.empty()) split_bps_str.push_back(',');
        split_bps_str += e.bp_id;
        any_split = true;
      }
      if (e.disc_reads.count(sr)) {
        if (!disc_bps_str.empty()) disc_bps_str.push_back(',');
        disc_bps_str += e.bp_id;
        any_disc = true;
      }
    }

    const char* support_kind = any_split && any_disc ? "both"
                             : any_split             ? "split"
                             : any_disc              ? "disc"
                             :                         "none";

    // read_chrom: BAM-native chromosome; "*" for unmapped reads/mates.
    const std::string read_chrom =
        (i->ChrID() >= 0) ? i->ChrName(h) : std::string("*");

    db.insert_read(cname,
                   sr,
                   read_chrom,
                   i->Position(),
                   this_r2c.rc ? 16 : 0,         // synthetic flag mirroring TSV
                   r2c_cig_str,
                   this_r2c.start_on_contig,
                   this_r2c.rc ? 1 : 0,
                   this_r2c.nm,
                   support_kind,
                   split_bps_str,
                   disc_bps_str,
                   r2c_score,
                   native_score,
                   i->Sequence());
  }
}

void AlignedContig::setMultiMapBreakPairs() {
  
  // if single mapped contig, nothing to do here
  if (m_frag_v.size() == 1)
    return;
   
  // walk along the ordered contig list and make the breakpoint pairs
  // these are the so called "local" breakpoints, meaning they are
  // AB rearrangemnts without an intervening sequence
  // so this loop will do AB, BC, CD, etc
  for (AlignmentFragmentVector::const_iterator it = m_frag_v.begin();
       it != m_frag_v.end() - 1;
       it++) {
    
    AlignmentFragmentVector bwa_hits_1, bwa_hits_2;
    
    // first add the primary alignments
    bwa_hits_1.push_back(*it);
    bwa_hits_2.push_back(*(it+1));
    
    // then the secondaries 
    // bwa_hits_1.insert(bwa_hits_1.end(),
    // 		      it->secondaries.begin(),
    // 		      it->secondaries.end());
    
    // bwa_hits_2.insert(bwa_hits_2.end(),
    // 		      (it+1)->secondaries.begin(),
    // 		      (it+1)->secondaries.end());
    
    // make all of the local breakpoints
    // OK so if we turn off secondary alignments, this will
    // just be one iteration through each loop (A and B)
    // but that's OK
    for (auto& a : bwa_hits_1) {
      for (auto& b : bwa_hits_2) {
	
	// initialize the breakpoint
	BreakPointPtr bp = std::make_shared<BreakPoint>(sc, &a, &b, this);

	// add the the vector of breakpoints
	m_local_breaks.push_back(bp);
      }
    }
  } // end frag iterator loop
  
  // if this is a double mapping, we are done
  if (m_frag_v.size() == 2) {
    return;
  }
  
  //////////////
  // 3+ mappings
  //////////////
  
  // go through alignments and find start and end that reach mapq
  // bstart and bend are indices of local alignments
  // that should contribute to a global
  // e.g. bstart = 0 = A
  int bstart = -1; //MAX_CONTIG_SIZE; // dummy value to be overwritten
  int bend = -1; 
  
  // loop and find contigs with strong support
  for (size_t i = 0; i < m_frag_v.size(); i++) {
    if (m_frag_v[i].m_align->MapQuality() >= 50) {
      // first good alignment fragment, that's the start
      if (bstart < 0)
	bstart = i;
      bend = i;
    }
  }
  
  // if nothing good found, then just pick first and last (A-C or whatever)
  if (bstart == bend || bstart < 0) { 
    bstart = 0;
    bend = m_frag_v.size() -1;
  }
  
  assert(bend <= m_frag_v.size() && bend > 0);
  assert(bstart <= m_frag_v.size());
  assert(bstart >= 0); 
  
  // if we had ABC but only AB or BC is good connection
  // then don't treat as complex
  if (bend - bstart == 1) {
    return; 
  }

  /////
  // there are 3+ quality mappings. Set a global break
  /////
  // set some values in the breakpoint for this contig
  m_global_bp = std::make_shared<BreakPoint>(sc,
					     &m_frag_v[bstart],
					     &m_frag_v[bend  ],
					     this);
  
  m_global_bp->svtype = SVType::TSI_GLOBAL; // complex=true;
  
  // now, each local breakpoint is a TSI local not a simple rearrangement
  for (auto& i : m_local_breaks) {
    i->svtype = SVType::TSI_LOCAL;
  }    
  
}

std::string AlignedContig::printDiscordantClusters(const SeqLib::BamHeader& h) const {
  
  std::stringstream out;
  if (m_dc.size() == 0)
    return "none";

  for (const auto& d : m_dc) {
    out << d.print(h) << " ";
  }
  return out.str();
  
}

// bool AlignedContig::checkLocal(const SeqLib::GenomicRegion& window)
// {
//   bool has_loc = false;
//   for (auto& i : m_frag_v) 
//     if (i.checkLocal(window))
//       has_loc = true;
  
//   // check for all of the breakpoints of non-indels (already handling indels)
//   for (auto& i : m_local_breaks) 
//     i.checkLocal(window);
//   // for (auto& i : m_global_bp_secondaries) 
//   //   i.checkLocal(window);
//   m_global_bp->checkLocal(window);
  
//   return has_loc;
  
// }


BreakPointPtrVector AlignedContig::getAllBreakPoints() const {
  
  BreakPointPtrVector out;
  
  // get the indel BreakPoints
  for (auto& i : m_frag_v) {
    out.insert(out.end(), i.m_indel_breaks.begin(), i.m_indel_breaks.end());
  }
  
  // get the global breakpoint
  if (m_global_bp) //->isEmpty())
    out.push_back(m_global_bp);
  
  // get the local breakpoints
  out.insert(out.end(), m_local_breaks.begin(), m_local_breaks.end());
  
  return out;
}

// std::vector<BreakPoint> AlignedContig::getAllBreakPointsSecondary() const {

//   std::vector<BreakPoint> out;

//   for (auto& i : m_global_bp_secondaries)
//     if (!i.isEmpty())
// 	out.push_back(i);

//   return out;
// }

  
bool AlignedContig::hasVariant() const { 
  
  if (m_global_bp) //!m_global_bp->isEmpty())
    return true;
  
  if (m_local_breaks.size())
    return true; 
  
  // if (m_global_bp_secondaries.size())
  //   return true; 
  
  // if (m_local_breaks_secondaries.size())
  //     return true; 

  for (const auto& i : m_frag_v)
    for (const auto& j : i.m_indel_breaks)
      if (j->hasMinimal()) 
	return true;
  
  return false;
  
}

// void AlignedContig::addDiscordantCluster(DiscordantClusterMap& dmap)
// {

//   // loop through the breaks and compare with the map
//   for (auto& i : m_local_breaks)
//     i.__combine_with_discordant_cluster(dmap);

//   if (!m_global_bp->isEmpty())
//     m_global_bp->__combine_with_discordant_cluster(dmap);
  
//   if (m_global_bp->hasDiscordant())
//     m_dc.push_back(m_global_bp->dc);
  
//   for (auto& i : m_global_bp_secondaries)
//     i.__combine_with_discordant_cluster(dmap);
// }

  // void AlignedContig::assessRepeats() {

  //   for (auto& a : m_frag_v)
  //     for (auto& i : a.m_indel_breaks)
  // 	i.repeatFilter();
    
  //   for (auto& b : m_local_breaks)
  //     b.repeatFilter();
  //   for (auto& b : m_local_breaks_secondaries)
  //     b.repeatFilter();
  //   for (auto& b : m_global_bp_secondaries)
  //     b.repeatFilter();

  // }


// void AlignedContig::refilterComplex() {
  
//   if (m_global_bp && m_global_bp->num_align <= 2)
//     return;
  
//   // initialize split counts vec
//   std::vector<int> scounts(m_local_breaks.size(), 0);
  
//   for (size_t i = 0; i < scounts.size() ; ++i) {
//     for (auto& j : m_local_breaks[i]->allele)
//       scounts[i] += j.second.split;
//   }

//   // every local BP needs to have 4+ split reads
//   // to be a quality TSI event
//   // if not, then forget the global / TSI altogether
//   for (auto& i : scounts) {
//     if (i < 4) {
//       m_global_bp = nullptr;
//       for (auto& i : m_local_breaks)
// 	i->svtype = SVType::ASSMB; 
//       return;
//     }
//   }
  
// }

std::string AlignedContig::getContigName() const {
  if (!m_frag_v.size()) 
    return "";  
    return m_frag_v[0].m_align->Qname(); 
  }

int AlignedContig::getMaxMapq() const { 
  int m = -1;
  for (auto& i : m_frag_v)
    if (i.m_align->MapQuality() > m)
      m = i.m_align->MapQuality();
  return m;
  
}

int AlignedContig::getMinMapq() const {
  int m = 1000;
  for (auto& i : m_frag_v)
    if (i.m_align->MapQuality() < m)
      m = i.m_align->MapQuality();
  return m;
}

// bool AlignedContig::hasLocal() const { 
//   for (auto& i : m_frag_v) 
//     if (i.local) 
//       return true; 
//   return false; 
// }

// void AlignedContig::writeAlignedReadsToBAM(SeqLib::BamWriter& bw) { 
//   for (const auto& i : m_bamreads)
//     bw.WriteRecord(*i);
// } 

// void AlignedContig::writeToBAM(SeqLib::BamWriter& bw) const { 
//   for (auto& i : m_frag_v) {
//     i.writeToBAM(bw);
//   }
// } 

// std::string AlignedContig::getSequence() const { 
//   assert(m_seq.length()); 
//   return m_seq; 
// }

void AlignedContig::AddAlignedRead(svabaReadPtr& br) {
  m_bamreads.push_back(br);
}

// SvABA v8: mobile-element insertion recognition (see BreakPoint::me_side).
//
// Each fragment's contig segment is matched against the element consensus
// index. A fragment whose segment is mostly element sequence is an "element
// fragment": its genomic placement is just one of the element's many reference
// copies. A local break joining an element fragment to a non-element (anchor)
// fragment is an MEI junction at the anchor; a break between two anchors whose
// inserted sequence is element sequence (or that spans element fragments, for
// the global A-C break of an A-ME-C contig) is a fully assembled insertion.
// The poly-A/T run measured at the junction (on the element side, plus any
// unaligned inserted bases) marks the element's 3' end.
void AlignedContig::annotateMobileElements() {
  if (!sc || !sc->me_index || m_frag_v.empty()) return;
  const auto& ix = *sc->me_index;
  using svaba::MobileElementIndex;
  const int L = static_cast<int>(m_seq.size());
  const int nf = static_cast<int>(m_frag_v.size());
  auto clampsv = [&](int a, int b) {
    a = std::max(0, std::min(L, a)); b = std::max(a, std::min(L, b));
    return std::string_view(m_seq.data() + a, b - a);
  };
  // element strand relative to the reference at the anchor: m_seq runs along
  // the anchor's + strand unless the anchor fragment is flipped
  auto strand_of = [](bool hit_rev, const AlignmentFragment& anchor) {
    return (hit_rev != anchor.flipped) ? '-' : '+';
  };
  // is `seg` element sequence? The chained hit plus any poly-A/T tail at
  // either end must cover at least half of it (or 100 bp). Behind a poly-A
  // tail of >= 10 (an insertion's 3' junction) only a short stretch of the
  // element's 3' end may be on the contig, so the bases before the tail get
  // a relaxed query (3 colinear 13-mers over >= 16 bp; still ~1e-8 by chance).
  auto element_hit = [&](std::string_view seg, svaba::MEHit& h) {
    const int n = static_cast<int>(seg.size());
    const int pa_s = MobileElementIndex::polyARunAtEnd(seg, false);
    const int pa_e = MobileElementIndex::polyARunAtEnd(seg, true);
    const int pa = std::max(pa_s, pa_e);
    h = ix.query(seg);
    if (!h.ok() && pa >= 10) {
      const auto core = pa_e >= pa_s ? seg.substr(0, n - pa_e) : seg.substr(pa_s);
      h = ix.query(core, 3, 16);
      if (h.ok() && pa_s > pa_e) { h.q_start += pa_s; h.q_end += pa_s; }
    }
    if (!h.ok()) return false;
    const int cov = std::min(n, h.q_end - h.q_start + pa);
    return cov >= 0.5 * n || cov >= 100;
  };

  // classify fragments: ANCHOR (unique, placeable), ME (element sequence) or
  // JUNK (short / low-MAPQ, e.g. a 20 bp poly-A or TSD scrap BWA placed
  // somewhere); runs of ME/JUNK between anchors are one element block.
  // An element fragment must also be NOT confidently placed (MAPQ <
  // kMeMaxMapq): inserted element sequence is near-identical to many
  // reference copies, so BWA can't place it, whereas a confidently placed
  // repeat copy is a real locus -- an ordinary SV whose breakend falls in a
  // reference L1/Alu/SVA (measured: true MEI element sides MAPQ <= 13; SVs
  // breaking in a reference repeat 25-60, nearly all with discordant support).
  // A confidently placed fragment that IS element sequence is kept as a
  // tentative element fragment (placed_me): it is either a real locus or a
  // short element end (e.g. an Alu 3' end + poly-A at an insertion's 3'
  // junction) that BWA happened to place. SvabaRegionProcessor keeps such a
  // junction only if an unambiguous element junction shares its site.
  constexpr int kMeMaxMapq = 20;
  constexpr int kMeLocalDist = 1000000;   // random placement this close: ~3e-4
  enum Cls { ANCHOR, ME, JUNK };
  std::vector<Cls> cls(nf, JUNK);
  std::vector<char> placed_me(nf, 0);
  for (int i = 0; i < nf; ++i) {
    const auto& f = m_frag_v[i];
    const int len = std::min(L, f.break2) - std::max(0, f.break1);
    const int mq = f.m_align->MapQuality();
    svaba::MEHit h;
    const bool elem = len >= 30 && element_hit(clampsv(f.break1, f.break2), h);
    if (elem && mq < kMeMaxMapq) cls[i] = ME;
    else if (elem && len < 150) { cls[i] = ME; placed_me[i] = 1; }
    else if (mq >= 20 && len >= 40) cls[i] = ANCHOR;   // score_mei still needs 30 to PASS
  }

  // a fully assembled insertion: both anchors at one site (a TSD apart)
  auto one_site = [](const BreakPoint& b) {
    return b.b1.gr.chr == b.b2.gr.chr && std::abs(b.b1.gr.pos1 - b.b2.gr.pos1) <= 100;
  };

  // set per element block that becomes an MEI junction (firm, not local);
  // distant-read recovery skips these fragments
  m_frag_is_me.assign(nf, 0);

  // annotate the break between anchor frag `a` and element block [lo, hi]
  auto annotate_block = [&](BreakPoint& bp, int a, int lo, int hi, bool block_left) {
    bool has_me = false, firm = false;
    const auto& A = m_frag_v[a];
    for (int j = lo; j <= hi; ++j) {
      has_me |= (cls[j] == ME);
      firm |= (cls[j] == ME && !placed_me[j]);
      // BWA scatters an unplaceable inserted element over the genome's copies
      // at random; landing within kMeLocalDist of the anchor on its own
      // chromosome means the "element" fragment is the real partner locus of
      // a local SV (e.g. a deletion ending in a nearby reference L1/Alu)
      const auto& r = *m_frag_v[j].m_align;
      if (cls[j] == ME && r.ChrID() == A.m_align->ChrID() &&
          std::abs(r.Position() - A.m_align->Position()) < kMeLocalDist)
        return;
    }
    if (!has_me) return;
    // block sequence incl. unaligned bases up to the anchor (poly-A often sits there)
    const auto blk = block_left ? clampsv(m_frag_v[lo].break1, A.break1)
                                : clampsv(A.break2, m_frag_v[hi].break2);
    svaba::MEHit h;
    if (!element_hit(blk, h)) h = ix.query(blk);   // fall back to any hit in the block
    if (!h.ok()) return;
    const int pa = MobileElementIndex::polyARunAtEnd(blk, block_left);
    bp.setMobileElement(block_left ? 1 : 2, ix.family(h.elem), ix.name(h.elem),
                        h.c_start + 1, h.c_end, strand_of(h.rev, A), pa);
    bp.me_tentative = !firm;
    if (firm)
      for (int j = lo; j <= hi; ++j) if (cls[j] == ME) m_frag_is_me[j] = 1;
    // junction-adjacent element sequence (<= 200 bp) for the local-reference test
    bp.me_seq = std::string(block_left ? blk.substr(blk.size() > 200 ? blk.size() - 200 : 0) : blk.substr(0, 200));
  };

  // single-alignment contig whose soft-clipped end is element sequence: a
  // junction whose element side BWA didn't place at all. Same evidence as a
  // two-fragment element junction (verified element sequence beside a unique
  // anchor, reads crossing it), so it is scored the same way, as a
  // single-breakend row. (MEI sim: one, an SVA with no other junction contig;
  // main test suite: none.)
  if (nf == 1) {
    const auto& f = m_frag_v[0];
    const int len = std::min(L, f.break2) - std::max(0, f.break1);
    if (f.m_align->MapQuality() < 20 || len < 40) return;
    for (const bool right : {false, true}) {
      const auto clip = right ? clampsv(f.break2, L) : clampsv(0, f.break1);
      if (clip.size() < 20) continue;
      svaba::MEHit h;
      if (!element_hit(clip, h)) continue;
      const int pa = MobileElementIndex::polyARunAtEnd(clip, right ? false : true);
      auto bp = std::make_shared<BreakPoint>(sc, &f, right, static_cast<int>(clip.size()), this);
      bp->setMobileElement(right ? 2 : 1, ix.family(h.elem), ix.name(h.elem),
                           h.c_start + 1, h.c_end, strand_of(h.rev, f), pa);
      bp->me_seq = std::string(right ? clip.substr(0, 200) : clip.substr(clip.size() > 200 ? clip.size() - 200 : 0));
      m_local_breaks.push_back(bp);
    }
    return;
  }

  // local breaks: one per adjacent fragment pair, in contig order
  if (static_cast<int>(m_local_breaks.size()) == nf - 1) {
    for (int k = 0; k + 1 < nf; ++k) {
      BreakPoint& bp = *m_local_breaks[k];
      if (cls[k] == ANCHOR && cls[k + 1] != ANCHOR) {
        int hi = k + 1;
        while (hi + 1 < nf && cls[hi + 1] != ANCHOR) ++hi;
        annotate_block(bp, k, k + 1, hi, false);
      } else if (cls[k] != ANCHOR && cls[k + 1] == ANCHOR) {
        int lo = k;
        while (lo - 1 >= 0 && cls[lo - 1] != ANCHOR) --lo;
        annotate_block(bp, k + 1, lo, k, true);
      } else if (cls[k] == ANCHOR && cls[k + 1] == ANCHOR && one_site(bp) &&
                 m_frag_v[k + 1].break1 - m_frag_v[k].break2 >= 30) {
        // two anchors with element sequence inserted between them
        const auto ins = clampsv(m_frag_v[k].break2, m_frag_v[k + 1].break1);
        svaba::MEHit h;
        if (element_hit(ins, h)) {
          const int pa = std::max(MobileElementIndex::polyARunAtEnd(ins, true),
                                  MobileElementIndex::polyARunAtEnd(ins, false));
          bp.setMobileElement(3, ix.family(h.elem), ix.name(h.elem), h.c_start + 1, h.c_end,
                              strand_of(h.rev, m_frag_v[k]), pa);
        }
      }
    }
  }

  // global A..C break of a 3+-fragment contig across an element block
  if (m_global_bp && m_global_bp->me_side == 0) {
    int bs = -1, be = -1;  // same fragment choice as setMultiMapBreakPairs
    for (int i = 0; i < nf; ++i)
      if (m_frag_v[i].m_align->MapQuality() >= 50) { if (bs < 0) bs = i; be = i; }
    if (bs == be || bs < 0) { bs = 0; be = nf - 1; }
    if (cls[bs] == ANCHOR && cls[be] == ANCHOR && be - bs >= 2 && one_site(*m_global_bp)) {
      const auto mid = clampsv(m_frag_v[bs].break2, m_frag_v[be].break1);
      svaba::MEHit h;
      if (element_hit(mid, h)) {
        const int pa = std::max(MobileElementIndex::polyARunAtEnd(mid, true),
                                MobileElementIndex::polyARunAtEnd(mid, false));
        m_global_bp->setMobileElement(3, ix.family(h.elem), ix.name(h.elem), h.c_start + 1,
                                      h.c_end, strand_of(h.rev, m_frag_v[bs]), pa);
      }
    }
  }
}
