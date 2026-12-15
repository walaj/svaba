// vcf.cpp
//
// Read svaba breakpoints back from `bps.txt.gz`, deduplicate them, and emit
// VCFs. See vcf.h for the external API. Only ~three things change vs the
// pre-overhaul vcf.cpp:
//
//   1. BreakPoint is non-copyable/non-movable, so everything flows through
//      std::shared_ptr<BreakPoint>.
//   2. BreakPoint::SampleInfo is private; we iterate `bp->allele` via
//      structured bindings (auto) and only use its public data members.
//   3. The `BreakPoint(line, &sc)` ctor now takes a SvabaSharedConfig*, and
//      the parsed bps row schema (39 fixed cols + per-sample tail) is
//      described in BreakPoint.cpp at the parse loop.

#include "vcf.h"
#include "MobileElement.h"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cmath>       // std::lround (QUAL phred-rescaling)
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "gzstream.h"

#include "SeqLib/GenomicRegion.h"
#include "SeqLib/GenomicRegionCollection.h"

#include "BreakPoint.h"
#include "SvabaOptions.h"
#include "SvabaUtils.h"

// ---------------------------------------------------------------------------
// File-local constants and helpers.
// ---------------------------------------------------------------------------
namespace {

// Maximum overlaps one breakend can have before we blacklist the whole
// region as an SV-pileup and drop it from the output.
constexpr int HIGH_OVERLAP_LIMIT = 500;

// How many bp of padding to apply when we blacklist a high-overlap region.
constexpr int BAD_REGION_PAD = 200;

// FORMAT column strings — must stay in sync with BreakPoint::SampleInfo::
// toFileString (see BreakPoint.cpp ~line 1710) and with the ##FORMAT lines
// we emit below.
const std::string kSvFormat    = "GT:AD:DP:SR:DR:GQ:PL:LO:LO_n:KC";
const std::string kIndelFormat = "GT:AD:DP:SR:CR:GQ:PL:LO:LO_n:KC:CN";

// INFO fields that were declared `Type=Flag` in the header — flags are
// printed without an `=value` tail.
std::unordered_set<std::string> g_flag_fields;

// Track hashed VCFEntryPair ids we've already handed out so we can retry on
// collision. File-scope because the constructor consumes it across all pairs.
std::unordered_set<uint32_t> g_hash_avoid;

// Stable 32-bit string hash helper; we avoid pulling in htslib/khash.h just
// for this and use std::hash truncated to 32 bits.
inline uint32_t hash_string32(const std::string& s) {
  const size_t h = std::hash<std::string>{}(s);
  return static_cast<uint32_t>(h ^ (h >> 32));
}

// Sort INFO key/value pairs so that READ_ID (if present) always comes last,
// and everything else is sorted alphabetically. This matches legacy output.
bool compareInfoFields(const std::pair<std::string, std::string>& lhs,
                       const std::pair<std::string, std::string>& rhs) {
  const bool lhs_rid = (lhs.first == "READ_ID");
  const bool rhs_rid = (rhs.first == "READ_ID");
  if (rhs_rid && !lhs_rid) return true;
  if (lhs_rid && !rhs_rid) return false;
  return lhs.first < rhs.first;
}

// For the contig-by-length sort in the header emitter.
bool pairCompareDesc(
    const std::pair<int, std::pair<std::string, std::string>>& a,
    const std::pair<int, std::pair<std::string, std::string>>& b) {
  return a.first > b.first;
}

// SVType → short string used in the EVDNC INFO field.
std::string svtype_to_string(SVType t) {
  switch (t) {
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

// Return the maximum per-sample LO across all alleles on a BreakPoint.
// Used as the legacy "LOD" INFO field for indels.
double max_allele_lo(const BreakPoint& bp) {
  double m = 0.0;
  for (const auto& [_, al] : bp.allele)
    m = std::max(m, al.LO);
  return m;
}

} // namespace

// ===========================================================================
// VCFHeader
// ===========================================================================

std::ostream& operator<<(std::ostream& out, const VCFHeader& v) {

  out << "##fileformat=" << v.fileformat << '\n';
  out << "##fileDate="   << v.filedate   << '\n';
  out << "##source="     << v.source     << '\n';
  out << "##reference="  << v.reference  << '\n';

  // Emit contigs sorted by length, largest first (matches legacy output).
  using CC = std::pair<std::string, std::string>;
  using CI = std::pair<int, CC>;
  std::vector<CI> contig_vec;
  contig_vec.reserve(v.contigfieldmap.size());
  for (const auto& kv : v.contigfieldmap)
    contig_vec.emplace_back(std::stoi(kv.second), CC(kv.first, kv.second));
  std::sort(contig_vec.begin(), contig_vec.end(), pairCompareDesc);

  for (const auto& c : contig_vec)
    out << "##contig=<ID=" << c.second.first
        << ",length=" << c.second.second << ">\n";

  for (const auto& kv : v.infomap)
    out << "##INFO=<ID="   << kv.first << ',' << kv.second << ">\n";
  for (const auto& kv : v.filtermap)
    out << "##FILTER=<ID=" << kv.first << ',' << kv.second << ">\n";
  for (const auto& kv : v.altmap)
    out << "##ALT=<ID="    << kv.first << ',' << kv.second << ">\n";
  for (const auto& kv : v.formatmap)
    out << "##FORMAT=<ID=" << kv.first << ',' << kv.second << ">\n";
  for (const auto& kv : v.samplemap)
    out << "##SAMPLE=<ID=" << kv.first << ">\n";

  out << v.colnames;
  return out;
}

void VCFHeader::addInfoField(std::string field, std::string number,
                             std::string type,  std::string description) {
  if (infomap.find(field) != infomap.end()) {
    std::cerr << "Warning: Info field already exists: " << field << '\n';
    return;
  }
  if (type == "Flag")
    g_flag_fields.insert(field);

  infomap[field] = "Number=" + number +
                   ",Type=" + type +
                   ",Description=\"" + description + "\"";
}

void VCFHeader::addFilterField(std::string field, std::string description) {
  if (filtermap.find(field) != filtermap.end()) {
    std::cerr << "Warning: Filter field already exists: " << field << '\n';
    return;
  }
  filtermap[field] = "Description=\"" + description + "\"";
}

void VCFHeader::addFormatField(std::string field, std::string number,
                               std::string type,  std::string description) {
  if (formatmap.find(field) != formatmap.end()) {
    std::cerr << "Warning: Format field already exists: " << field << '\n';
    return;
  }
  formatmap[field] = "Number=" + number +
                     ",Type=" + type +
                     ",Description=\"" + description + "\"";
}

void VCFHeader::addSampleField(std::string field) {
  if (samplemap.find(field) != samplemap.end()) {
    std::cerr << "Warning: Sample field already exists: " << field << '\n';
    return;
  }
  samplemap[field] = field;
}

void VCFHeader::addAltField(std::string id, std::string description) {
  altmap[id] = "Description=\"" + description + "\"";
}

void VCFHeader::addContigField(std::string id, int len) {
  contigfieldmap[id] = std::to_string(len);
}

// ===========================================================================
// VCFEntry
// ===========================================================================

std::string VCFEntry::getRefString() const {
  std::string p;
  if (symbolic_rep) {
    // A symbolic SV is a single record whose POS = min(b1,b2) (see
    // toFileString). The REF column must be the reference base AT that POS.
    // bp->ref is the reference base at b1, bp->alt the base at b2 (verified vs
    // bps.txt cols 7/8). Using bp->ref unconditionally (as the BND/indel path
    // does) put b1's base on every symbolic record — wrong whenever b2 is the
    // min breakend (POS=b2), making REF mismatch reference[POS]. Pick the base
    // belonging to the min breakend.
    p = !sym_ref.empty() ? sym_ref
                         : (bp->b1.gr.pos1 <= bp->b2.gr.pos1) ? bp->ref : bp->alt;
  } else if (coords_set && bp->svtype != SVType::INDEL && !sym_ref.empty()) {
    p = sym_ref;
  } else {
    p = (bp->svtype == SVType::INDEL || id_num == 1) ? bp->ref : bp->alt;
  }
  if (p.empty()) {
    std::cerr << "WARNING: Empty ref/alt field for bp\n";
    return "N";
  }
  return p;
}

std::string VCFEntry::getAltString(const SeqLib::BamHeader& header) const {

  // Indels just use bp->alt as-is (VCF-style insert/delete REF/ALT).
  if (bp->svtype == SVType::INDEL) {
    if (bp->alt.empty()) {
      std::cerr << "WARNING: Empty alt field for indel bp\n";
      return "N";
    }
    return bp->alt;
  }

  // SvABA2.0: symbolic SV emission for SvFormat::SYMBOLIC_WHEN_OBVIOUS.
  // The writer classifies each pair before calling; when symbolic_rep
  // is set we emit `<DEL>` / `<DUP>` / `<INV>` as the single-record ALT
  // and rely on END / SVLEN / SVTYPE INFO to describe the event.
  if (symbolic_rep)
    return "<" + symbolic_kind + ">";

  // SV breakends get the BND-style `N]chr:pos]` mate notation.
  const std::string ref = getRefString();

  // +1: positions are 0-based internally (htslib); the mate locus in BND
  // notation is 1-based per the VCF spec, matching POS in toFileString.
  std::stringstream ptag;
  if (id_num == 1) {
    ptag << bp->b2.gr.ChrName(header) << ':'
         << (coords_set ? mate_pos : bp->b2.gr.pos1 + 1);
  } else {
    ptag << bp->b1.gr.ChrName(header) << ':'
         << (coords_set ? mate_pos : bp->b1.gr.pos1 + 1);
  }

  std::stringstream alt;
  const char s1 = bp->b1.gr.strand;
  const char s2 = bp->b2.gr.strand;

  if (s1 == '+' && s2 == '+') {
    alt << ref << ']' << ptag.str() << ']';
  } else if (s1 == '+' && s2 == '-') {
    if (id_num == 1) alt << ref << '[' << ptag.str() << '[';
    else             alt << ']' << ptag.str() << ']' << ref;
  } else if (s1 == '-' && s2 == '+') {
    if (id_num == 1) alt << ']' << ptag.str() << ']' << ref;
    else             alt << ref << '[' << ptag.str() << '[';
  } else {
    alt << '[' << ptag.str() << '[' << ref;
  }

  return alt.str();
}

std::string VCFEntry::getIdString() const {
  if (bp->svtype != SVType::INDEL)
    return std::to_string(id) + ':' + std::to_string(id_num);
  return std::to_string(id);
}

std::unordered_map<std::string, std::string> VCFEntry::fillInfoFields() const {

  std::unordered_map<std::string, std::string> info;

  info["SPAN"] = std::to_string(bp->getSpan());
  info["SCTG"] = bp->cname;

  // SvABA2.0: common per-record metadata, populated for both SVs and
  // indels so downstream filters don't need to condition on shape.
  //
  // SOMATIC flag: gated on the somlod threshold carried per-entry
  // (`somatic_threshold`, defaulted 1.0, overridable via `svaba tovcf
  // --somlod N`). The svaba-run-time SomaticState::FAILED state is
  // honored as a hard veto — something earlier in the pipeline
  // explicitly said "not somatic", so we don't mark it regardless
  // of what LO_s looks like.
  // Require the bps verdict itself (somatic column = 1, i.e. SOMATIC_LOD):
  // a hard veto (SomaticState::FAILED: low tumor/normal ratio, normal split
  // + discordant support, or a germline PASS indel at the same site) prints
  // as 0 in bps.txt.gz, so after a bps round trip it can't be told apart
  // from NORMAL_LOD by state alone, and LO_s alone would re-flag it.
  if (bp->LO_s >= somatic_threshold &&
      bp->somatic == SomaticState::SOMATIC_LOD)
    info["SOMATIC"] = "";   // flag

  if (!bp->id.empty())
    info["EVENT"] = bp->id; // v3 bp_id (col 52 of bps.txt)

  // v5: discordant-cluster id (bps.txt col 54). Present for DSCRD and ASDIS
  // events; joins to discordant.txt.gz `id` and the discordant.bam DC:Z tag.
  if (!bp->disc_cluster.empty())
    info["DSCRD_CLUSTER"] = bp->disc_cluster;

  // v6: per-breakend annotation-track overlap (bps.txt col 55, "b1|b2") and
  // the poly-A/T MEI run length (col 56). Non-filtering, informational.
  if (!bp->repeat_anno.empty()) {
    // a comma is ambiguous in a Number=1 VCF INFO value; join multiple labels
    // with '&' (snpEff-style) for the VCF. bps.txt keeps the commas (TSV-safe).
    std::string ra = bp->repeat_anno;
    std::replace(ra.begin(), ra.end(), ',', '&');
    info["REPEAT_ANNO"] = ra;
  }
  if (bp->poly_a_len > 0)
    info["POLYA"] = std::to_string(bp->poly_a_len);

  {
    std::stringstream ss; ss << std::setprecision(4) << bp->max_lod;
    info["MAXLOD"] = ss.str();
  }
  {
    std::stringstream ss; ss << std::setprecision(4) << bp->LO_s;
    info["SOMLOD"] = ss.str();
  }

  if (bp->svtype != SVType::INDEL) {
    info["EVDNC"]  = svtype_to_string(bp->svtype);

    // Breakpoint uncertainty from microhomology (Manta convention: POS/END
    // are the left-most placement, CIPOS/CIEND the slide range).
    if (coords_set && (cipos_lo != 0 || cipos_hi != 0))
      info["CIPOS"] = std::to_string(cipos_lo) + ',' + std::to_string(cipos_hi);
    if (coords_set && symbolic_rep && (ciend_lo != 0 || ciend_hi != 0))
      info["CIEND"] = std::to_string(ciend_lo) + ',' + std::to_string(ciend_hi);

    // SvABA2.0: SVTYPE is either BND (paired-breakend notation) or a
    // symbolic type (DEL/DUP/INV) when the writer has opted into
    // symbolic alleles and this record qualifies. symbolic_rep /
    // symbolic_kind are set by writeSvsSingleFile before toFileString
    // runs; when they're unset we fall back to legacy BND.
    if (mei_rep) {
      info["SVTYPE"]  = "INS";
      info["SVCLAIM"] = "J";
      for (const auto& [k, v] : mei_info) info[k] = v;
    } else if (symbolic_rep) {
      info["SVTYPE"] = symbolic_kind;  // "DEL" / "DUP" / "INV"
      // For symbolic alleles we must set END (SV end position) and
      // SVLEN (positive for INS/DUP, negative for DEL; absolute length
      // for INV because the inverted segment length is what matters).
      // Coordinates come from set_symbolic_coords() (padding-base POS,
      // homology-corrected END), so |SVLEN| = END - POS is the event size.
      const int end_pos   = sym_end;
      const int length    = sym_end - sym_pos;
      info["END"] = std::to_string(end_pos);
      if      (symbolic_kind == "DEL") info["SVLEN"] = std::to_string(-length);
      else                              info["SVLEN"] = std::to_string(length);
      // svaba uses primarily junction evidence (+ optional depth via
      // discordant pairs). "J" is the honest claim for assembly-only,
      // "DJ" for ASDIS (assembly+discordant). DSCRD-only is rare for
      // symbolic-eligible intrachrom events but we'd emit "D" there.
      if      (bp->svtype == SVType::ASSMB) info["SVCLAIM"] = "J";
      else if (bp->svtype == SVType::ASDIS) info["SVCLAIM"] = "DJ";
      else if (bp->svtype == SVType::DSCRD) info["SVCLAIM"] = "D";
      else                                   info["SVCLAIM"] = "J";
    } else {
      info["SVTYPE"]  = "BND";
      info["SVCLAIM"] = "J";
    }
  }

  if (!bp->repeat_seq.empty())
    info["REPSEQ"] = bp->repeat_seq;

  // NM / MATENM / MATEID: only for multi-alignment (BND-style) breakpoints.
  if (mei_rep) {
    info["NM"] = std::to_string(bp->meAnchor().nm);
  } else if (bp->num_align != 1) {
    info["MATEID"] = std::to_string(id) + ':' +
                     std::to_string(id_num == 1 ? 2 : 1);
    if (id_num == 1) {
      info["NM"]     = std::to_string(bp->b1.nm);
      info["MATENM"] = std::to_string(bp->b2.nm);
    } else {
      info["NM"]     = std::to_string(bp->b2.nm);
      info["MATENM"] = std::to_string(bp->b1.nm);
    }
  } else {
    info["NM"] = std::to_string(bp->b1.nm);
  }

  // MAPQ of the breakend this entry represents.
  info["MAPQ"] = std::to_string(mei_rep ? bp->meAnchor().mapq
                                        : (id_num == 1 ? bp->b1.mapq : bp->b2.mapq));

  if (bp->num_align != 1) {
    // --- SV-only fields ---
    if (id_num == 1) {
      if (bp->b1.sub)      info["SUBN"] = std::to_string(bp->b1.sub);
      else if (bp->b2.sub) info["SUBN"] = std::to_string(bp->b2.sub);
    }

    if (!mei_rep && !bp->homology.empty())  info["HOMSEQ"]    = bp->homology;
    if (!mei_rep && !bp->homology_ne.empty()) info["HOMSEQNE"] = bp->homology_ne;
    if (!mei_rep && !bp->insertion.empty()) info["INSERTION"] = bp->insertion;

    info["NUMPARTS"] = std::to_string(bp->num_align);

    if (bp->imprecise > 0) info["IMPRECISE"] = "";
    if (bp->secondary > 0) info["SECONDARY"] = "";

    if (info["EVDNC"] != "ASSMB") {
      info["DISC_MAPQ"] = std::to_string(
          id_num == 1 ? bp->dc.mapq1 : bp->dc.mapq2);
    }

  } else {
    // --- indel-only fields ---
    std::stringstream lod_ss;
    lod_ss << std::setprecision(4) << max_allele_lo(*bp);
    info["LOD"] = lod_ss.str();

    if (!bp->rs.empty())
      info["DBSNP"] = bp->rs;
  }

  return info;
}

std::string VCFEntry::toFileString(const SeqLib::BamHeader& header,
                                   QualMode qual_mode) const {

  std::stringstream out;

  // Sort INFO fields for stable, legacy-compatible output.
  auto info_map = fillInfoFields();
  std::vector<std::pair<std::string, std::string>> info_vec(
      info_map.begin(), info_map.end());
  std::sort(info_vec.begin(), info_vec.end(), compareInfoFields);

  std::string info;
  for (const auto& kv : info_vec) {
    // Don't emit HOMSEQ/HOMLEN/INSERTION when imprecise (legacy behavior).
    if (bp->imprecise && (kv.first == "HOMSEQ" ||
                          kv.first == "HOMLEN" ||
                          kv.first == "INSERTION"))
      continue;

    const bool is_flag = (g_flag_fields.count(kv.first) > 0);
    info += kv.first + (is_flag ? "" : "=") + kv.second + ';';
  }
  if (!info.empty())
    info.pop_back(); // trim trailing ';'

  // SvABA2.0: pick QUAL representation. Legacy (SUM_LO_PHRED) keeps
  // exactly the pre-2.0 behavior by passing bp->quality through; the
  // two new modes are for the `svaba tovcf` path, where the canonical
  // confidence lives in INFO/MAXLOD / INFO/SOMLOD and writing the sum-
  // of-LOs Phred into QUAL just invites confused downstream filters.
  std::string qual_str;
  switch (qual_mode) {
    case QualMode::MISSING:
      qual_str = ".";
      break;
    case QualMode::MAXLOD_PHRED: {
      // maxlod is already log10 — scale by 10 for Phred and cap at 99
      // to stay inside the conventional VCF QUAL range.
      const double v = std::max(0.0, bp->max_lod);
      const long   p = std::lround(10.0 * v);
      qual_str = std::to_string(std::min<long>(p, 99));
      break;
    }
    case QualMode::SUM_LO_PHRED:
    default:
      qual_str = std::to_string(bp->quality);
      break;
  }

  // For symbolic SV records, POS is the lower of the two breakend
  // positions (the event's 5' anchor); the INFO/END field carries the
  // other boundary. For BND records, POS is just the breakend this
  // entry represents (legacy behavior).
  // +1: breakend positions are stored 0-based internally (htslib
  // convention); VCF POS is 1-based. This mirrors BreakPoint::toFileString
  // (bps.txt.gz) and the END INFO field below, both of which add +1.
  int pos;
  std::string chr_name;
  if (symbolic_rep) {
    pos      = sym_pos;   // symbolic records always have coords_set
    // Both breakends live on the same chrom when symbolic; use b1's.
    // (An MEI record's site may be b2: the element side has no locus.)
    chr_name = mei_rep ? header.IDtoName(mei_chr) : bp->b1.gr.ChrName(header);
  } else {
    const BreakEnd* be = (id_num == 1) ? &bp->b1 : &bp->b2;
    pos      = coords_set ? sym_pos : be->gr.pos1 + 1;
    chr_name = be->gr.ChrName(header);
  }

  const char sep = '\t';
  out << chr_name               << sep
      << pos                     << sep
      << getIdString()           << sep
      << getRefString()          << sep
      << getAltString(header)    << sep
      << qual_str                << sep
      << (below_sv_maxlod ? "LOWSVLOD" : below_indel_maxlod ? "LOWINDELLOD" : bp->confidence) << sep
      << info                    << sep
      << (bp->svtype == SVType::INDEL ? kIndelFormat : kSvFormat);

  // SvABA2.0: per-sample columns (VCF column 10+). Iterating bp->allele
  // in-order is deterministic because SampleInfo is stored in a
  // std::map keyed by the 4-char bam prefix (n001, t001, ...). The
  // header's `colnames` must list samples in the same order for the
  // VCF to be well-formed — callers that build the header from the
  // bps.txt.gz row-0 sample list implicitly match this ordering.
  for (const auto& [_, al] : bp->allele) {
    out << sep << al.toFileString(bp->svtype);
  }

  return out.str();
}

bool VCFEntry::operator<(const VCFEntry& v) const {
  const BreakEnd* a = (id_num   == 1) ? &bp->b1   : &bp->b2;
  const BreakEnd* b = (v.id_num == 1) ? &v.bp->b1 : &v.bp->b2;
  return a->gr < b->gr;
}

bool VCFEntry::operator==(const VCFEntry& v) const {
  const BreakEnd* a = (id_num   == 1) ? &bp->b1   : &bp->b2;
  const BreakEnd* b = (v.id_num == 1) ? &v.bp->b1 : &v.bp->b2;
  return a->gr == b->gr;
}

// ===========================================================================
// VCFEntryPair
// ===========================================================================

VCFEntryPair::VCFEntryPair(std::shared_ptr<BreakPoint>& b) {
  bp     = b;
  e1.bp  = bp;
  e2.bp  = bp;
  e1.id_num = 1;
  e2.id_num = 2;

  // Compose a stable string describing this pair and hash it. Retry on
  // collision by salting with an increment counter, so ids remain unique
  // even if two genuinely-distinct pairs happen to collide.
  uint32_t hashed = 0;
  int salt = 0;
  do {
    const std::string s =
        std::to_string(bp->b1.gr.pos1) + '-' +
        std::to_string(bp->b2.gr.pos1) + '-' +
        std::to_string(bp->b1.gr.chr)  + '_' +
        std::to_string(bp->b2.gr.chr)  +
        bp->cname                      +
        std::to_string(salt);
    hashed = hash_string32(s);
    ++salt;
  } while (g_hash_avoid.find(hashed) != g_hash_avoid.end());

  g_hash_avoid.insert(hashed);
  e1.id = hashed;
  e2.id = hashed;
}

std::string VCFEntryPair::toFileString(const SeqLib::BamHeader& header,
                                       QualMode qual_mode) const {
  std::stringstream out;
  // If e1 is marked symbolic_rep, only emit it (single-record SV event).
  // Otherwise emit both breakends as a paired BND event.
  out << e1.toFileString(header, qual_mode) << '\n';
  if (!e1.symbolic_rep)
    out << e2.toFileString(header, qual_mode) << '\n';
  return out.str();
}

// ===========================================================================
// VCFFile::VCFFile — read bps.txt.gz, build entries, deduplicate.
// ===========================================================================

namespace {

// All of the boilerplate ##INFO/##FILTER/##FORMAT lines for SV and indel
// headers. Kept here rather than inline in the ctor so the ctor stays
// readable.
void populate_sv_header(VCFHeader& h) {

  // FILTERs
  h.addFilterField("NOLOCAL",        "Contig realigned to region outside of local assembly region, and no disc support.");
  h.addFilterField("LOCALMATCH",     "Contig realigned to assembly region without clipping");
  h.addFilterField("HIGHHOMOLOGY",   "Contig realigns with > 25% of readlength of homology. High probaility of assembly/mapping artifact");
  h.addFilterField("DUPREADS",       "Contig built from what appear to be duplicate reads (split reads all same contig cov))");
  h.addFilterField("NODISC",         "Rearrangement was not detected independently by assembly");
  h.addFilterField("LOWSUPPORT",     "Fewer than 2 split reads or < 4 total alt reads for ASDISC");
  h.addFilterField("LOWSVLOD",       "SV maxlod below the --sv-maxlod cutoff of svaba tovcf/postprocess (written only with --include-nonpass; the bps row itself stays PASS)");
  h.addFilterField("COMPETEDISC",    "Discordant cluster found with nearly same breakpoints, but different strands for DSCRD event");
  h.addFilterField("LOWSPAN",        "Discordant read cluster (no split read support), and less than 10kb span and < 12 reads");
  h.addFilterField("LOWMAPQ",        "Assembly contig has non 60/60 mapq and no discordant support");
  h.addFilterField("LOWMATCHLEN",    "Assembly contig has fewer than 40 bases mapping uniquely to a reference locus (<100 if complex mapping or )");
  h.addFilterField("SINGLEBX",       "Variant is supported by only a single BX tag (if run with 10X Genomics data)");
  h.addFilterField("LOWQINVERSION",  "Assembly-only inversion of span < 300 and < 6 split reads. Common artifact in Illumina data");
  h.addFilterField("LOWMAPQDISC",    "Both clusters of reads failed to achieve mean mapq of > 30 for DSCRD");
  h.addFilterField("LOWSPLITSMALL",  "Fewer than 4 split reads for small events ( < 1500 bp)");
  h.addFilterField("LOWICSUPPORT",   "Less than 60bp of contig match on one end of an inter-chromosomal break");
  h.addFilterField("LOWAS",          "Alignment score of one end is less than 80% of contig length, or number of mismatch bases (NM) on one end is >= 10");
  h.addFilterField("WEAKSUPPORTHIREP","Fewer then 7 split reads for variant with >= 10 bases of repeat sequence (need to be more strict)");
  h.addFilterField("WEAKDISC",       "Fewer than 7 supporting discordant reads and no assembly support");
  h.addFilterField("TOOSHORT",       "Contig alignment for part of this rearrangement has <= 25bp match to reference");
  h.addFilterField("PASS",           "Strong assembly support, strong discordant support, or combined support. Strong MAPQ");
  h.addFilterField("MULTIMATCH",     "Low MAPQ and this contig fragment maps well to multiple locations");
  h.addFilterField("LOWSPANDSCRD",   "Discordant-only cluster is too small given isize distribution to call confidently");
  h.addFilterField("SIMPLESEQUENCE", "Major portion of one contig mapping falls in a simple sequence, as given by -R flag. Assembly-only filter");

  // INFOs
  h.addInfoField("REPSEQ",    "1", "String",  "Repeat sequence near the event");
  h.addInfoField("NM",        "1", "Integer", "Number of mismatches of this alignment fragment to reference");
  h.addInfoField("MATENM",    "1", "Integer", "Number of mismatches of partner alignment fragment to reference");
  h.addInfoField("SVTYPE",    "1", "String",  "Type of structural variant");
  h.addInfoField("MEINFO",    "4", "String",  "Mobile element info of the form NAME,START,END,POLARITY: consensus element, the inserted part of it (1-based; START from the 5' junction contig), and its strand relative to the reference");
  h.addInfoField("TRANSDUCTION", "1", "String", "Source locus of a 3' transduction carried by a mobile-element insertion: unique DNA from downstream of a source element (chr:pos, or chr:start-end when both ends of the transduced segment were assembled)");
  h.addInfoField("TSDLEN",    "1", "Integer", "Target-site duplication length of a mobile-element insertion (both junctions assembled)");
  h.addAltField("INS:ME:ALU",   "Insertion of an Alu element");
  h.addAltField("INS:ME:LINE1", "Insertion of a LINE-1 element");
  h.addAltField("INS:ME:SVA",   "Insertion of an SVA element");
  h.addAltField("INS:ME",       "Insertion of a mobile element");
  h.addInfoField("HOMSEQ",    "1", "String",  "Sequence of base pair identical micro-homology at event breakpoints. Plus strand sequence displayed.");
  h.addInfoField("IMPRECISE", "0", "Flag",    "Imprecise structural variation");
  h.addInfoField("SECONDARY", "0", "Flag",    "SV calls comes from a secondary alignment");
  h.addInfoField("HOMLEN",    "1", "Integer", "Length of base pair identical micro-homology at event breakpoints");
  h.addInfoField("HOMSEQNE",  "1", "String",  "Non-exact homology: the overlap of the two contig alignments at the junction when it is longer than, or differs from, the exact HOMSEQ (can include mismatches). Plus strand of breakend 1");
  h.addInfoField("MAPQ",      "1", "Integer", "Mapping quality (BWA-MEM) of this fragement of the contig (-1 if discordant only)");
  h.addInfoField("MATEMAPQ",  "1", "Integer", "Mapping quality of the partner fragment of the contig");
  h.addInfoField("MATEID",    "1", "String",  "ID of mate breakends");
  h.addInfoField("SUBN",      "1", "Integer", "Number of secondary alignments associated with this contig fragment");
  h.addInfoField("DSCRD_CLUSTER", "1", "String", "Discordant-cluster id for this event (DSCRD/ASDIS); joins discordant.txt.gz id and the discordant.bam DC:Z tag");
  h.addInfoField("REPEAT_ANNO", "1", "String", "Per-breakend overlap of the --annotation track as 'b1labels|b2labels' (e.g. AluY|L1HS). Non-filtering/informational");
  h.addInfoField("POLYA",       "1", "Integer", "Longest poly-A/T homopolymer run (bp) in the inserted sequence; a long run signals retrotransposition/MEI");
  h.addInfoField("NUMPARTS",  "1", "Integer", "If detected with assembly, number of parts the contig maps to. Otherwise 0");
  h.addInfoField("EVDNC",     "1", "String",  "Evidence for variant. ASSMB assembly only, ASDIS assembly+discordant. DSCRD discordant only, TSI_L templated-sequence insertion (local, e.g. AB or BC of an ABC), TSI_G global (e.g. AC of ABC)");
  h.addInfoField("SCTG",      "1", "String",  "Identifier for the contig assembled by svaba to make the SV call");
  h.addInfoField("INSERTION", "1", "String",  "Sequence insertion at the breakpoint.");
  h.addInfoField("SPAN",      "1", "Integer", "Distance between the breakpoints. -1 for interchromosomal");
  h.addInfoField("DISC_MAPQ", "1", "Integer", "Mean mapping quality of discordant reads mapped here");

  // SvABA2.0 (v3): VCF 4.5-aligned SV INFO fields.
  h.addInfoField("SOMATIC",   "0", "Flag",    "Somatic call per svaba's somatic LOD model (see BreakPoint::score_somatic)");
  h.addInfoField("EVENT",     "1", "String",  "ID of the SV event this breakend belongs to. Paired BND records share the same EVENT; a symbolic SV is its own event. Populated from BreakPoint::id (col 52 of bps.txt) when available.");
  h.addInfoField("END",       "1", "Integer", "End position for symbolic alleles (<DEL>/<DUP>/<INV>). Not set for BND.");
  h.addInfoField("SVLEN",     "1", "Integer", "Length of the SV in bp. Negative for deletions. Only set on symbolic alleles.");
  h.addInfoField("CIPOS",     "2", "Integer", "Confidence interval around POS: microhomology lets the breakend slide this many bases (POS is the left-most placement)");
  h.addInfoField("CIEND",     "2", "Integer", "Confidence interval around END for symbolic alleles (moves with POS for DEL/DUP, opposite for INV)");
  h.addInfoField("SVCLAIM",   "1", "String",  "Evidence type supporting the SV call, per VCFv4.5: J=junction-level (split/assembly), D=depth, DJ=both.");
  h.addInfoField("MAXLOD",    "1", "Float",   "Maximum per-sample log-odds (variant vs error) across all samples (see BreakPoint::max_lod)");
  h.addInfoField("SOMLOD",    "1", "Float",   "Somatic log-odds (LLR of somatic vs non-somatic; see SvabaModels::SomaticLOD)");

  // FORMATs (SV)
  h.addFormatField("GT",   "1", "String",  "Most likely genotype");
  h.addFormatField("AD",   "1", "Integer", "Allele depth: Number of reads supporting the variant");
  h.addFormatField("DP",   "1", "Integer", "Depth of coverage: Number of reads covering site.");
  h.addFormatField("GQ",   "1", "String",  "Genotype quality (currently not supported. Always 0)");
  h.addFormatField("PL",   "G", "Integer", "Phred-scaled genotype likelihoods (0/0,0/1,1/1), normalized so the most likely genotype is 0");
  h.addFormatField("SR",   "1", "Integer", "Number of spanning reads for this variant");
  h.addFormatField("DR",   "1", "Integer", "Number of discordant-supported reads for this variant");
  h.addFormatField("LO",   "1", "Float",   "Log-odds that this variant is real vs artifact");
  h.addFormatField("LO_n", "1", "Float",   "Log-odds that this variant is AF=0 vs AF>=0.5");
  h.addFormatField("KC",   "1", "Integer", "Kmer-spanning reads: unique reads carrying the breakend junction kmer (>=19/20bp, either strand) that were excluded from assembly/r2c (adapter read-through, blacklist); folded into the normal alt count for somatic scoring");
}

void populate_indel_header(VCFHeader& h) {

  // FILTERs
  h.addFilterField("LOWMAPQ",        "Assembly contig has less than MAPQ 10");
  h.addFilterField("SHORTALIGNMENT", "Matched (M) contig frag to left or right of indel < 20 bp");
  h.addFilterField("LOWLOD",         "LOD score is less than the cutoff");
  h.addFilterField("LOWINDELLOD",    "Indel maxlod below the --indel-maxlod cutoff of svaba tovcf/postprocess (written only with --include-nonpass; the bps row itself stays PASS)");
  h.addFilterField("MULTIMATCH",     "Low MAPQ and this contig fragment maps well to multiple locations");
  h.addFilterField("LOWAS",          "Less than 80% of contig length is covered by a supporting read");
  h.addFilterField("NONVAR",         "0/0 is the most likely genotype");
  h.addFilterField("PASS",           "LOD score pass");
  h.addFilterField("VLOWAF",         "allelic fraction < 0.05");
  h.addFilterField("REPVAR",         "Multiple conflicting variants at a highly repetitive region");

  // INFOs
  h.addInfoField("SCTG",     "1", "String",  "Identifier for the contig assembled by svaba to make the indel call");
  h.addInfoField("MAPQ",     "1", "Integer", "Mapping quality (BWA-MEM) of the assembled contig");
  h.addInfoField("SPAN",     "1", "Integer", "Size of the indel");
  h.addInfoField("REPSEQ",   "1", "String",  "Repeat sequence near the variant");
  h.addInfoField("NM",       "1", "Integer", "Number of mismatches of this alignment fragment to reference");
  h.addInfoField("READNAMES",".", "String",  "IDs of ALT reads");
  h.addInfoField("BX",       ".", "String",  "Table of BX tag counts for supporting reads");
  h.addInfoField("DBSNP",    "0", "Flag",    "Variant found in dbSNP");
  h.addInfoField("LOD",      "1", "Float",   "Log of the odds that variant is real vs artifact");

  // SvABA2.0 (v3): VCF 4.5-aligned indel INFO fields.
  h.addInfoField("SOMATIC",  "0", "Flag",    "Somatic indel per svaba's somatic LOD model");
  h.addInfoField("EVENT",    "1", "String",  "Stable indel identifier (populated from BreakPoint::id when available)");
  h.addInfoField("SVTYPE",   "1", "String",  "INS / DEL for indels emitted with explicit SVTYPE");
  h.addInfoField("SVLEN",    "1", "Integer", "Length of the indel (negative for deletions)");
  h.addInfoField("MAXLOD",   "1", "Float",   "Maximum per-sample log-odds (variant vs error) across samples");
  h.addInfoField("SOMLOD",   "1", "Float",   "Somatic log-odds (LLR of somatic vs non-somatic)");
  h.addInfoField("REPEAT_ANNO", "1", "String", "Per-breakend overlap of the --annotation track as 'b1labels|b2labels'. Non-filtering/informational");
  h.addInfoField("POLYA",    "1", "Integer", "Longest poly-A/T homopolymer run (bp) in the inserted sequence; a long run signals retrotransposition/MEI");

  // FORMATs (indel)
  h.addFormatField("GT",   "1", "String",  "Most likely genotype");
  h.addFormatField("AD",   "1", "Integer", "Allele depth: Number of reads supporting the variant");
  h.addFormatField("DP",   "1", "Integer", "Depth of coverage: Number of reads covering site.");
  h.addFormatField("GQ",   "1", "String",  "Genotype quality (currently not supported. Always 0)");
  h.addFormatField("PL",   "G", "Integer", "Phred-scaled genotype likelihoods (0/0,0/1,1/1), normalized so the most likely genotype is 0");
  h.addFormatField("SR",   "1", "Integer", "Number of spanning reads for this variant");
  h.addFormatField("CR",   "1", "Integer", "Number of cigar-supported reads for this variant");
  h.addFormatField("LO",   "1", "Float",   "Log-odds that this variant is real vs artifact");
  h.addFormatField("LO_n", "1", "Float",   "Log-odds that this variant is AF=0 vs AF>=0.5");
  h.addFormatField("KC",   "1", "Integer", "Kmer-spanning reads: unique reads carrying the breakend junction kmer (>=19/20bp, either strand) that were excluded from assembly/r2c (adapter read-through, blacklist); folded into the normal alt count for somatic scoring");
  h.addFormatField("CN",   "1", "Integer", "Reads with an indel CIGAR within 4bp of this indel (not this exact one); in the normal they veto a somatic call");
}

} // namespace

VCFFile::VCFFile(std::string              file,
                 std::string              id,
                 const SvabaSharedConfig& sc,
                 const VCFHeader&         vheader,
                 bool                     nopass,
                 bool                     m_verbose,
                 bool                     skip_dedup_in_ctor,
                 bool                     lean_load) {

  filename        = file;
  analysis_id     = id;
  verbose         = m_verbose;
  include_nonpass = nopass;
  skip_dedup      = skip_dedup_in_ctor;  // captured before ctor's deduplicate() runs

  // Seed both headers from the caller-provided base (which carries contig
  // and sample field lines), then layer on the SV- and indel-specific
  // INFO/FILTER/FORMAT blocks.
  sv_header    = vheader;
  indel_header = vheader;
  populate_sv_header(sv_header);
  populate_indel_header(indel_header);

  // Open the gzipped bps file stream.
  igzstream infile(file.c_str(), std::ios::in);
  if (!infile) {
    std::cerr << "Can't read file " << file << " for parsing VCF\n";
    std::exit(EXIT_FAILURE);
  }

  std::cerr << "...vcf - reading breakpoints: " << file << '\n';

  // Per-contig cap: if more than VCF_SECONDARY_CAP pairs share the same
  // cname, drop additional ones to avoid runaway output at pileups.
  std::unordered_map<std::string, int> cname_count;

  std::string line;
  // Skip the first row — it's the column header emitted by BreakPoint::header().
  std::getline(infile, line, '\n');

  // 0-based tab-delimited field of a bps row (empty view if absent).
  auto tab_field = [](const std::string& l, int col) -> std::string_view {
    size_t b = 0;
    for (int i = 0; i < col; ++i) {
      b = l.find('\t', b);
      if (b == std::string::npos) return {};
      ++b;
    }
    const size_t e = l.find('\t', b);
    return std::string_view(l).substr(b, e == std::string::npos ? e : e - b);
  };
  size_t n_lean_skipped = 0, n_read = 0;

  int line_count = 0;
  while (std::getline(infile, line, '\n')) {

    if (line.empty() || line[0] == '#')
      continue;

    // BreakPoint parser will fail if any chr is unknown. Skip defensively.
    if (line.find("Unknown") != std::string::npos)
      continue;

    // The kept rows are held in memory; stop cleanly rather than thrash.
    if ((n_read++ & 0x3FFF) == 0)
      svabaUtils::requireMemHeadroom("svaba tovcf (reading breakpoints)",
                                     static_cast<size_t>(line_count));

    // lean_load: decide from the raw line whether any writer can use this
    // row. A non-PASS row still counts toward its contig's cap, exactly as
    // when it was parsed and held.
    if (lean_load) {
      const std::string_view conf = tab_field(line, 31);
      if (!conf.empty() && conf != "PASS") {
        const std::string_view ev = tab_field(line, 59);
        if (ev.empty() || ev == ".") {
          ++cname_count[std::string(tab_field(line, 29))];
          ++n_lean_skipped;
          continue;
        }
      }
    }

    // Parse one bps.txt.gz row into a heap BreakPoint. Must be shared_ptr
    // because BreakPoint is non-copyable/non-movable.
    std::shared_ptr<BreakPoint> bp;
    try {
      bp = std::make_shared<BreakPoint>(line, &sc);
    } catch (const std::exception& e) {
      std::cerr << "Warning: failed to parse bps line: " << e.what() << '\n';
      continue;
    }

    // Honor the unfiltered/filtered flag from the caller. Gate on
    // `confidence` (the FILTER column string) rather than bp->pass —
    // the parser doesn't repopulate the `pass` bool from the dump,
    // and the scorer only updates `confidence`, so `confidence` is
    // the single source of truth for "did this record PASS".
    if (!include_nonpass && bp->confidence != "PASS")
      continue;

    // Per-contig cap: cap the number of entries per contig name.
    if (++cname_count[bp->cname] >= VCF_SECONDARY_CAP)
      continue;

    auto vpair = std::make_shared<VCFEntryPair>(bp);

    if (bp->svtype == SVType::INDEL)
      indels.emplace(line_count, vpair);
    else
      entry_pairs.emplace(line_count, vpair);

    ++line_count;
  }

  if (lean_load)
    std::cerr << "...vcf - skipped " << SeqLib::AddCommas(n_lean_skipped)
              << " non-PASS rows at load (not written without --include-nonpass)\n";
  std::cerr << "...vcf - read in "
            << SeqLib::AddCommas(indels.size())      << " indels and "
            << SeqLib::AddCommas(entry_pairs.size()) << " SVs\n";
  std::cerr << "...vcf - SV deduplicating "
            << SeqLib::AddCommas(entry_pairs.size()) << " events\n";

  deduplicate(sc.header);

  std::cerr << "...vcf - SV deduplicated down to "
            << SeqLib::AddCommas(entry_pairs.size() - dups.size())
            << " break pairs\n";
}

// ===========================================================================
// Dedupe — SVs via paired-breakend interval-tree matching, indels via hash.
// ===========================================================================

namespace {

// Extension of GenomicRegion carrying the entry_pairs key and a pass flag.
class GenomicRegionWithID : public SeqLib::GenomicRegion {
 public:
  GenomicRegionWithID(int32_t c, uint32_t p1, uint32_t p2, int i, int p)
      : SeqLib::GenomicRegion(c, p1, p2), id(i), pass(p) {}
  uint32_t id   : 30;
  uint32_t pass : 2;
};

} // namespace

void VCFFile::deduplicate(const SeqLib::BamHeader& header) {

  // SvABA2.0: `svaba tovcf` receives a bps.txt.gz that has already been
  // sorted + deduped by scripts/svaba_postprocess.sh (step 3). Rerunning
  // the internal paired-interval-tree dedup on that input is wasted work
  // and can introduce its own collisions via the high-overlap blacklist
  // logic below. Short-circuit when the caller opts in.
  if (skip_dedup) {
    if (verbose)
      std::cerr << "...vcf - skip_dedup set, bypassing internal dedupe\n";
    return;
  }


  // Build separate interval trees for left (b1) and right (b2) breakends.
  SeqLib::GenomicRegionCollection<GenomicRegionWithID> grv1;
  SeqLib::GenomicRegionCollection<GenomicRegionWithID> grv2;

  for (const auto& kv : entry_pairs) {
    const auto& bpp = kv.second->bp;
    // Use the confidence string (not the stale bp->pass bool) to
    // decide PASS status for the dedup grouping — see BreakPoint.cpp
    // parser note: pass never gets repopulated from the dumped
    // confidence column, so it's 0 across all parsed records.
    const int bp_pass_int = (bpp->confidence == "PASS") ? 1 : 0;
    grv1.add(GenomicRegionWithID(bpp->b1.gr.chr, bpp->b1.gr.pos1,
                                 bpp->b1.gr.pos2, kv.first,
                                 bp_pass_int));
    grv2.add(GenomicRegionWithID(bpp->b2.gr.chr, bpp->b2.gr.pos1,
                                 bpp->b2.gr.pos2, kv.first,
                                 bp_pass_int));
  }
  grv1.CreateTreeMap();
  grv2.CreateTreeMap();
  assert(grv1.size() == grv2.size());

  // Regions blacklisted mid-pass because they turned out to be SV pileups.
  SeqLib::GenomicRegionCollection<SeqLib::GenomicRegion> high_overlap_blacklist;

  size_t count = 0;

  for (const auto& kv : entry_pairs) {
    const int current_key = kv.first;
    const auto& pair = kv.second;
    const auto& bpp  = pair->bp;

    // Tighter pad for small intrachrom events, looser for interchrom / large.
    const int pad =
        (bpp->b1.gr.chr != bpp->b2.gr.chr ||
         std::abs(bpp->b1.gr.pos1 - bpp->b2.gr.pos1) > DEDUPEPAD * 2)
            ? DEDUPEPAD
            : 10;

    if (verbose && (count % 20000 == 0))
      std::cerr << "...deduping at " << SeqLib::AddCommas(count) << '\n';
    ++count;

    // Blacklist check for either breakend.
    SeqLib::GenomicIntervalVector bad1, bad2;
    auto fb1 = high_overlap_blacklist.GetTree()->find(bpp->b1.gr.chr);
    auto fb2 = high_overlap_blacklist.GetTree()->find(bpp->b2.gr.chr);
    if (fb1 != high_overlap_blacklist.GetTree()->end()) {
      fb1->second.findOverlapping(bpp->b1.gr.pos1 - pad,
                                  bpp->b1.gr.pos1 + pad, bad1);
      if (!bad1.empty()) { dups.insert(current_key); continue; }
    }
    if (fb2 != high_overlap_blacklist.GetTree()->end()) {
      fb2->second.findOverlapping(bpp->b2.gr.pos1 - pad,
                                  bpp->b2.gr.pos1 + pad, bad2);
      if (!bad2.empty()) { dups.insert(current_key); continue; }
    }

    // Find all entries whose b1/b2 fall within pad of this one's b1/b2.
    SeqLib::GenomicIntervalVector giv1, giv2;
    auto ff1 = grv1.GetTree()->find(bpp->b1.gr.chr);
    auto ff2 = grv2.GetTree()->find(bpp->b2.gr.chr);
    assert(ff1 != grv1.GetTree()->end());
    assert(ff2 != grv2.GetTree()->end());

    ff1->second.findContained(bpp->b1.gr.pos1 - pad,
                              bpp->b1.gr.pos1 + pad, giv1);
    ff2->second.findContained(bpp->b2.gr.pos1 - pad,
                              bpp->b2.gr.pos1 + pad, giv2);

    // If this breakend is in a region hit by more than HIGH_OVERLAP_LIMIT
    // other breakends, treat it as an SV pileup: blacklist the region and
    // drop the current entry.
    if (giv1.size() > HIGH_OVERLAP_LIMIT) {
      SeqLib::GenomicRegion gr_bad = bpp->b1.gr;
      std::cerr << "...added " << gr_bad << " with " << giv1.size()
                << " overlaps to SV-pileup blacklist at dedupe\n"
                << "NB: Any SV with one breakend occuring more than "
                << HIGH_OVERLAP_LIMIT
                << " times will be removed. To change this behavior, "
                << "adjust HIGH_OVERLAP_LIMIT in vcf.cpp and recompile/run\n";
      gr_bad.Pad(BAD_REGION_PAD);
      high_overlap_blacklist.add(gr_bad);
      high_overlap_blacklist.CreateTreeMap();
      dups.insert(current_key);
      continue;
    }
    if (giv2.size() > HIGH_OVERLAP_LIMIT) {
      SeqLib::GenomicRegion gr_bad = bpp->b2.gr;
      std::cerr << "...added " << gr_bad << " with " << giv2.size()
                << " overlaps to SV-pileup blacklist at dedupe\n";
      gr_bad.Pad(BAD_REGION_PAD);
      high_overlap_blacklist.add(gr_bad);
      high_overlap_blacklist.CreateTreeMap();
      dups.insert(current_key);
      continue;
    }

    assert(giv1.size() <= HIGH_OVERLAP_LIMIT);
    assert(giv2.size() <= HIGH_OVERLAP_LIMIT);

    // A hit is a dup if the same entry_pairs key appears on BOTH sides, with
    // matching strands and matching pass status. Source of truth for
    // PASS is confidence == "PASS" (see note at top of deduplicate()).
    const bool   is_pass  = (pair->e1.bp->confidence == "PASS");
    const char   s1_here  = bpp->b1.gr.strand;
    const char   s2_here  = bpp->b2.gr.strand;

    std::unordered_map<int, std::pair<size_t, size_t>> key_count;

    for (const auto& j : giv1) {
      const auto& hit = grv1.at(j.value);
      if (hit.id == current_key) continue;
      if ((is_pass == static_cast<bool>(hit.pass)) &&
          entry_pairs[hit.id]->bp->b1.gr.strand == s1_here)
        ++key_count[hit.id].first;
    }
    for (const auto& j : giv2) {
      const auto& hit = grv2.at(j.value);
      if (hit.id == current_key) continue;
      if ((is_pass == static_cast<bool>(hit.pass)) &&
          entry_pairs[hit.id]->bp->b2.gr.strand == s2_here)
        ++key_count[hit.id].second;
    }

    // If this entry has a "twin" with a worse (lower) score than ours, mark
    // the twin — not ours — as a dup. Ties break by `operator<` on BreakPoint.
    // Exception: TSI_LOCAL/TSI_GLOBAL annotate the same underlying event in
    // two ways and should NOT dup each other.
    for (const auto& kc : key_count) {
      if (kc.second.first == 0 || kc.second.second == 0)
        continue;

      const auto& other = entry_pairs[kc.first];

      if (*bpp < *other->bp) {
        const bool local_global_pair =
            (bpp->svtype          == SVType::TSI_LOCAL  &&
             other->bp->svtype    == SVType::TSI_GLOBAL) ||
            (bpp->svtype          == SVType::TSI_GLOBAL &&
             other->bp->svtype    == SVType::TSI_LOCAL);
        if (local_global_pair) {
          // don't dup: intentional double-annotation
        } else {
          dups.insert(kc.first);
        }
      }
    }
  }

  // --- Indel dedupe: cheap hash on (chr, pos, REF, ALT). ---
  if (verbose)
    std::cerr << "...vcf - hashing " << SeqLib::AddCommas(indels.size())
              << " indels for dedupe\n";

  std::unordered_set<std::string> seen;
  VCFEntryPairMap deduped_indels;
  deduped_indels.reserve(indels.size());

  for (const auto& kv : indels) {
    std::string key;
    try {
      const auto& b1 = kv.second->e1.bp->b1;
      key = std::to_string(b1.gr.chr) + ':' +
            std::to_string(b1.gr.pos1) + '_' +
            kv.second->e1.getRefString() + '_' +
            kv.second->e1.getAltString(header);
    } catch (...) {
      std::cerr << "indel dedupe: error building hash key for entry "
                << kv.first << '\n';
      continue;
    }
    if (seen.insert(key).second)
      deduped_indels.emplace(kv.first, kv.second);
  }
  indels = std::move(deduped_indels);
}

// ===========================================================================
// Writers
// ===========================================================================

void VCFFile::writeIndels(std::string              basename,
                          bool                     /*zip*/,
                          bool                     /*onefile*/,
                          const SeqLib::BamHeader& header) const {

  // The legacy writer emitted a single combined indel VCF regardless of
  // zip/onefile flags; we preserve that behavior to avoid surprising
  // downstream consumers.
  const std::string out_name = basename + "germline.indel.vcf";

  std::ofstream out(out_name);
  if (!out) {
    std::cerr << "vcf: failed to open " << out_name << " for writing\n";
    return;
  }

  out << indel_header << '\n';

  // Collect e1 of every indel pair into a vector, sort by genomic position.
  VCFEntryVec rows;
  rows.reserve(indels.size());
  for (const auto& kv : indels)
    rows.push_back(kv.second->e1);

  std::sort(rows.begin(), rows.end());

  for (const auto& r : rows) {
    // PASS/FILTER gate: use the confidence string as source of truth
    // (bp->pass is a stale bool; see parser note in BreakPoint.cpp).
    if (r.bp->confidence != "PASS" && !include_nonpass)
      continue;
    out << r.toFileString(header) << '\n';
  }
}

void VCFFile::writeSVs(std::string              basename,
                       bool                     /*zip*/,
                       bool                     /*onefile*/,
                       const SeqLib::BamHeader& header) const {

  const std::string out_name = basename + "germline.sv.vcf";

  std::ofstream out(out_name);
  if (!out) {
    std::cerr << "vcf: failed to open " << out_name << " for writing\n";
    return;
  }

  out << sv_header << '\n';

  // Pull both breakends of each surviving pair into a flat vector, sort,
  // then emit. Skip entries marked as dups during dedupe.
  VCFEntryVec rows;
  rows.reserve(entry_pairs.size() * 2);
  for (const auto& kv : entry_pairs) {
    if (dups.count(kv.first)) continue;
    rows.push_back(kv.second->e1);
    rows.push_back(kv.second->e2);
  }

  std::sort(rows.begin(), rows.end());

  for (const auto& r : rows) {
    // PASS/FILTER gate: use the confidence string as source of truth
    // (bp->pass is a stale bool; see parser note in BreakPoint.cpp).
    if (r.bp->confidence != "PASS" && !include_nonpass)
      continue;
    out << r.toFileString(header) << '\n';
  }
}

// ===========================================================================
// SvABA2.0: symbolic-allele classifier + single-file writers (tovcf path).
// ===========================================================================

namespace {

// Classify a BreakPoint pair to decide whether it can be emitted as a
// single symbolic-allele record (<DEL>/<DUP>/<INV>) instead of two paired
// BND records. Conservative:
//   - both breakends must live on the same chromosome
//   - INDEL records keep their existing REF/ALT shape (not this path)
//   - strand pattern, read with the LOWER-coordinate breakend first,
//     determines the symbolic kind. svaba strand convention (set in
//     BreakEnd::transferContigAlignmentData): '+' = the retained sequence
//     lies to the LEFT of the break, '-' = it lies to the RIGHT.
//       +/-            -> <DEL>  left piece ends at lo, right piece resumes at hi
//       -/+            -> <DUP>  hi end joined back onto lo (tandem dup)
//       +/+  or  -/-   -> <INV>  two same-facing ends joined: one piece flipped
//   - b1/b2 are NOT guaranteed to be in coordinate order (the dedup can keep
//     the reciprocal row), so swap the strands when b1 is the higher end;
//     otherwise a deletion stored hi-first reads -/+ and is mislabeled DUP.
//   - anything ambiguous / inter-chrom falls through to BND.
// Returns empty string when the pair should stay as paired BND.
std::string classify_symbolic_kind(const BreakPoint& bp) {
  if (bp.svtype == SVType::INDEL)        return "";
  if (bp.b1.gr.chr != bp.b2.gr.chr)      return "";
  const bool b1_is_lo = bp.b1.gr.pos1 <= bp.b2.gr.pos1;
  const char s_lo = b1_is_lo ? bp.b1.gr.strand : bp.b2.gr.strand;
  const char s_hi = b1_is_lo ? bp.b2.gr.strand : bp.b1.gr.strand;
  if (s_lo == '+' && s_hi == '-')        return "DEL";
  if (s_lo == '-' && s_hi == '+')        return "DUP";
  if (s_lo == s_hi && (s_lo == '+' || s_lo == '-')) return "INV";
  return "";
}

// ---------------------------------------------------------------------------
// SV record coordinates (Manta convention). svaba's breakends (bps pos1/pos2)
// are where each contig fragment's alignment ends, and each fragment extends
// through every base it matches, so a junction with microhomology of length
// h is reported at the right-most placement for a `+` breakend and the
// left-most for a `-` breakend. The true junction can sit at any of h+1
// placements; verified against simulated truth (test/, F11/F15/F16):
//   `+` breakend p  ->  [p - h, p]        `-` breakend p  ->  [p, p + h]
// and the two ends move together: in the same direction when their strands
// differ (DEL, DUP, translocation), opposite directions when they match (INV).
//
// We emit the placement whose first coordinate is left-most, with CIPOS /
// CIEND giving the range the coordinate can slide over (so 0,h for the
// left-most end; -h,0 for a coupled end that moves left as it moves right).
// ---------------------------------------------------------------------------
namespace {

int homology_len(const BreakPoint& bp) {
  return bp.imprecise == 1 ? 0 : static_cast<int>(bp.homology.length());
}

// 1-based reference base at `pos1` (1-based). Empty on failure.
std::string ref_base(const SeqLib::RefGenome* ref, const std::string& chr, int pos1) {
  if (!ref || pos1 < 1) return {};
  try {
    std::string b = ref->QueryRegion(chr, pos1 - 1, pos1 - 1);
    for (auto& c : b) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return b;
  } catch (const std::exception&) {
    return {};
  }
}

}  // namespace

// Symbolic record (<DEL>/<DUP>/<INV>) on one chromosome. lo/hi are the two
// breakends (1-based), s_lo/s_hi their strands. POS is the padding base
// before the affected segment: the lo breakend itself when it is `+`
// (last retained base), one base left of it when `-` (first affected base);
// END is the last affected base: hi when `+`, hi - 1 when `-`.
static bool set_symbolic_coords(VCFEntry& e, const SeqLib::BamHeader& header,
                                const SeqLib::RefGenome* ref) {
  const BreakPoint& bp = *e.bp;
  const bool b1lo = bp.b1.gr.pos1 <= bp.b2.gr.pos1;
  const BreakEnd& L = b1lo ? bp.b1 : bp.b2;
  const BreakEnd& H = b1lo ? bp.b2 : bp.b1;
  const int  h  = homology_len(bp);
  const char sl = L.gr.strand, sh = H.gr.strand;
  // left-most placement of lo, and the coupled position of hi
  const int lo = L.gr.pos1 + 1 - (sl == '+' ? h : 0);
  int hi;
  if (sl != sh) { hi = H.gr.pos1 + 1 - (sh == '+' ? h : 0); e.ciend_lo = 0;  e.ciend_hi = h; }
  else          { hi = H.gr.pos1 + 1 + (sh == '-' ? h : 0); e.ciend_lo = -h; e.ciend_hi = 0; }
  e.cipos_lo = 0; e.cipos_hi = h;
  e.sym_pos = (sl == '+') ? lo : lo - 1;
  e.sym_end = (sh == '+') ? hi : hi - 1;
  if (e.sym_end <= e.sym_pos || e.sym_pos < 1) return false;
  e.sym_ref = ref_base(ref, L.gr.ChrName(header), e.sym_pos);
  if (e.sym_ref.empty()) return false;
  e.coords_set = true;
  return true;
}

// BND pair: b1 at its left-most placement (CIPOS 0,h); b2 coupled to it.
static void set_bnd_coords(VCFEntry& e1, VCFEntry& e2, const SeqLib::BamHeader& header,
                           const SeqLib::RefGenome* ref) {
  const BreakPoint& bp = *e1.bp;
  const int  h  = homology_len(bp);
  const char s1 = bp.b1.gr.strand, s2 = bp.b2.gr.strand;
  const int p1 = bp.b1.gr.pos1 + 1 - (s1 == '+' ? h : 0);
  int p2, c2lo, c2hi;
  if (s1 != s2) { p2 = bp.b2.gr.pos1 + 1 - (s2 == '+' ? h : 0); c2lo = 0;  c2hi = h; }
  else          { p2 = bp.b2.gr.pos1 + 1 + (s2 == '-' ? h : 0); c2lo = -h; c2hi = 0; }
  const std::string r1 = ref_base(ref, bp.b1.gr.ChrName(header), p1);
  const std::string r2 = ref_base(ref, bp.b2.gr.ChrName(header), p2);
  if (r1.empty() || r2.empty()) return;  // leave raw coordinates
  e1.sym_pos = p1; e1.mate_pos = p2; e1.sym_ref = r1; e1.cipos_lo = 0;    e1.cipos_hi = h;
  e2.sym_pos = p2; e2.mate_pos = p1; e2.sym_ref = r2; e2.cipos_lo = c2lo; e2.cipos_hi = c2hi;
  e1.coords_set = e2.coords_set = true;
}

// Sort key used by the single-file writers: for a BND entry use its
// represented breakend; for a symbolic entry use the lower of the two
// endpoints (matching VCF convention for the POS of a symbolic SV).
bool entry_lt_for_output(const VCFEntry& a, const VCFEntry& b) {
  // Symbolic records sort by their emitted POS (sym_pos, 1-based), which for
  // <DUP> is one base left of the lower breakend; compare on (chr, 0-based
  // pos) so symbolic and BND rows interleave in true coordinate order.
  if (a.symbolic_rep || b.symbolic_rep || a.coords_set || b.coords_set) {
    auto key = [](const VCFEntry& e) {
      const BreakEnd* be = (e.id_num == 1) ? &e.bp->b1 : &e.bp->b2;
      if (e.mei_rep)      return std::make_pair(e.mei_chr, e.sym_pos - 1);
      if (e.symbolic_rep) return std::make_pair(e.bp->b1.gr.chr, e.sym_pos - 1);
      if (e.coords_set)   return std::make_pair(be->gr.chr, e.sym_pos - 1);
      return std::make_pair(be->gr.chr, be->gr.pos1);
    };
    const auto ka = key(a), kb = key(b);
    if (ka != kb) return ka < kb;
  }
  const BreakEnd* ba = a.symbolic_rep
      ? (a.bp->b1.gr.pos1 < a.bp->b2.gr.pos1 ? &a.bp->b1 : &a.bp->b2)
      : (a.id_num == 1 ? &a.bp->b1 : &a.bp->b2);
  const BreakEnd* bb = b.symbolic_rep
      ? (b.bp->b1.gr.pos1 < b.bp->b2.gr.pos1 ? &b.bp->b1 : &b.bp->b2)
      : (b.id_num == 1 ? &b.bp->b1 : &b.bp->b2);
  return ba->gr < bb->gr;
}

// SvABA v8: one <INS:ME:...> record for the rows of a mobile-element insertion
// event. The best row (PASS first, then highest maxlod) supplies FILTER, QUAL,
// LODs and genotypes -- its read support is already pooled over the event's
// junctions. Coordinates follow the inserted haplotype
//   ref[.. P+] + INSERT + ref[P- ..]
// where P+ is the anchor of the junction whose retained sequence is on the
// left ('+') and P- the first base after the insert ('-'); the target-site
// duplication is ref[P- .. P+]. POS = P+ (the base the insert follows), or
// P- - 1 when only the right junction was assembled.
static int me_consensus_length(const std::string& name) {
  static const std::unordered_map<std::string, int> len = [] {
    std::unordered_map<std::string, int> m;
    svaba::MobileElementIndex ix;
    ix.loadBuiltin();
    for (size_t i = 0; i < ix.size(); ++i)
      m[ix.name(static_cast<int>(i))] = ix.length(static_cast<int>(i));
    return m;
  }();
  auto it = len.find(name);
  return it == len.end() ? -1 : it->second;
}

// Partnered 3' transduction with only the source's far end assembled (`src`,
// 1-based): the transduced segment starts at the source element's 3' end,
// which lies upstream of `src` in the reference. Scan +-15 kb of reference for
// the nearest L1 3' end (a hit ending within 30 bp of the consensus end) whose
// sense direction points at `src`; return the transduced length, or 0.
static int partnered_td_length(const SeqLib::RefGenome* ref, const std::string& chr, int src) {
  static const svaba::MobileElementIndex ix = [] {
    svaba::MobileElementIndex m; m.loadBuiltin(); return m; }();
  constexpr int kWin = 15000, kStep = 150, kQ = 300;
  const int lo = std::max(1, src - kWin);
  std::string seq;
  try { seq = ref->QueryRegion(chr, lo - 1, src + kWin - 1); } catch (const std::exception&) { return 0; }
  for (auto& c : seq) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  int best = 0;
  for (int off = 0; off + kQ <= static_cast<int>(seq.size()); off += kStep) {
    const auto h = ix.query(std::string_view(seq).substr(off, kQ));
    if (!h.ok() || ix.family(h.elem) != "L1") continue;
    const int clen = ix.length(h.elem);
    if (h.c_end < clen - 30) continue;                 // not the element's 3' end
    // reference coordinate of the element's 3' end; sense '+' ends on the right
    const int end3 = h.rev ? lo + off + h.q_start : lo + off + h.q_end - 1;
    const int len = h.rev ? end3 - src : src - end3;   // src must lie downstream
    if (len > 0 && (best == 0 || len < best)) best = len;
  }
  return best;
}

static bool build_mei_record(const std::string& ev, const std::vector<const VCFEntryPair*>& grp_in,
                             const SeqLib::BamHeader& header, const SeqLib::RefGenome* ref,
                             VCFEntry& e) {
  if (grp_in.empty() || !ref) return false;
  auto parse = [](const std::string& mi) {
    std::vector<std::string> f;
    std::stringstream ss(mi); std::string t;
    while (std::getline(ss, t, '/')) f.push_back(t);
    return f;
  };
  auto better = [](const BreakPoint& a, const BreakPoint& b) {
    const bool pa = a.confidence == "PASS", pb = b.confidence == "PASS";
    if (pa != pb) return pa;
    if (a.max_lod != b.max_lod) return a.max_lod > b.max_lod;
    return a.cname < b.cname;
  };
  // Best row first, so every "first one wins" choice below (transduction
  // source among equal-length candidates, polarity among equal poly-A runs)
  // goes to the best-supported row and does not depend on the order the rows
  // were read in.
  std::vector<const VCFEntryPair*> grp = grp_in;
  std::sort(grp.begin(), grp.end(), [&](const VCFEntryPair* x, const VCFEntryPair* y) {
    const BreakPoint& a = *x->bp; const BreakPoint& b = *y->bp;
    if (better(a, b)) return true;
    if (better(b, a)) return false;
    if (a.b1.gr.pos1 != b.b1.gr.pos1) return a.b1.gr.pos1 < b.b1.gr.pos1;
    if (a.b2.gr.chr  != b.b2.gr.chr)  return a.b2.gr.chr  < b.b2.gr.chr;
    return a.b2.gr.pos1 < b.b2.gr.pos1;
  });
  // representative row (FILTER / QUAL / LODs / genotypes): best of all rows;
  // the element is named by the best element row (transduction rows don't
  // carry one)
  const VCFEntryPair* rep = grp.front();
  const VCFEntryPair* rep_me = nullptr;
  for (const auto* p : grp) {
    if (better(*p->bp, *rep->bp)) rep = p;
    const auto f = parse(p->bp->me_info);
    if (f.size() >= 6 && f[0] != "TD" && (!rep_me || better(*p->bp, *rep_me->bp))) rep_me = p;
  }
  std::string fam = "TD", name;
  char strand = '.';
  if (rep_me) {
    const auto f = parse(rep_me->bp->me_info);
    fam = f[0]; name = f[1]; strand = f[3].empty() ? '.' : f[3][0];
  }

  int chr = -1, p_plus = -1, p_minus = -1, cstart = 1 << 30, cend = -1, polya = 0, td_len = 0;
  std::string td_src;
  bool full = false;
  for (const auto* p : grp) {
    const BreakPoint& b = *p->bp;
    // me_info = FAMILY/NAME/CSTART-CEND/STRAND/POLYA/SIDE
    const auto f = parse(b.me_info);
    if (f.size() < 6) continue;
    const auto dash = f[2].find('-');
    if (dash == std::string::npos) continue;
    const int pa_row = std::atoi(f[4].c_str());
    if (f[0] == "TD") {
      const int len = std::atoi(f[2].substr(dash + 1).c_str());
      if (td_src.empty() || len > td_len) { td_src = f[1]; td_len = std::max(td_len, len); }
    } else {
      if (f[1] != name) continue;   // a different element at the same site
      cstart = std::min(cstart, std::atoi(f[2].substr(0, dash).c_str()));
      cend   = std::max(cend,   std::atoi(f[2].substr(dash + 1).c_str()));
      // polarity from the poly-A (3') junction when there is one: an L1's 5'
      // end can be inverted (twin priming), its 3' end never is
      if (pa_row > polya && pa_row >= 8 && !f[3].empty()) strand = f[3][0];
    }
    polya = std::max(polya, pa_row);
    if (b.me_side == 3) {   // both anchors: the '+' one is left of the insert
      full = true; chr = b.b1.gr.chr;
      for (const BreakEnd* x : {&b.b1, &b.b2}) {
        if (x->gr.strand == '+') p_plus = std::max(p_plus, x->gr.pos1 + 1);
        else p_minus = p_minus < 0 ? x->gr.pos1 + 1 : std::min(p_minus, x->gr.pos1 + 1);
      }
      continue;
    }
    const BreakEnd& an = b.meAnchor();
    chr = an.gr.chr;
    if (an.gr.strand == '+') p_plus = std::max(p_plus, an.gr.pos1 + 1);
    else p_minus = p_minus < 0 ? an.gr.pos1 + 1 : std::min(p_minus, an.gr.pos1 + 1);
  }
  if (chr < 0 || (rep_me && cend < 0)) return false;

  e = rep->e1;
  e.mei_rep = true;
  e.symbolic_rep = true;
  e.mei_chr = chr;
  e.symbolic_kind = fam == "L1" ? "INS:ME:LINE1" : fam == "ALU" ? "INS:ME:ALU"
                  : fam == "SVA" ? "INS:ME:SVA" : "INS:ME";
  e.sym_pos = p_plus > 0 ? p_plus : p_minus - 1;
  e.sym_end = e.sym_pos;
  e.cipos_lo = e.cipos_hi = e.ciend_lo = e.ciend_hi = 0;
  e.sym_ref = ref_base(ref, header.IDtoName(chr), e.sym_pos);
  if (e.sym_ref.empty()) return false;
  e.coords_set = true;

  // inserted length: element from the 5'-most consensus base seen to its 3'
  // end, plus any transduced segment, plus the poly-A tail (a lower bound
  // when the 5' junction or a transduction's far end is missing)
  const bool both = full || (p_plus > 0 && p_minus > 0);
  int elem_len = 0;
  if (rep_me) {
    const int clen = me_consensus_length(name);
    elem_len = clen > 0 ? clen - cstart + 1 : cend - cstart + 1;
    // an Alu seen from its 3' junction only: nearly all Alu insertions are
    // full length, so assume that rather than report a lower bound
    if (!both && fam == "ALU" && clen > 0) elem_len = clen;
  }
  // partnered transduction with one source end: measure from the source L1
  if (rep_me && !td_src.empty() && td_len == 0 && td_src.find('-') == std::string::npos) {
    const auto us = td_src.find_last_of('_');
    if (us != std::string::npos)
      td_len = partnered_td_length(ref, td_src.substr(0, us), std::atoi(td_src.c_str() + us + 1));
  }
  e.mei_info = {{"POLYA", std::to_string(polya)}, {"EVENT", ev}};
  if (elem_len + td_len > 0)
    e.mei_info.push_back({"SVLEN", std::to_string(elem_len + td_len + polya)});
  if (rep_me) {
    const int clen = me_consensus_length(name);
    e.mei_info.push_back({"MEINFO", name + "," + std::to_string(cstart) + "," +
                                    std::to_string(clen > 0 ? clen : cend) + "," +
                                    std::string(1, strand)});
  }
  if (!td_src.empty()) {
    // "chr_pos" or "chr_lo-hi" -> chr:pos / chr:lo-hi
    std::string t = td_src;
    const auto us = t.find_last_of('_');
    if (us != std::string::npos) t[us] = ':';
    e.mei_info.push_back({"TRANSDUCTION", t});
  }
  if (p_plus > 0 && p_minus > 0 && p_plus - p_minus + 1 >= 0 && p_plus - p_minus + 1 <= 60)
    e.mei_info.push_back({"TSDLEN", std::to_string(p_plus - p_minus + 1)});
  if (!both || (!rep_me && td_len == 0)) e.mei_info.push_back({"IMPRECISE", ""});
  return true;
}

// Open path for writing (gzipped or plain). Returns empty unique_ptr on
// failure, with the error already logged to stderr.
std::unique_ptr<std::ostream> open_vcf_out(const std::string& path, bool gzip) {
  if (gzip) {
    auto g = std::make_unique<ogzstream>(path.c_str(), std::ios::out);
    if (!g->good()) {
      std::cerr << "vcf: failed to open " << path << " for writing\n";
      return {};
    }
    return g;
  }
  auto f = std::make_unique<std::ofstream>(path);
  if (!f->good()) {
    std::cerr << "vcf: failed to open " << path << " for writing\n";
    return {};
  }
  return f;
}

} // namespace

void VCFFile::writeSvsSingleFile(const std::string&       path,
                                 bool                     gzip,
                                 const SeqLib::BamHeader& header) const {

  auto out_owner = open_vcf_out(path, gzip);
  if (!out_owner) return;
  std::ostream& out = *out_owner;

  out << sv_header << '\n';

  // Build the emit list. For each pair:
  //   - skip dups (if dedup ran)
  //   - classify symbolic eligibility when sv_format == SYMBOLIC_WHEN_OBVIOUS
  //   - emit one e1 (symbolic) or two (BND) entries into rows
  VCFEntryVec rows;
  rows.reserve(entry_pairs.size() * 2);

  // SvABA v8: mobile-element insertions -- every row of one me_event becomes a
  // single <INS:ME:...> record (see build_mei_record); those rows are then
  // not written as BND/symbolic pairs.
  std::map<std::string, std::vector<const VCFEntryPair*>> mei_groups;
  if (sv_format == SvFormat::SYMBOLIC_WHEN_OBVIOUS)
    for (const auto& kv : entry_pairs) {
      if (dups.count(kv.first)) continue;
      if (kv.second->bp->me_side && !kv.second->bp->me_event.empty())
        mei_groups[kv.second->bp->me_event].push_back(kv.second.get());
    }
  std::unordered_set<const VCFEntryPair*> mei_done;
  for (const auto& [ev, grp] : mei_groups) {
    VCFEntry e;
    if (build_mei_record(ev, grp, header, ref_genome, e)) {
      rows.push_back(e);
      mei_done.insert(grp.begin(), grp.end());
    }
  }

  for (const auto& kv : entry_pairs) {
    if (dups.count(kv.first)) continue;
    if (mei_done.count(kv.second.get())) continue;

    VCFEntryPair pair_copy = *kv.second;  // shallow copy to stamp symbolic_rep
    if (sv_format == SvFormat::SYMBOLIC_WHEN_OBVIOUS) {
      const std::string kind = classify_symbolic_kind(*pair_copy.bp);
      if (!kind.empty() && ref_genome &&
          set_symbolic_coords(pair_copy.e1, header, ref_genome)) {
        pair_copy.e1.symbolic_rep  = true;
        pair_copy.e1.symbolic_kind = kind;
        rows.push_back(pair_copy.e1);
        continue;
      }
    }
    if (ref_genome)
      set_bnd_coords(pair_copy.e1, pair_copy.e2, header, ref_genome);
    rows.push_back(pair_copy.e1);
    rows.push_back(pair_copy.e2);
  }

  std::sort(rows.begin(), rows.end(), entry_lt_for_output);

  for (auto& r : rows) {
    // PASS/FILTER gate: use the confidence string as source of truth
    // (bp->pass is a stale bool; see parser note in BreakPoint.cpp).
    // A PASS SV under the --sv-maxlod floor is treated as non-PASS here,
    // matching what postprocess leaves out of the .pass bps files.
    const bool is_pass = (r.bp->confidence == "PASS");
    const bool low_lod = is_pass && r.bp->max_lod < sv_maxlod;
    if ((!is_pass || low_lod) && !include_nonpass)
      continue;
    r.below_sv_maxlod = low_lod;
    // Stamp the per-entry somlod threshold so fillInfoFields applies
    // the right cutoff to the SOMATIC flag.
    r.somatic_threshold = somatic_threshold;
    out << r.toFileString(header, qual_mode) << '\n';
  }
}

void VCFFile::writeIndelsSingleFile(const std::string&       path,
                                    bool                     gzip,
                                    const SeqLib::BamHeader& header) const {

  auto out_owner = open_vcf_out(path, gzip);
  if (!out_owner) return;
  std::ostream& out = *out_owner;

  out << indel_header << '\n';

  // Indels are always a single REF/ALT record per event (no BND pair),
  // so this is simpler than the SV path: collect e1 of every indel,
  // sort, emit.
  VCFEntryVec rows;
  rows.reserve(indels.size());
  for (const auto& kv : indels)
    rows.push_back(kv.second->e1);

  std::sort(rows.begin(), rows.end());

  for (auto& r : rows) {
    // PASS/FILTER gate: use the confidence string as source of truth
    // (bp->pass is a stale bool; see parser note in BreakPoint.cpp).
    const bool is_pass = (r.bp->confidence == "PASS");
    const bool low_lod = is_pass && r.bp->max_lod < indel_maxlod;
    if ((!is_pass || low_lod) && !include_nonpass)
      continue;
    r.below_indel_maxlod = low_lod;
    r.somatic_threshold = somatic_threshold;
    out << r.toFileString(header, qual_mode) << '\n';
  }
}

// ===========================================================================
// Streaming bps -> VCF (svaba tovcf, 2.6.2). See vcf.h.
// ===========================================================================

namespace {

// Collects finished VCF body lines for one output file. In streaming mode a
// line is written at once, as long as the input stays coordinate-sorted
// (position non-decreasing within a chromosome, each chromosome one block);
// add() returns false on the first row that breaks that. Otherwise lines are
// held and written by finish(), sorted by (chr id, POS, arrival order).
struct VcfLineSink {
  struct Rec { int chr; int pos; size_t seq; std::string line; };

  std::ostream* out = nullptr;
  bool streaming = false;
  std::vector<Rec> held;
  size_t n = 0;
  int cur_chr = -2, last_pos = 0;
  std::unordered_set<int> done_chrs;

  bool add(int chr, int pos, std::string&& line) {
    ++n;
    if (!streaming) {
      held.push_back({chr, pos, n, std::move(line)});
      return true;
    }
    if (chr != cur_chr) {
      if (!done_chrs.insert(chr).second) return false;  // chromosome came back
      cur_chr = chr;
    } else if (pos < last_pos) {
      return false;
    }
    last_pos = pos;
    *out << line << '\n';
    return true;
  }

  void finish() {
    std::sort(held.begin(), held.end(), [](const Rec& a, const Rec& b) {
      if (a.chr != b.chr) return a.chr < b.chr;
      if (a.pos != b.pos) return a.pos < b.pos;
      return a.seq < b.seq;
    });
    for (const auto& r : held) *out << r.line << '\n';
    held.clear();
    held.shrink_to_fit();
  }
};

// 0-based tab-delimited field of a bps row (empty view if absent).
std::string_view bps_tab_field(const std::string& l, int col) {
  size_t b = 0;
  for (int i = 0; i < col; ++i) {
    b = l.find('\t', b);
    if (b == std::string::npos) return {};
    ++b;
  }
  const size_t e = l.find('\t', b);
  return std::string_view(l).substr(b, e == std::string::npos ? e : e - b);
}

} // namespace

void VCFFile::convertStreaming(const std::string&       bps_file,
                               const SvabaSharedConfig& sc,
                               const VCFHeader&         vheader,
                               const std::string&       sv_path,
                               const std::string&       indel_path,
                               bool                     gzip,
                               const SeqLib::BamHeader& header) {
  filename     = bps_file;
  skip_dedup   = true;
  sv_header    = vheader;
  indel_header = vheader;
  populate_sv_header(sv_header);
  populate_indel_header(indel_header);

  if (streamPass(bps_file, sc, sv_path, indel_path, gzip, header, true))
    return;
  std::cerr << "...vcf - " << bps_file << " is not coordinate-sorted (expected the "
            << ".bps.sorted.dedup.txt.gz from svaba postprocess); starting over "
            << "with the indel records held in memory and sorted at the end\n";
  if (!streamPass(bps_file, sc, sv_path, indel_path, gzip, header, false)) {
    std::cerr << "vcf: conversion failed\n";
    std::exit(EXIT_FAILURE);
  }
}

bool VCFFile::streamPass(const std::string& bps_file, const SvabaSharedConfig& sc,
                         const std::string& sv_path, const std::string& indel_path,
                         bool gzip, const SeqLib::BamHeader& header,
                         bool stream_indels) {

  igzstream infile(bps_file.c_str(), std::ios::in);
  if (!infile) {
    std::cerr << "Can't read file " << bps_file << " for parsing VCF\n";
    std::exit(EXIT_FAILURE);
  }
  auto sv_owner    = open_vcf_out(sv_path, gzip);
  auto indel_owner = open_vcf_out(indel_path, gzip);
  if (!sv_owner || !indel_owner) std::exit(EXIT_FAILURE);

  g_hash_avoid.clear();  // record ids restart with the pass

  *sv_owner    << sv_header    << '\n';
  *indel_owner << indel_header << '\n';

  VcfLineSink sv_sink, indel_sink;
  sv_sink.out          = sv_owner.get();
  indel_sink.out       = indel_owner.get();
  indel_sink.streaming = stream_indels;

  std::cerr << "...vcf - reading breakpoints: " << bps_file << '\n';

  const bool symbolic = (sv_format == SvFormat::SYMBOLIC_WHEN_OBVIOUS);

  // One SV entry -> gate -> line. Same gate as writeSvsSingleFile: a PASS SV
  // under --sv-maxlod counts as non-PASS (FILTER LOWSVLOD when included).
  auto emit_sv = [&](VCFEntry& r) {
    const bool is_pass = (r.bp->confidence == "PASS");
    const bool low_lod = is_pass && r.bp->max_lod < sv_maxlod;
    if ((!is_pass || low_lod) && !include_nonpass) return;
    r.below_sv_maxlod   = low_lod;
    r.somatic_threshold = somatic_threshold;
    int chr, pos;
    if (r.symbolic_rep) {
      chr = r.mei_rep ? r.mei_chr : r.bp->b1.gr.chr;
      pos = r.sym_pos;
    } else {
      const BreakEnd* be = (r.id_num == 1) ? &r.bp->b1 : &r.bp->b2;
      chr = be->gr.chr;
      pos = r.coords_set ? r.sym_pos : be->gr.pos1 + 1;
    }
    sv_sink.add(chr, pos, r.toFileString(header, qual_mode));
  };

  // One SV row -> one symbolic record or a BND pair.
  auto emit_pair = [&](VCFEntryPair& pr) {
    if (symbolic) {
      const std::string kind = classify_symbolic_kind(*pr.bp);
      if (!kind.empty() && ref_genome &&
          set_symbolic_coords(pr.e1, header, ref_genome)) {
        pr.e1.symbolic_rep  = true;
        pr.e1.symbolic_kind = kind;
        emit_sv(pr.e1);
        return;
      }
    }
    if (ref_genome)
      set_bnd_coords(pr.e1, pr.e2, header, ref_genome);
    emit_sv(pr.e1);
    emit_sv(pr.e2);
  };

  // Rows of mobile-element events wait for the whole event (rows of one
  // event are not adjacent in the file).
  std::vector<std::shared_ptr<VCFEntryPair>> mei_rows;

  // Per-contig row cap (VCF_SECONDARY_CAP). Keyed by a 64-bit hash of the
  // contig name: one entry per contig in the file, so the names themselves
  // would cost several hundred MB on a genome-wide table.
  std::unordered_map<uint64_t, int> cname_count;
  const auto cname_key = [](std::string_view c) {
    return static_cast<uint64_t>(std::hash<std::string_view>{}(c));
  };
  size_t n_read = 0, n_skipped = 0, n_indel_rows = 0, n_sv_rows = 0;

  std::string line;
  std::getline(infile, line, '\n');  // column header

  while (std::getline(infile, line, '\n')) {

    if (line.empty() || line[0] == '#')
      continue;
    if (line.find("Unknown") != std::string::npos)
      continue;

    if ((n_read++ & 0x3FFF) == 0)
      svabaUtils::requireMemHeadroom("svaba tovcf", n_read);

    // A non-PASS row that will not be written is dropped from the raw line.
    // It still counts toward its contig's cap; rows of an me_event are kept
    // (they feed the event's <INS:ME> record).
    if (!include_nonpass) {
      const std::string_view conf = bps_tab_field(line, 31);
      if (!conf.empty() && conf != "PASS") {
        const std::string_view ev = bps_tab_field(line, 59);
        if (ev.empty() || ev == ".") {
          ++cname_count[cname_key(bps_tab_field(line, 29))];
          ++n_skipped;
          continue;
        }
      }
    }

    std::shared_ptr<BreakPoint> bp;
    try {
      bp = std::make_shared<BreakPoint>(line, &sc);
    } catch (const std::exception& e) {
      std::cerr << "Warning: failed to parse bps line: " << e.what() << '\n';
      continue;
    }

    if (++cname_count[cname_key(bp->cname)] >= VCF_SECONDARY_CAP)
      continue;

    auto pr = std::make_shared<VCFEntryPair>(bp);

    if (bp->svtype == SVType::INDEL) {
      ++n_indel_rows;
      const bool is_pass = (bp->confidence == "PASS");
      const bool low_lod = is_pass && bp->max_lod < indel_maxlod;
      if ((!is_pass || low_lod) && !include_nonpass)
        continue;
      pr->e1.below_indel_maxlod = low_lod;
      pr->e1.somatic_threshold = somatic_threshold;
      if (!indel_sink.add(bp->b1.gr.chr, bp->b1.gr.pos1 + 1,
                          pr->e1.toFileString(header, qual_mode)))
        return false;  // unsorted input: caller redoes the pass
      continue;
    }

    ++n_sv_rows;
    if (symbolic && bp->me_side && !bp->me_event.empty())
      mei_rows.push_back(pr);
    else
      emit_pair(*pr);
  }

  // Mobile-element events: one <INS:ME> record each; rows of an event that
  // does not yield a record are written as ordinary SV rows.
  std::map<std::string, std::vector<const VCFEntryPair*>> mei_groups;
  for (const auto& pr : mei_rows)
    mei_groups[pr->bp->me_event].push_back(pr.get());
  std::unordered_set<const VCFEntryPair*> mei_done;
  for (const auto& [ev, grp] : mei_groups) {
    VCFEntry e;
    if (build_mei_record(ev, grp, header, ref_genome, e)) {
      emit_sv(e);
      mei_done.insert(grp.begin(), grp.end());
    }
  }
  for (const auto& pr : mei_rows)
    if (!mei_done.count(pr.get()))
      emit_pair(*pr);
  std::cerr << "...vcf - " << SeqLib::AddCommas(mei_rows.size())
            << " mobile-element rows in " << SeqLib::AddCommas(mei_groups.size())
            << " events\n";
  mei_rows.clear();

  sv_sink.finish();
  indel_sink.finish();

  if (!include_nonpass)
    std::cerr << "...vcf - skipped " << SeqLib::AddCommas(n_skipped)
              << " non-PASS rows (not written without --include-nonpass)\n";
  std::cerr << "...vcf - read " << SeqLib::AddCommas(n_indel_rows) << " indel rows and "
            << SeqLib::AddCommas(n_sv_rows) << " SV rows; wrote "
            << SeqLib::AddCommas(indel_sink.n) << " indel records and "
            << SeqLib::AddCommas(sv_sink.n) << " SV records\n";
  return true;
}
