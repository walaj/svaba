// svabaOutputWriter.cpp

#include "SvabaOutputWriter.h"
#include "SvabaThreadUnit.h"
#include "SvabaUtils.h"
#include "BreakPoint.h"
#include "DiscordantCluster.h"
#include "SvabaSharedConfig.h"

#include <htslib/sam.h>

#include <mutex>
#include <stdexcept>

using namespace std;

namespace {

  // one mutex to serialize ALL threads writes
  static mutex writeMutex_;

}

// Build a new BamHeader that prepends an @HD line (with the given sort order)
// to the @SQ block of `src`. Avoids SeqLib::BamHeader::AsString(), which
// blindly dereferences h->text; in modern htslib that field is lazy and is
// often NULL until sam_hdr_str() materializes it, causing a segfault.
static SeqLib::BamHeader make_header_with_hd(const SeqLib::BamHeader& src,
                                             const std::string& so) {
  std::string txt = "@HD\tVN:1.6\tSO:" + so + "\n";

  const bam_hdr_t* h = src.get();
  if (h) {
    // sam_hdr_str forces htslib to regenerate the textual form from its
    // internal representation and caches it in h->text.
    const char* cur = sam_hdr_str(const_cast<bam_hdr_t*>(h));
    if (cur) txt += cur;
  }

  return SeqLib::BamHeader(txt);
}

SvabaOutputWriter::SvabaOutputWriter(SvabaLogger& logger_, SvabaOptions& opts_)
  : logger(logger_), opts(opts_)
{ }

// init(): call once, from run_svaba.cpp immediately after you've parsed
// your opts and before you shoot off any threads.
void SvabaOutputWriter::init(const string& analysis_id,
			     const SeqLib::BamHeader& b_header) {

  // keep a local reference to the header
  bam_header_ = b_header;
  analysis_id_ = analysis_id;

  // open our gzipped text outputs
  //
  // Per-thread r2c.txt.gz streams are opened by svabaThreadUnit itself
  // (see its ctor) — nothing to open here for that output. What's left
  // on this shared-writer path is only the small coordination outputs
  // where mutex contention is a non-issue.
  svabaUtils::fopen(analysis_id + ".bps.txt.gz",        os_allbps_);
  svabaUtils::fopen(analysis_id + ".discordant.txt.gz",  os_discordant_);
  svabaUtils::fopen(analysis_id + ".runtime.txt",  os_runtime_);

  // write the header line for breakpoints file:
  os_allbps_ << BreakPoint::header();
  for (auto &p : opts.bams) 
    os_allbps_ << "\t" << p.first << "_" << p.second;
  os_allbps_ << "\n";

  // write the header line for runtime file
  os_runtime_ <<
    svabaUtils::svabaTimer::header << "\n";
  
  // write the header line for discordant clusters:
  os_discordant_ << DiscordantCluster::header() << "\n";

  // BAM output for aligned contigs
  std::string aligned_contigs_bam_path = analysis_id;
  aligned_contigs_bam_path.append(".contigs.bam");
  b_contig_writer_ = SeqLib::BamWriter(SeqLib::BAM);
  auto hdr_unsorted = make_header_with_hd(b_header, "unsorted");
  b_contig_writer_.SetHeader(hdr_unsorted);  
  if (!b_contig_writer_.Open(aligned_contigs_bam_path)) {    
    std::cerr << "ERROR: could not open aligned contig writer " <<
      aligned_contigs_bam_path << std::endl;
    exit(EXIT_FAILURE);
  }
  b_contig_writer_.WriteHeader();
  
  
}

void SvabaOutputWriter::writeUnit(svabaThreadUnit& unit,
				  SvabaSharedConfig& sc) {

  // SvABA2.0: stamp a comma-joined aux tag on any record whose
  // UniqueName (svabaRead) or Qname (bwa-aligned corrected record)
  // appears in one of the thread-unit maps. The svabaRead pointer
  // path already tagged weird/discordant records during the r2c and
  // BP-finalization passes, but the corrected records are newly-
  // aligned by bwa and need tagging here. We apply uniformly so the
  // tag is present in every tagged BAM.
  //
  //   bi:Z — bp_ids of variants this read supports as ALT (subset,
  //          v3 — pre-v3 this was cnames; switched to bp_ids so the
  //          tag matches the per-BP resolution of r2c.txt.gz's
  //          split_bps / disc_bps columns and bps.txt.gz's col 52
  //          bp_id. `samtools view | grep bi:Z:<bp_id>` pulls the
  //          ALT-supporters for exactly that variant row.)
  //   bz:Z — cnames of contigs this read r2c'd to (superset; the
  //          contig-level grouping key. A read may r2c to a contig
  //          yet not support any of its BPs.)
  //
  // A read can appear in both maps at the same time (every
  // ALT-supporter has an r2c alignment to its contig). The two
  // tags use different identifier namespaces now: bp_id for bi:Z,
  // cname for bz:Z. Join back to bps.txt.gz via col 30 (cname) or
  // col 52 (bp_id) as appropriate.
  auto stamp_tag = [&](auto& rec, const char* tag,
                       const std::unordered_map<std::string,std::string>& m,
                       const std::string& key) {
    auto it = m.find(key);
    if (it == m.end() || it->second.empty()) return;
    std::string cur;
    rec.GetZTag(tag, cur);
    const std::string& to_add = it->second;
    if (cur.empty()) {
      rec.AddZTag(tag, to_add);
      return;
    }
    // boundary-aware merge/dedupe
    std::string merged = cur;
    size_t s = 0;
    while (s <= to_add.size()) {
      size_t e = to_add.find(',', s);
      if (e == std::string::npos) e = to_add.size();
      std::string tok = to_add.substr(s, e - s);
      if (!tok.empty()) {
        bool present = false;
        size_t pos = 0;
        while ((pos = merged.find(tok, pos)) != std::string::npos) {
          const bool left_ok  = (pos == 0) || merged[pos-1] == ',';
          const bool right_ok = (pos + tok.size() == merged.size()) ||
                                 merged[pos + tok.size()] == ',';
          if (left_ok && right_ok) { present = true; break; }
          pos += tok.size();
        }
        if (!present) merged += "," + tok;
      }
      if (e == to_add.size()) break;
      s = e + 1;
    }
    if (merged != cur) {
      rec.RemoveTag(tag);
      rec.AddZTag(tag, merged);
    }
  };
  auto stamp_bi = [&](auto& rec, const std::string& key) {
    stamp_tag(rec, "bi", unit.alt_bp_ids_by_name, key);
  };
  auto stamp_bz = [&](auto& rec, const std::string& key) {
    stamp_tag(rec, "bz", unit.all_cnames_by_name, key);
  };

  // SvABA2.0 v4: per-thread r2c.db write path.
  //
  // Runs FIRST, before the per-thread BAM blocks below: those rename each
  // discordant read to its unique name (SetQname(UniqueName())), and
  // AlignedContig::writeToR2cDb builds UniqueName() again. Written after the
  // rename, such a read got a doubled prefix as read_id, matched none of the
  // support lists, and was stored with support = none and empty
  // split_bps / disc_bps.
  //
  // Happens BEFORE writeMutex_ is acquired because unit.r2c_db_ is a
  // thread-local SQLite handle (not shared across threads) — no
  // coordination needed, and keeping the inserts out from under the
  // shared mutex lets all N threads insert in parallel into their own
  // .db files. Mirrors the per-thread BAM writes below, which also run
  // outside the lock.
  //
  // Two gates: (1) opts.dump_alignments must be on; (2) unit.r2c_db_
  // must actually be allocated. The second gate covers the
  // build-without-sqlite case — SvabaThreadUnit's ctor checks
  // R2CDatabase::available() before allocating, so the unique_ptr stays
  // null and we silently skip r2c.db writes. (The user already got a
  // one-line startup warning when --dump-reads was parsed.)
  if (opts.dump_alignments && unit.r2c_db_) {
    bool wrote_any = false;
    for (const auto& alc : unit.master_alc) {
      // --r2c-min-somlod gate: keep r2c.db small by writing only contigs whose
      // max breakpoint somlod (LO_s) is strictly above the threshold. Default
      // -1e9 => everything passes (LO_s defaults to 0). `--r2c-min-somlod 0`
      // keeps only somlod>0 (~somatic) events.
      if (alc.hasVariant() && alc.maxSomlod() > opts.r2cMinSomlod) {
        // writeToR2cDb binds values directly into prepared statements
        // on the per-thread R2CDatabase — no string formatting, no
        // intermediate gzip buffer.
        alc.writeToR2cDb(*unit.r2c_db_, bam_header_);
        wrote_any = true;
      }
    }
    // Commit this batch. One transaction for the whole run kept every row in
    // the write-ahead log until the last second: the log grew without bound
    // (85 GB per thread on a 7-BAM genome), the run ended with hours of
    // commit + checkpoint, and a killed run left an empty database.
    if (wrote_any)
      unit.r2c_db_->commit_and_begin();
  }

  // write the weird reads
  if (sc.opts.dump_weird_reads) {

    auto it = unit.writers.find("w");
    if (it == unit.writers.end()) {
      std::cerr << " BAM writer for weird reads not found" << std::endl;
      exit(EXIT_FAILURE);
    }

    for (const auto& r : unit.all_weird_reads) {

      // stamp bi:Z / bz:Z BEFORE SetQname, while UniqueName is still
      // the map key we indexed under
      stamp_bi(*r, r->UniqueName());
      stamp_bz(*r, r->UniqueName());

      // switch out the qname so it indicates also which BAM it was from
      r->SetQname(r->UniqueName());

      r->RemoveTag("RG");
      r->RemoveTag("PG");
      if (!it->second->WriteRecord(*r))
	throw std::runtime_error("failed writing a record to the per-thread weird BAM (disk full?)");
    }
  }

  // write the discordant reads
  if (sc.opts.dump_discordant_reads) {
    auto it = unit.writers.find("d");
    if (it == unit.writers.end()) {
      std::cerr << " BAM writer for discordant reads not found" << std::endl;
    }

    for (const auto& r : unit.all_weird_reads) {
      if (r->dd > 0) {

	// stamp bi:Z / bz:Z before qname mangling
	stamp_bi(*r, r->UniqueName());
	stamp_bz(*r, r->UniqueName());

	// switch out the qname so it indicates also which BAM it was from
	r->SetQname(r->UniqueName());

	// write it
	r->RemoveTag("RG");
	r->RemoveTag("PG");
	if (!it->second->WriteRecord(*r))
	  throw std::runtime_error("failed writing a record to the per-thread discordant BAM (disk full?)");
      }
    }

  }

  // write the corrected reads
  if (sc.opts.dump_corrected_reads) {
    auto it = unit.writers.find("c");
    if (it == unit.writers.end()) {
      std::cerr << " read found with prefix " << " c " <<
	" that is not in the weird read writers\n";
      exit(EXIT_FAILURE);
    }

    for (const auto& r : unit.all_corrected_reads) {
      // corrected records are bwa-aligned BamRecords whose Qname was
      // set to the original svabaRead UniqueName at alignSequence()
      // time. That's the key both maps are indexed by.
      stamp_bi(*r, r->Qname());
      stamp_bz(*r, r->Qname());

      r->RemoveTag("RG");
      r->RemoveTag("PG");
      if (!it->second->WriteRecord(*r))
	throw std::runtime_error("failed writing a record to the per-thread corrected BAM (disk full?)");
    }
  }

  lock_guard<mutex> guard(writeMutex_); // lock the shared writers

  sc.total_regions_done += unit.processed_since_memory_dump;
  unit.processed_since_memory_dump = 0;

  // discordant clusters
  // hardcoding "false" for readtracking for simplicity.
  // Emit EVERY cluster (not just valid() ones) so any cluster whose id lands
  // in the bps.txt contig column can always be found here for debugging; the
  // geometric-validity flag is now the trailing `valid` column.
  // Every window's clusters are written (duplicates by id included); the
  // set written no longer depends on which windows shared a thread batch.
  // `svaba postprocess` sorts the file and keeps one row per id.
  for (const auto& dc : unit.m_disc)
    os_discordant_ << dc.toFileString(bam_header_, false) << "\n";

  // write contig alignments to BAM
  for (auto& i : unit.master_contigs) {
    if (!b_contig_writer_.WriteRecord(*i))
      throw std::runtime_error("failed writing to " + analysis_id_ + ".contigs.bam (disk full?)");
  }

  // breakpoints
  for (auto& bp : unit.m_bps) {
    
    if ( bp->hasMinimal() )
      //	 && (bp.confidence != "NOLOCAL" || bp.complex_local) )
      {
	os_allbps_ << bp->toFileString(sc.header) << "\n";
      }
  }
  
  // discordant reads
  //std::cerr << " DC " << unit.all_discordant_reads.size() << std::endl;    
  // if (opts.dump_discordant_reads) {
  //   for (const auto& r : unit.all_discordant_reads) {
  //     bool ok = b_discordant_read_writer_.WriteRecord(*r);
  //     assert(ok);
  //   }
  // }

  // weird reads
  // if (opts.dump_weird_reads) {
  //   for (const auto& r : unit.all_weird_reads) {
  //     bool ok = b_weird_read_writer_.WriteRecord(*r);
  //     assert(ok);
  //   }
  // }

  // // corrected reads
  // if (opts.dump_corrected_reads) {
  //   for (const auto& r : unit.all_corrected_reads) {
  //     bool ok = b_corrected_read_writer_.WriteRecord(*r);
  //     assert(ok);
  //   }
  // }

  // runtime
  os_runtime_ << unit.ss.str();

  // a text stream that has gone bad stays bad: stop here, not at the end
  if (!os_allbps_)
    throw std::runtime_error("failed writing to " + analysis_id_ + ".bps.txt.gz (disk full?)");
  if (!os_discordant_)
    throw std::runtime_error("failed writing to " + analysis_id_ + ".discordant.txt.gz (disk full?)");
  if (!os_runtime_)
    throw std::runtime_error("failed writing to " + analysis_id_ + ".runtime.txt (disk full?)");
}

bool SvabaOutputWriter::close(std::string& failed) {

  failed.clear();
  auto bad = [&failed](const std::string& name) {
    if (!failed.empty()) failed += ", ";
    failed += name;
  };

  // SvABA2.0: alignments.txt.gz is gone entirely; r2c.db is per-thread
  // (closed in svabaThreadUnit's destructor). Nothing to close here for
  // those outputs.
  //
  // Most of a gzip stream is still in zlib's buffer until close, so a full
  // disk often shows up only here: gzstream sets badbit when gzclose fails.
  os_allbps_.close();
  if (!os_allbps_)
    bad(analysis_id_ + ".bps.txt.gz");
  os_discordant_.close();
  if (!os_discordant_)
    bad(analysis_id_ + ".discordant.txt.gz");
  os_runtime_.close();
  if (!os_runtime_)
    bad(analysis_id_ + ".runtime.txt");

  if (!b_contig_writer_.Close())
    bad(analysis_id_ + ".contigs.bam");

  return failed.empty();
}
