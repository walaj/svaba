#include "SvabaThreadUnit.h"
#include "SvabaOutputWriter.h"

#include <stdexcept>
#include <string>

#if defined(__GLIBC__)
  #include <malloc.h>
#endif

#if defined(__GLIBC__) && !defined(SVABA_USE_JEMALLOC)
#include <dlfcn.h>
// True when glibc's malloc is the allocator in use. A binary built without
// SVABA_USE_JEMALLOC can still be run with jemalloc via LD_PRELOAD (the cloud
// workers do); calling glibc's malloc_trim() from every worker thread then
// drives glibc's arena code although no memory comes from it, and runs ended
// with "Fatal glibc error: malloc assertion failure in
// __malloc_arena_thread_freeres" at thread exit (2 of 128 shards, then 3 of 3
// tries on a short chrY shard). jemalloc exports mallctl; glibc does not.
static bool glibcMallocInUse() {
  static const bool glibc = (dlsym(RTLD_DEFAULT, "mallctl") == nullptr);
  return glibc;
}
#endif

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

svabaThreadUnit::svabaThreadUnit(SvabaSharedConfig& sc_,
				 int thread) : sc(sc_), threadId(thread) {
  
  // load the samtools faidx
  ref_genome = std::make_unique<SeqLib::RefGenome>();
  ref_genome->LoadIndex(sc.opts.refGenome);
  
  // set the *shared* memory BWAIndex
  bwa_aligner = std::make_shared<SeqLib::BWAAligner>(sc.bwa_idx);

  // contig-to-genome scoring (--bw-*). The setters were dropped in the 2.x
  // refactor, so the options were parsed and logged but never applied.
  // SetAScore multiplies every other penalty by the match score, so it goes
  // first and the explicit values after it are absolute (as in bwa mem -A).
  {
    const SvabaOptions& o = sc.opts;
    if (o.bwaMatchScore != 1)
      bwa_aligner->SetAScore(o.bwaMatchScore);
    bwa_aligner->SetGapOpen(o.bwaGapOpen);
    bwa_aligner->SetGapExtension(o.bwaGapExt);
    bwa_aligner->SetMismatchPenalty(o.bwaMismatch);   // also refills the score matrix
    bwa_aligner->SetZDropoff(o.bwaZdrop);
    bwa_aligner->SetBandwidth(o.bwaBandwidth);
    bwa_aligner->SetReseedTrigger(o.bwaReseedTrigger);
    bwa_aligner->Set3primeClippingPenalty(o.bwaClip3);
    bwa_aligner->Set5primeClippingPenalty(o.bwaClip5);
  }
  //bwa_aligner->allocBuffer(4096); // longest contig

  // load the .bai files for each bam and set parameters
  for(const auto& [pref, path] : sc.opts.bams)  {
    
    // instantiate a new BAM walker
    auto [it, inserted] = walkers.try_emplace(pref, std::make_shared<svabaBamWalker>(sc));
    if (!it->second->Open(path))
      throw std::runtime_error("cannot open BAM " + path + " (" + pref + ")");
    it->second->SetPrefix(pref);
  }

  // make the header in case dumping reads for debugging
  auto hdr_unsorted = make_header_with_hd(sc.header, "unsorted");
  
  // setup the weird read writers
  if (sc.opts.dump_weird_reads) {
    
    // instantiate a new BAM writer
    std::string bamname =sc.opts.analysisId +
      ".thread" + std::to_string(threadId) + ".weird.bam";
    
    auto [it, inserted] = writers.try_emplace("w", std::make_shared<SeqLib::BamWriter>(SeqLib::BAM));
    it->second->SetHeader(hdr_unsorted);
    if (!it->second->Open(bamname)) {
      std::cerr << "ERROR: could not open weird read writer for thread " <<
	threadId << " at path " << bamname << "/n";
      exit(EXIT_FAILURE);
    }
    it->second->WriteHeader();
  }
  
  // setup the corrected read writers
  if (sc.opts.dump_corrected_reads) {
    
    // instantiate a new BAM writer
    std::string bamname =sc.opts.analysisId +
      ".thread" + std::to_string(threadId) + ".corrected.bam";
    
    auto [it, inserted] = writers.try_emplace("c", std::make_shared<SeqLib::BamWriter>(SeqLib::BAM));
    it->second->SetHeader(hdr_unsorted);
    if (!it->second->Open(bamname)) {
      std::cerr << "ERROR: could not open corrected read writer for thread " <<
	threadId << " at path " << bamname << "/n";
      exit(EXIT_FAILURE);
    }
    it->second->WriteHeader();    
  }

  // setup the discordant read writers
  if (sc.opts.dump_discordant_reads) {

    // instantiate a new BAM writer
    std::string bamname =sc.opts.analysisId +
      ".thread" + std::to_string(threadId) + ".discordant.bam";

    auto [it, inserted] = writers.try_emplace("d", std::make_shared<SeqLib::BamWriter>(SeqLib::BAM));
    it->second->SetHeader(hdr_unsorted);
    if (!it->second->Open(bamname)) {
      std::cerr << "ERROR: could not open discordant read writer for thread " <<
	threadId << " at path " << bamname << "/n";
      exit(EXIT_FAILURE);
    }
    it->second->WriteHeader();
  }

  // SvABA2.0 v4: setup the per-thread r2c SQLite database. Same pattern
  // as the per-thread BAM writers — each thread owns its own .db file,
  // no shared handle, no mutex; postprocess later merges them via
  // R2CDatabase::merge_from (ATTACH + INSERT).
  //
  // Gated on R2CDatabase::available() so the no-sqlite build path
  // (svaba compiled without -DSVABA_HAS_SQLITE3) skips the allocation
  // and the r2c.db file isn't produced. SvabaOptions emits a single
  // startup warning in that case, so users know up front. Other
  // --dump-reads outputs (corrected.bam / weird.bam / discordant.bam)
  // are unaffected — they go through the BamWriter paths above.
  if (sc.opts.dump_alignments && R2CDatabase::available()) {
    const std::string r2cname = sc.opts.analysisId +
      ".thread" + std::to_string(threadId) + ".r2c.db";
    r2c_db_ = std::make_unique<R2CDatabase>(r2cname);
  }
}

void svabaThreadUnit::clear() {
  
  master_alc.clear();
  master_contigs.clear();
  
  m_bps.clear();
  m_disc.clear();
  //m_bamreads_count = 0;
  // m_disc_reads     = 0;
  //badd.clear();

  all_weird_reads.clear();
  all_corrected_reads.clear();

  // SvABA2.0: drop the bi:Z / bz:Z lookup tables so the next window
  // doesn't stamp tags derived from the previous window onto reads.
  // (bi now stores bp_ids, bz still stores cnames — see
  // SvabaThreadUnit.h for the rationale.)
  alt_bp_ids_by_name.clear();
  all_cnames_by_name.clear();
  
  ss.str("");       // Clear the string content
  ss.clear();
  
#if defined(__GLIBC__) && !defined(SVABA_USE_JEMALLOC)
  // glibc-only RSS reclaim: ptmalloc caches freed chunks in its arenas
  // instead of returning pages to the OS, so after a per-region flush we
  // trim to keep resident memory tracking live memory (matters on
  // memory-capped nodes / 10X coverage / centromeres). Skipped under
  // jemalloc (SVABA_USE_JEMALLOC): malloc_trim is a glibc symbol that
  // can't trim jemalloc-held memory and only drags glibc's arena
  // machinery into every flush. jemalloc reclaims via its own
  // dirty_decay_ms / background_thread instead.
  if (glibcMallocInUse())
    malloc_trim(0);
#endif
}

void svabaThreadUnit::flush() {
  
  if (MemoryLimit(THREAD_READ_LIMIT, THREAD_CONTIG_LIMIT)) {
    sc.writer.writeUnit(*this, sc); // mutex and flush are inside this call
    clear();
  }
  
  // clear out the reads and reset the walkers
  for (auto& [_, walker] : walkers) {
    walker->clear();
  }
#if defined(__GLIBC__) && !defined(SVABA_USE_JEMALLOC)
  // glibc-only RSS reclaim: ptmalloc caches freed chunks in its arenas
  // instead of returning pages to the OS, so after a per-region flush we
  // trim to keep resident memory tracking live memory (matters on
  // memory-capped nodes / 10X coverage / centromeres). Skipped under
  // jemalloc (SVABA_USE_JEMALLOC): malloc_trim is a glibc symbol that
  // can't trim jemalloc-held memory and only drags glibc's arena
  // machinery into every flush. jemalloc reclaims via its own
  // dirty_decay_ms / background_thread instead.
  if (glibcMallocInUse())
    malloc_trim(0);
#endif
}

bool svabaThreadUnit::MemoryLimit(size_t readLimit, size_t contLimit) const {
  
  size_t stored_reads = all_weird_reads.size() +
    all_corrected_reads.size();

  bool mem_exceeded = stored_reads > readLimit ||
                      master_contigs.size()   > contLimit;
  
  if (mem_exceeded) {
    sc.logger.log(sc.opts.verbose > 1, false, "...writing files on thread ",
		  threadId, " with limit hit of ",
		  stored_reads, " reads and ", master_contigs.size(),
		  " contigs=========================================================");
    
    size_t all_walker_reads = 0;
    for (const auto& [_, walker] : walkers) {
      all_walker_reads += walker->reads.size();
    }    
    
    // more memory mapping
    /*    sc.logger.log(true, true, " bad regions: ", badd.size(),
	  " master_alc.size() ", master_alc.size(),
	  " m_disc.size() ", m_disc.size(),
	  " walkers.reads.size() ", all_walker_reads);
    */
  } 
  
  return mem_exceeded;
}

svabaThreadUnit::~svabaThreadUnit() {

  // A destructor must not throw (this one also runs while a worker's
  // exception unwinds), so a failed close is recorded with sc.fail() and
  // `svaba run` exits non-zero.
  auto closeWriter = [this](const char* key, const char* what) {
    auto it = writers.find(key);
    if (it == writers.end() || !it->second)
      return;
    if (!it->second->Close())
      sc.fail(std::string("could not finish writing ") + sc.opts.analysisId +
	      ".thread" + std::to_string(threadId) + "." + what + ".bam");
  };

  if (sc.opts.dump_weird_reads)
    closeWriter("w", "weird");
  if (sc.opts.dump_corrected_reads)
    closeWriter("c", "corrected");
  if (sc.opts.dump_discordant_reads)
    closeWriter("d", "discordant");

  // SvABA2.0 v4: commit + close the per-thread r2c SQLite database if
  // it was opened. The unique_ptr is null when dump_alignments was off.
  // Rows are committed after every writeUnit() batch, so this commit only
  // ends the last (empty) transaction; close() then lets SQLite fold what
  // is left of the write-ahead log into the .db file.
  if (r2c_db_) {
    try {
      r2c_db_->commit();
      r2c_db_->close();
    } catch (const std::exception& e) {
      sc.fail(std::string("could not finish writing ") + sc.opts.analysisId +
	      ".thread" + std::to_string(threadId) + ".r2c.db: " + e.what());
    } catch (...) {
      sc.fail(std::string("could not finish writing ") + sc.opts.analysisId +
	      ".thread" + std::to_string(threadId) + ".r2c.db");
    }
  }

}
