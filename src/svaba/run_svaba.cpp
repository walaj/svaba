//run_svaba.cpp

#include <thread>
#include <mutex>
#include "threadpool.h"
#include <memory>

#include <algorithm>
#include <getopt.h>
#include <iostream>
#include <sstream>
#include <unordered_map>
#include <map>
#include <vector>
#include <cassert>
#include <zlib.h>   // labeled --annotation BED parsing (plain + gz)
#include <cctype>
#include <filesystem>
#include <stdexcept>
#include <system_error>
#include <htslib/hts.h>
#include <htslib/sam.h>

#include "SeqLib/GenomicRegion.h"
#include "SeqLib/UnalignedSequence.h"
#include "SeqLib/ReadFilter.h"
#include "SeqLib/BamHeader.h"
#include "SeqLib/BWAAligner.h"
#include "ContigAlignmentScore.h"
#include "SeqLib/ReadFilter.h"

#include "SvabaRegionProcessor.h"
#include "SvabaLogger.h"
#include "KmerFilter.h"
#include "vcf.h"
#include "DBSnpFilter.h"
#include "SvabaUtils.h"
#include "MobileElement.h"
#include "SeqLib/BFC.h"

#include "SvabaFileLoader.h"
#include "SvabaOutputWriter.h"
#include "R2CDatabase.h"
#include "JabbaCoverage.h"
#include "JabbaHets.h"
#include "SvabaAssemblerEngine.h"
#include "SvabaAssemblerConfig.h"
#include "SeqLib/BamReader.h"
#include <unordered_set>

// --contigs-from: load the contig alignment records of an earlier run for the
// windows this run will process. A contig is named <window prefix>_<N>C, and
// the window prefix is what SvabaRegionProcessor::process builds from its
// region (svaba::contigWindowPrefix), so records are keyed by it.
static void loadContigStore(SvabaSharedConfig& sc, const SeqLib::GRC& regions) {
  const std::string& path = sc.opts.contigsFrom;
  SeqLib::BamReader r;
  if (!r.Open(path)) {
    std::cerr << "ERROR: --contigs-from: cannot open " << path << std::endl;
    exit(EXIT_FAILURE);
  }
  // the records carry chromosome ids, so the sequence table must be the same
  const SeqLib::BamHeader& h = r.Header();
  bool same = h.NumSequences() == sc.header.NumSequences();
  for (int i = 0; same && i < h.NumSequences(); ++i)
    same = h.IDtoName(i) == sc.header.IDtoName(i) &&
           h.GetSequenceLength(i) == sc.header.GetSequenceLength(i);
  if (!same) {
    std::cerr << "ERROR: --contigs-from: " << path << " was made with a different "
              << "reference (sequence names/lengths differ from -G)" << std::endl;
    exit(EXIT_FAILURE);
  }
  r.SetThreads(std::max(1, sc.opts.numThreads));
  std::unordered_set<std::string> want;
  for (const auto& g : regions)
    want.insert(svaba::contigWindowPrefix(g, sc.header));
  auto store = std::make_shared<std::unordered_map<std::string, SeqLib::BamRecordPtrVector>>();
  size_t n = 0, kept = 0;
  while (auto opt = r.Next()) {
    ++n;
    const std::string qn = opt->Qname();
    const size_t k = qn.rfind('_');
    if (k == std::string::npos)
      continue;
    const std::string prefix = qn.substr(0, k);
    if (!want.count(prefix))
      continue;
    (*store)[prefix].push_back(std::make_shared<SeqLib::BamRecord>(std::move(*opt)));
    ++kept;
  }
  sc.logger.log(true, true, "...--contigs-from: loaded ", SeqLib::AddCommas(kept),
                " of ", SeqLib::AddCommas(n), " contig alignment records for ",
                SeqLib::AddCommas(store->size()), " of ", SeqLib::AddCommas(want.size()),
                " windows from ", path, " (assembly and contig alignment are skipped)");
  sc.contig_store = store;
}

using SeqLib::BWAIndex;
using SeqLib::BWAAligner;
using SeqLib::BamHeader;
using SeqLib::Filter::ReadFilterCollection;
using SeqLib::GenomicRegion;
using SeqLib::GRC;
using SeqLib::BWAIndexPtr;

using std::string;
using std::cerr;
using std::endl;
using std::make_shared;

// 1 is normal logging
// 2 is heavy
constexpr inline int log_level = 1;

// forward declaration, need non-static and not in
// anonymous namespace to keep external linkage.
// Returns the process exit status (EXIT_SUCCESS / EXIT_FAILURE).
int   runsvaba       (int argc, char** argv);

// Every -t / -n BAM must open and have an index: svaba reads by region, in
// learning and in every window. Without this check a missing .bai went
// unnoticed (learning reported 0 reads) until the first worker aborted, after
// the BWA index had been loaded and the outputs truncated.
static void checkBamsIndexed(const SvabaOptions& opts) {
  for (const auto& [pref, path] : opts.bams) {
    htsFile* fp = hts_open(path.c_str(), "r");
    if (!fp)
      throw std::runtime_error("cannot open BAM/CRAM " + path + " (" + pref + ")");
    hts_idx_t* idx = sam_index_load(fp, path.c_str());
    hts_close(fp);
    if (!idx)
      throw std::runtime_error("no index found for " + path + " (" + pref +
			       "); svaba needs one, make it with `samtools index`");
    hts_idx_destroy(idx);
  }
}

// Per-thread --dump-reads files left by an earlier run with this analysis
// id: ID.thread<N>.r2c.db (+ -wal / -shm) and ID.thread<N>.<kind>.bam. The
// BAM writers truncate their own file, but SQLite appends to a database that
// is already there (a rerun then aborted on a duplicate contig name, or
// quietly kept the old rows), and files of threads this run does not start
// (an earlier run with more threads) stayed behind for `svaba postprocess`
// to merge into this run's outputs. An ID.r2c.db that is a half-finished
// postprocess merge of those files goes too: it can never be completed.
static void removeStaleThreadFiles(const SvabaOptions& opts, SvabaLogger& logger) {
  namespace fs = std::filesystem;
  const fs::path idp(opts.analysisId);
  const fs::path dir = idp.has_parent_path() ? idp.parent_path() : fs::path(".");
  const std::string stem = idp.filename().string() + ".thread";
  static const char* const kSuffix[] = {
    ".r2c.db", ".r2c.db-wal", ".r2c.db-shm",
    ".discordant.bam", ".corrected.bam", ".weird.bam"
  };

  std::vector<fs::path> stale;
  std::error_code ec;
  for (fs::directory_iterator it(dir, ec), end; !ec && it != end; it.increment(ec)) {
    const std::string name = it->path().filename().string();
    if (name.compare(0, stem.size(), stem) != 0)
      continue;
    size_t k = stem.size();
    while (k < name.size() && std::isdigit(static_cast<unsigned char>(name[k])))
      ++k;
    if (k == stem.size())   // no thread number
      continue;
    const std::string rest = name.substr(k);
    for (const char* sfx : kSuffix)
      if (rest == sfx) {
	stale.push_back(it->path());
	break;
      }
  }
  size_t removed = 0;
  for (const auto& f : stale) {
    std::error_code rec;
    if (fs::remove(f, rec))
      ++removed;
    else
      logger.log(true, true, "WARNING: could not remove stale per-thread file ", f.string());
  }
  if (removed)
    logger.log(true, true, "...removed ", removed, " per-thread --dump-reads file(s) left by "
	       "an earlier run with analysis id ", opts.analysisId);

  const std::string merged = opts.analysisId + ".r2c.db";
  std::error_code mec;
  if (fs::exists(merged, mec) && R2CDatabase::merge_in_progress(merged)) {
    for (const char* sfx : {"", "-wal", "-shm"}) {
      std::error_code rec;
      fs::remove(merged + sfx, rec);
    }
    logger.log(true, true, "...removed ", merged, ": an unfinished postprocess merge "
	       "of an earlier run with this analysis id");
  }
}

struct SvabaBatchWorkItem {
  // batch of region + unique region ID pairs
  std::vector<std::pair<SeqLib::GenomicRegion,int>> items;
  SvabaRegionProcessor& processor;

  // constructor takes a reference to the shared processor
  SvabaBatchWorkItem(const std::vector<std::pair<SeqLib::GenomicRegion,int>>& items_,
                     SvabaRegionProcessor& proc)
    : items(items_), processor(proc) {}

  // call operator matching SvabaWorkItem signature
  bool operator()(svabaThreadUnit& unit, size_t threadId) const {
    for (auto& [region, id] : items) {
      // name the region in whatever goes wrong inside it (the pool's worker
      // loop catches this and ends the run with a non-zero exit)
      try {
	processor.process(region, unit, threadId);
      } catch (const std::exception& e) {
	throw std::runtime_error("region " + region.ToString(unit.sc.header) + ": " + e.what());
      } catch (...) {
	throw std::runtime_error("region " + region.ToString(unit.sc.header) + ": unknown exception");
      }
    }
    return true;
  }
};

// Modified sendThreads() to submit batches of regions instead of one-by-one jobs
void sendThreads(const SeqLib::GRC& regionsToRun,
                 SvabaSharedConfig& sc) {
  
  // shared processor instance
  SvabaRegionProcessor proc(sc);

  // thread pool now handles SvabaBatchWorkItem jobs
  ThreadPool<SvabaBatchWorkItem> pool(sc);
  
  size_t batch_size = 1; 
  if (sc.opts.numThreads > 0) {
    size_t per_thread = sc.total_regions_to_process / sc.opts.numThreads;
    if (per_thread < batch_size) {
      batch_size = std::max<size_t>(1, per_thread); // prevent batch_size = 0
    }
  }
  
  std::vector<std::pair<SeqLib::GenomicRegion,int>> batch;
  batch.reserve(batch_size);

  int count = 0;
  for (auto& region : regionsToRun) {
    batch.emplace_back(region, ++count);
    if (batch.size() == batch_size) {
      pool.submit(std::make_unique<SvabaBatchWorkItem>(batch, proc));
      batch.clear();
    }
  }
  // submit any leftover regions as one final batch
  if (!batch.empty()) {
    pool.submit(std::make_unique<SvabaBatchWorkItem>(batch, proc));
  }

  pool.shutdown();
}
  
void makeVCFs(SvabaSharedConfig& sc) {

//   // make the VCF file
   string file = sc.opts.analysisId + ".bps.txt.gz";  
   sc.logger.log(true, true, "...loading the bps file ", file," for conversion to VCF");

//   // make the header
   VCFHeader header;
   header.filedate = svabaUtils::fileDateString();
   header.source = sc.args;
   header.reference = sc.opts.refGenome;
  
   for (int i = 0; i < sc.header.NumSequences(); ++i)
     header.addContigField(sc.header.IDtoName(i),sc.header.GetSequenceLength(i));

   for (auto& b : sc.opts.bams) {
     string fname = b.second; //bpf.filename();
     header.addSampleField(fname);
     header.colnames += "\t" + fname; 
   }

   // check if it has a matched control. If so, output "somatic / germline" vcfs
   bool case_control_run = false;
   for (auto& b : sc.opts.bams)
     if (b.first.at(0) == 'n')
       case_control_run = true;

   // primary VCFs
   sc.logger.log(true, true, "...making the primary VCFs (unfiltered and filtered) from file ",file);
   VCFFile snowvcf(file, sc.opts.analysisId, sc, header, false, sc.opts.verbose > 0);
  
   string basename = sc.opts.analysisId + ".svaba.unfiltered.";
   snowvcf.include_nonpass = true;
   sc.logger.log(true, true, "...writing unfiltered VCFs");
   snowvcf.writeIndels(basename, false, !case_control_run, sc.header);
   snowvcf.writeSVs(basename, false,    !case_control_run, sc.header);
  
   sc.logger.log(true, true, "...writing filtered VCFs");
   basename = sc.opts.analysisId + ".svaba.";
   snowvcf.include_nonpass = false;
   snowvcf.writeIndels(basename, false, !case_control_run, sc.header);
   snowvcf.writeSVs(basename, false,    !case_control_run, sc.header);

}

static int runSvabaImpl(int argc, char** argv) {

  // parse command line
  SvabaOptions opts;
  try {
    opts = SvabaOptions::parse(argc, argv);
    if (opts.help) {
      SvabaOptions::printUsage();
      return EXIT_SUCCESS;
    }
    // contig-to-genome alignment scoring (--bw-*): check here so a bad value
    // is a clear message at startup, not an exception in a worker thread
    if (opts.bwaMatchScore < 1)
      throw std::invalid_argument("--bw-ms (match score) must be >= 1");
    if (opts.bwaMismatch < 0 || opts.bwaGapOpen < 0 || opts.bwaGapExt < 0 ||
        opts.bwaZdrop < 0 || opts.bwaBandwidth < 0 || opts.bwaClip3 < 0 ||
        opts.bwaClip5 < 0 || opts.bwaReseedTrigger < 0)
      throw std::invalid_argument("--bw-* alignment parameters must be >= 0");
    svaba::g_contig_match_score = opts.bwaMatchScore;
  }
  catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << "\n";
    return EXIT_FAILURE;
  }

  // before anything is loaded or written: the input BAMs open and are indexed
  // (throws; runsvaba() prints the message and returns a failure status)
  checkBamsIndexed(opts);

  // instantiate logger, options, writer here.
  // its just easier then to store refernce in SvabaSharedConfig
  // to avoid header dependencies
  SvabaLogger logger;
  logger.init(opts.analysisId + ".log");
  //logger.welcome(opts); // initial message

  // open the reference genome
  logger.log(true, true, "...loading the reference sequence for BWA");  
  BWAIndexPtr bwa_idx = make_shared<SeqLib::BWAIndex>();
  bwa_idx->LoadIndex(opts.refGenome);
  
  // get the dictionary from reference
  BamHeader bwa_header = bwa_idx->HeaderFromIndex();
  
  // The writer is only constructed here. Its outputs are opened (created or
  // truncated) by writer.init() further down, right before the workers
  // start: after the startup checks and after the --learn-only return, so
  // neither a failed check nor a learn-only call that reuses an analysis id
  // wipes the bps / discordant / runtime / contigs files of a finished run.
  SvabaOutputWriter writer(logger, opts);

  // shared information to be passed around thread units
  SvabaSharedConfig sc(logger, opts, writer);
  sc.bwa_idx = bwa_idx;
  sc.header = bwa_header;
  
  // start the timer
  clock_gettime(CLOCK_MONOTONIC, &sc.start);

  // report which local-assembly engine was compiled in
  std::cerr << "...local-assembly engine: " << svaba::kAssemblerName
#if SVABA_ASSEMBLER_FERMI
            << " (FERMI assembly enabled)"
#else
            << " (SGA assembly enabled)"
#endif
            << std::endl;

  // every input BAM must match the reference header (see checkHeaderCompatibility)
  if (opts.overrideRefCheck)
    logger.log(true, true, "WARNING: --override-ref-check set; skipping BAM vs reference header check");
  else
    svabaUtils::checkHeaderCompatibility(opts.bams, bwa_header, logger);

  // open the main bam for its @PG lines
  SeqLib::BamReader first_tumor_bam_reader;  
  if (!first_tumor_bam_reader.Open(opts.main_bam)) {
    cerr << "ERROR: Cannot open main bam file: " << opts.main_bam << endl;
    exit(EXIT_FAILURE);
  }
  SeqLib::BamHeader first_header = first_tumor_bam_reader.Header();

  // Check input BAM @PG tags for BWA. When --always-realign-corrected is
  // NOT set, svaba reuses the input BAM's native CIGAR/NM for unchanged
  // reads in the r2c-vs-native gate. That comparison is only valid if the
  // input was aligned with BWA (same scoring model as svaba's internal
  // aligner). If the PG chain doesn't mention "bwa", warn loudly.
  if (!opts.alwaysRealignCorrected) {
    std::string hdr_text = first_header.AsString();
    // case-insensitive search: look for "bwa" anywhere in @PG lines
    bool found_bwa = false;
    std::istringstream hdr_stream(hdr_text);
    std::string line;
    while (std::getline(hdr_stream, line)) {
      if (line.substr(0, 3) != "@PG") continue;
      // case-insensitive: lowercase the line for matching
      std::string lower_line = line;
      std::transform(lower_line.begin(), lower_line.end(),
                     lower_line.begin(), ::tolower);
      if (lower_line.find("bwa") != std::string::npos) {
        found_bwa = true;
        break;
      }
    }
    if (!found_bwa) {
      logger.log(true, true,
        "");
      logger.log(true, true,
        "************************************************************");
      logger.log(true, true,
        "* WARNING: No BWA @PG tag found in input BAM header.      *");
      logger.log(true, true,
        "* svaba reuses the input BAM's CIGAR/NM for reads that    *");
      logger.log(true, true,
        "* BFC did not modify. This is only valid when the input   *");
      logger.log(true, true,
        "* was aligned with BWA-MEM (same scoring model as svaba's *");
      logger.log(true, true,
        "* internal aligner).                                      *");
      logger.log(true, true,
        "*                                                         *");
      logger.log(true, true,
        "* If this BAM was NOT aligned with BWA, re-run with:      *");
      logger.log(true, true,
        "*   --always-realign-corrected                            *");
      logger.log(true, true,
        "* to force re-alignment of every read to the reference.   *");
      logger.log(true, true,
        "************************************************************");
      logger.log(true, true,
        "");
    }
  }

  // open file loader
  SvabaFileLoader loader(sc); 
  
  // open the blacklist, load into sc.blacklist
  for (const auto& path : sc.opts.blacklistFile) {
    SeqLib::GRC this_blacklist;
    loader.loadBedRegions(path, this_blacklist);
    sc.blacklist.Concat(this_blacklist);
  }
  sc.blacklist.MergeOverlappingIntervals();
  sc.blacklist.CreateTreeMap();
  
  logger.log(true, true, "...loaded ", SeqLib::AddCommas(sc.blacklist.size()),
	     " blacklist regions across ", SeqLib::AddCommas(sc.opts.blacklistFile.size()),
	     " files");

  // open optional annotation track(s) (--annotation): labeled BED, parsed with
  // labels (col 4) preserved. Non-filtering — each breakend is overlap-tagged
  // into the bps `repeat_anno` column. NOT merged: per-interval labels are kept
  // (merging would fuse distinct families). zlib reads plain + gz transparently.
  for (const auto& path : sc.opts.annotationFile) {
    gzFile fp = gzopen(path.c_str(), "rb");
    if (!fp) {
      logger.log(true, true, "ERROR: cannot open --annotation file '", path, "'");
      throw std::runtime_error("cannot open annotation BED: " + path);
    }
    char buf[1 << 16];
    size_t n_added = 0;
    while (gzgets(fp, buf, sizeof(buf))) {
      std::string line(buf);
      if (line.empty() || line[0] == '#') continue;
      if (line.compare(0, 5, "track") == 0 || line.compare(0, 7, "browser") == 0)
        continue;
      std::vector<std::string> f;
      { std::stringstream ss(line); std::string t;
        while (std::getline(ss, t, '\t')) f.push_back(t); }
      if (f.size() < 3) continue;
      int cid = sc.header.Name2ID(f[0]);
      if (cid < 0) continue;                       // chrom not in this reference
      int start = 0, end = 0;
      try { start = std::stoi(f[1]); end = std::stoi(f[2]); } catch (...) { continue; }
      std::string label = (f.size() >= 4 && !f[3].empty()) ? f[3] : std::string("1");
      while (!label.empty() && (label.back() == '\n' || label.back() == '\r'))
        label.pop_back();
      // protect the bps colon-test and the b1|b2 separator
      for (char& c : label) if (c == ':' || c == '|' || c == '\t') c = '_';
      sc.annotation.add(AnnoRegion(cid, start, end, '*', label));
      ++n_added;
    }
    gzclose(fp);
    logger.log(true, true, "...loaded ", SeqLib::AddCommas(n_added),
               " annotation intervals from '", path, "'");
  }
  if (sc.annotation.size())
    sc.annotation.CreateTreeMap();

  // mobile-element consensus index (MEI recognition)
  if (!sc.opts.noMei) {
    auto mi = std::make_shared<svaba::MobileElementIndex>();
    if (sc.opts.meFasta.empty()) {
      mi->loadBuiltin();
    } else {
      std::string msg;
      if (!mi->loadFasta(sc.opts.meFasta, msg)) {
        logger.log(true, true, "ERROR: --me-fasta: ", msg);
        throw std::runtime_error("--me-fasta: " + msg);
      }
    }
    std::string names;
    for (size_t i = 0; i < mi->size(); ++i) names += (i ? "," : "") + mi->name(static_cast<int>(i));
    logger.log(true, true, "...mobile-element recognition: ", names,
               sc.opts.meFasta.empty() ? " (built in)" : " (from --me-fasta)");
    sc.me_index = mi;
  }

  // open the germline sv database
  loader.loadBedRegions(sc.opts.germlineSvFile, sc.germline_svs);
  
  // open the DBSnpFilter
  if (sc.opts.dbsnpVcf.length()) {
    sc.dbsnp_filter = std::make_shared<DBSnpFilter>(opts.dbsnpVcf, bwa_header, logger);
  }
  
  // needed for aligned contig
  for (auto& b : opts.bams)
    sc.prefixes.insert(b.first);

  // parse the region file, count number of jobs
  SeqLib::GRC regionsToRun;
  loader.countJobs(regionsToRun);

  // SvABA2.0: drop any queued region that is 100% covered by the blacklist.
  // svaba already filters reads by blacklist *inside* each region (see
  // SvabaRegionProcessor.cpp:74), so a chunk that sits entirely in a
  // blacklisted contig (e.g. the chrUn / *_decoy / *_alt contigs in the
  // nonstd_chr blacklist) would otherwise still get its full region
  // pipeline run — open the BAM walker, learn params, attempt local
  // assembly on a stream of reads that all get dropped — just to produce
  // zero callable bases. Net behavior is unchanged; this is pure
  // optimization of the queue.
  //
  // The blacklist has had MergeOverlappingIntervals() + CreateTreeMap()
  // called already (a few lines above), so FindOverlapWidth is an O(k log n)
  // tree walk over the blacklist intervals that touch each region. Runs
  // once, pre-queue, so it's off the critical path.
  if (!sc.blacklist.empty() && regionsToRun.size() > 0) {
    SeqLib::GRC kept;
    size_t dropped_n  = 0;
    size_t dropped_bp = 0;
    for (const auto& r : regionsToRun) {
      const int w = r.Width();
      if (w > 0 &&
          static_cast<int>(sc.blacklist.FindOverlapWidth(r, /*ignore_strand=*/true)) >= w) {
        ++dropped_n;
        dropped_bp += static_cast<size_t>(w);
        continue;
      }
      kept.add(r);
    }
    if (dropped_n > 0) {
      logger.log(true, true,
        "...pruned ", SeqLib::AddCommas(dropped_n), " of ",
        SeqLib::AddCommas(regionsToRun.size()),
        " queued regions (", SeqLib::AddCommas(dropped_bp),
        " bp) that were 100% covered by the blacklist");
      regionsToRun = std::move(kept);
      // No runtime.txt line will be emitted for a pruned region; the
      // accounting in sc.total_regions_to_process below reflects what
      // actually gets queued.
    }
  }

  if (!opts.contigsFrom.empty())
    loadContigStore(sc, regionsToRun);

  sc.total_regions_to_process = regionsToRun.size();
  if (sc.total_regions_to_process < opts.numThreads) {
    opts.numThreads = sc.total_regions_to_process;
  }

  // debug
  /*  regionsToRun.clear();
  for (int i = 0; i < 10; i++)
    regionsToRun.add(GenomicRegion(2,89000000,91500000));
  */
  
  // --- learn the insert-sizes (or load a cached --bam-params file) ---
  bool params_loaded = false;
  if (!opts.bamParamsFile.empty() && !opts.learnOnly) {
    params_loaded = loadBamParams(sc, opts.bamParamsFile);
    if (params_loaded)
      logger.log(true, true, "...loaded cached insert-size params from ",
                 opts.bamParamsFile, "; skipping the genome-wide insert-size sweep");
  }
  if (!params_loaded) {
    sc.bamStats.clear();   // drop any partial load before a fresh learn
    logger.log(true, true,"...learning insert size distribution across all BAMs; this may take a while");
    for (const auto& b : opts.bams) {
      auto [it, inserted] = sc.bamStats.emplace(b.first, LearnBamParams(sc, b.second));
      logger.log(true,true,"......learning BAM: ", b.second);
      it->second.learnParams();
    }
    if (!opts.bamParamsFile.empty()) {
      writeBamParams(sc, opts.bamParamsFile);
      logger.log(true, true, "...wrote insert-size params to ", opts.bamParamsFile);
    }
  }

  // library-artifact QC table (one row per BAM read group)
  if (!opts.analysisId.empty())
    writeBamQC(sc, opts.analysisId + ".bamqc.tsv");
  for (const auto& [pref, lp] : sc.bamStats)
    if (lp.high_chimeric)
      logger.log(true, true, "...QC: ", pref, " (", lp.bamPath(), ") chimeric-read fraction ",
                 lp.chimeric_frac, (opts.artifactAdjust
                   ? " -> used as the SV error-rate floor for this BAM"
                   : " (flagged; --no-artifact-adjust, scoring unchanged)"));

  if (opts.learnOnly) {
    if (!opts.bamParamsFile.empty())
      logger.log(true, true, "--learn-only: wrote params to ", opts.bamParamsFile,
                 "; exiting before region processing");
    else
      logger.log(true, true, "--learn-only: learning done but no --bam-params FILE "
                 "was given, so nothing was written. Exiting.");
    return EXIT_SUCCESS;
  }

  // --- report what we learned ---
  for (const auto& bs : sc.bamStats) {
    logger.log(opts.verbose > 1, true, "=====", bs.first);
    for (const auto& brg : bs.second.bam_read_groups)
      logger.log(opts.verbose > 1, true, brg.first, " - ", brg.second);
  }

  int globalReadLen = 0;
  int globalMaxMapQ = 0;
  double globalInsertSize = 0;
  int globalTagTrim = 0;
  for (const auto& [_, learn_bam_param] : sc.bamStats) {
    globalReadLen = std::max(globalReadLen, learn_bam_param.readlen_max);
    globalMaxMapQ = std::max(globalMaxMapQ, learn_bam_param.mapq_max);
    globalInsertSize = std::max(globalInsertSize, learn_bam_param.isize_max);
    globalTagTrim = std::max(globalTagTrim, learn_bam_param.tag_trim_5p);
  }
  sc.readlen = globalReadLen;
  sc.insertsize = globalInsertSize;

  // Effective 5' tag trim: --tag-trim/--no-tag-trim override (>= 0) wins,
  // otherwise auto-use the recurrent tag length detected during learning.
  sc.tag_trim_5p = (opts.tagTrimOverride >= 0) ? opts.tagTrimOverride : globalTagTrim;
  if (sc.tag_trim_5p > 0)
    logger.log(true, true, "...5' tag trimming ENABLED: trimming up to ",
               sc.tag_trim_5p, " bp of 5' soft-clip from each read before assembly",
               (opts.tagTrimOverride >= 0 ? " (forced via --tag-trim)" : " (auto-detected)"));
  
  // --- set the SGA min overlap if user didn't ---
  if (opts.sgaMinOverlap == 0) {
    opts.sgaMinOverlap = std::max(30, int(0.6 * globalReadLen));
  }
  
  logger.log(true, true,
    "... found max read length = ", globalReadLen,
    "; SGA minOverlap = ", opts.sgaMinOverlap,
    "; max MAPQ = ", globalMaxMapQ
  );

  // --- compute seed parameters ---
  int seedLength, seedStride;
  {
    svabaAssemblerEngine tester(
      "test", opts.sgaErrorRate,
      opts.sgaMinOverlap,
      globalReadLen
    );
    tester.calculateSeedParameters(
      globalReadLen,
      opts.sgaMinOverlap, seedLength, seedStride
    );
  }
  logger.log(opts.verbose > 0, true, "...seedLength = ", seedLength,", readlen=", globalReadLen, ")" );

  // FR isize discordant cutoff is now applied per-RG directly in
  // svabaBamWalker::readBam (via getIsizeCutoff), using the same
  // formula as TagDiscordant: median + SD * sdDiscCutoff.
  // No more per-RG FR rules in ReadFilterCollection.

  // set the ReadFilterCollection to be applied to each region
  logger.log(opts.verbose > 1, true, opts.rulesJson);
  sc.mr = ReadFilterCollection(opts.rulesJson, sc.header);
  logger.log(opts.verbose > 0, true, sc.mr);

  // put args into string for VCF later
  sc.args += "(v" + string(SVABA_VERSION) + ") ";
  for (int i = 0; i < argc; ++i)
    sc.args += string(argv[i]) + " ";

  if (regionsToRun.size()) {
    logger.log(true, true, "...running on ", SeqLib::AddCommas(regionsToRun.size()),
		" chunks"); 
  } else {
    logger.log(true, true, "Chunk was <= 0: Reading in whole-genome at once");
  }

  // --jabba: set up the binned-coverage counters over the chunks about to run
  if (!opts.jabbaMap.empty() && !opts.jabba)
    logger.log(true, true, "WARNING: --jabba-map has no effect without --jabba");
  if (opts.jabba) {
    if (regionsToRun.size() == 0) {
      logger.log(true, true, "WARNING: --jabba needs a chunked run (--chunk-size > 0); "
		 "no coverage will be written");
    } else {
      if (opts.jabbaWindow <= 0) {
	logger.log(true, true, "ERROR: --jabba-window must be a positive number of bp");
	exit(EXIT_FAILURE);
      }
      std::vector<std::string> prefixes;
      for (const auto& b : opts.bams)
	prefixes.push_back(b.first);
      sc.jabba = std::make_shared<JabbaCoverage>(sc.header, opts.jabbaWindow,
						 SvabaOptions::jabbaMinMapq,
						 !opts.singleEnd, prefixes);
      sc.jabba->setRegions(regionsToRun);
      // loadMapTrack has already said what is wrong with the file
      if (!opts.jabbaMap.empty() && !sc.jabba->loadMapTrack(opts.jabbaMap, logger))
	exit(EXIT_FAILURE);
      logger.log(true, true, "--jabba: counting fragments in ", opts.jabbaWindow,
		 " bp bins (MAPQ >= ", SvabaOptions::jabbaMinMapq, ")");
    }
  }

  // --jabba-hets: allele counters at SNP sites, over the same chunk cores
  if (opts.jabbaHetsAll && opts.jabbaHets.empty())
    logger.log(true, true, "WARNING: --jabba-hets-all has no effect without --jabba-hets");
  if (!opts.jabbaHets.empty() && sc.jabba) {
    std::vector<std::string> prefixes, chrname;
    std::vector<int32_t> chrlen;
    for (const auto& b : opts.bams)
      prefixes.push_back(b.first);
    for (int i = 0; i < sc.header.NumSequences(); ++i) {
      chrname.push_back(sc.header.IDtoName(i));
      chrlen.push_back(sc.header.GetSequenceLength(i));
    }
    auto hets = std::make_shared<JabbaHets>(chrname, chrlen, prefixes);
    if (!hets->haveNormal() || hets->numTumors() == 0) {
      logger.log(true, true, "ERROR: --jabba-hets needs a tumor BAM (-t) and a normal BAM (-n): ",
		 "JaBbA picks the heterozygous sites from the normal counts");
      exit(EXIT_FAILURE);
    }
    std::string msg;
    if (!hets->loadSites(opts.jabbaHets, msg)) {
      logger.log(true, true, "ERROR: --jabba-hets: ", msg);
      exit(EXIT_FAILURE);
    }
    std::vector<int32_t> core_chr;
    std::vector<JabbaCoverage::Core> cores;
    sc.jabba->allCores(core_chr, cores);
    std::vector<JabbaHets::Interval> covered;
    covered.reserve(cores.size());
    for (size_t i = 0; i < cores.size(); ++i)
      covered.push_back({core_chr[i], cores[i].start, cores[i].end});
    hets->setCovered(std::move(covered));
    sc.jabba_hets = hets;
    logger.log(true, true, "--jabba-hets: ", msg);
  }

  // every check has passed: from here on this run owns the outputs of its
  // analysis id. Clear out per-thread files of an earlier run, then open
  // (create / truncate) the shared outputs.
  removeStaleThreadFiles(opts, logger);
  writer.init(opts.analysisId, bwa_header);

  // send the jobs to the queue
  logger.log(true, true, "Starting detection pipeline");
  sendThreads(regionsToRun, sc); 

  // close the shared outputs and find out whether they were written in full
  std::string unwritten;
  const bool closed_ok = writer.close(unwritten);

  // a worker thread hit an error (it has been logged), or a per-thread file
  // could not be closed: no completion banner, non-zero exit
  if (sc.run_failed.load()) {
    logger.log(true, true, "ERROR: svaba run failed -- ", sc.failMessage());
    logger.log(true, true, "ERROR: the outputs for ", opts.analysisId,
	       " are incomplete; do not run postprocess on them");
    return EXIT_FAILURE;
  }
  if (!closed_ok) {
    logger.log(true, true, "ERROR: could not finish writing ", unwritten,
	       " (disk full?); the outputs for ", opts.analysisId, " are incomplete");
    return EXIT_FAILURE;
  }

  // --jabba: correct and write the binned coverage
  if (sc.jabba)
    sc.jabba->write(opts.analysisId, opts.refGenome, logger);

  // --jabba-hets: write the allele counts
  if (sc.jabba_hets) {
    std::string msg;
    sc.jabba_hets->write(opts.analysisId, opts.jabbaHetsAll, msg);
    std::istringstream ms(msg);
    for (std::string l; std::getline(ms, l); )
      logger.log(true, true, "--jabba-hets: ", l);
  }

  // make the VCF file
  //makeVCFs(sc);

  cerr << SeqLib::displayRuntime(sc.start) << endl;

  // suggest postprocess command
  std::string stars(72, '*');
  logger.log(true, true, "");
  logger.log(true, true, stars);
  logger.log(true, true, "  svaba run complete for: ", opts.analysisId);
  logger.log(true, true, "");
  logger.log(true, true, "  Next step — sort, dedup, and filter outputs (and merge");
  logger.log(true, true, "  per-thread BAMs / r2c.db files into the final outputs):");
  logger.log(true, true, "");
  logger.log(true, true, "    svaba postprocess -i ", opts.analysisId, " -t 8 -m 4G");
  logger.log(true, true, "");
  logger.log(true, true, "  Then convert to VCF:");
  logger.log(true, true, "");
  logger.log(true, true, "    svaba tovcf -i ", opts.analysisId,
             ".bps.sorted.dedup.txt.gz -b ",
             opts.main_bam, " -G ", opts.refGenome, " -a ", opts.analysisId);
  // Interactive explorer recipe. The r2c.db is OPTIONAL — `svaba_explore.sh`
  // launches the bps table viewer with whatever inputs you give it. When
  // `--dump-reads` was set, the per-read alignment plot panel also lights
  // up; without it, you still get the full filterable bps table.
  logger.log(true, true, "");
  logger.log(true, true, "  Then open the interactive explorer in your browser");
  logger.log(true, true, "  (filterable bps table, histograms, IGV-linked):");
  logger.log(true, true, "");
  if (opts.dump_alignments) {
    logger.log(true, true, "    svaba_explore.sh \\");
    logger.log(true, true, "        ", opts.analysisId, ".bps.sorted.dedup.pass.txt.gz \\");
    logger.log(true, true, "        ", opts.analysisId, ".r2c.db");
    logger.log(true, true, "");
    logger.log(true, true, "  (the .r2c.db enables the per-read alignment-plot panel;");
    logger.log(true, true, "   add `-g GENES.bed[.gz]` to annotate variants with gene names)");
  } else {
    logger.log(true, true, "    svaba_explore.sh ", opts.analysisId, ".bps.sorted.dedup.pass.txt.gz");
    logger.log(true, true, "");
    logger.log(true, true, "  (rerun with `--dump-reads` to also emit a .r2c.db — pass it");
    logger.log(true, true, "   as a second arg to light up the per-read alignment panel;");
    logger.log(true, true, "   add `-g GENES.bed[.gz]` to annotate variants with gene names)");
  }
  logger.log(true, true, stars);
  logger.log(true, true, "");
  return EXIT_SUCCESS;
}

// `svaba run`. Everything the run throws on its main thread (bad options,
// an unreadable --annotation / --me-fasta / region file, an input BAM with no
// index, ...) ends here as one ERROR line and a failure status; these used to
// be either an abort or, for option errors, exit status 0.
int runsvaba(int argc, char** argv) {
  try {
    return runSvabaImpl(argc, argv);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << std::endl;
  } catch (...) {
    std::cerr << "ERROR: svaba run stopped on an unknown exception" << std::endl;
  }
  return EXIT_FAILURE;
}
