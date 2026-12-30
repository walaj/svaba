// SvabaPostprocess.cpp — see SvabaPostprocess.h for the design rationale.
//
// The flow for each suffix runs in its own std::thread:
//
//   [${ID}.${suffix}.bam]
//        |
//        |  (unless --dedup-only)
//        v
//   samtools sort -@ jthreads -m MEM -o *.sort.tmp.bam ${bam}    # shell out
//   rename *.sort.tmp.bam -> ${bam}
//        |
//        |  (if suffix in DEDUP set, unless --sort-only)
//        v
//   native streaming dedup+merge  -> *.dedup.tmp.bam             # htslib
//     (writer uses a header with our @PG line appended)
//   rename *.dedup.tmp.bam -> ${bam}                             # PG stamped
//        |
//        |  (only if dedup didn't run for this suffix)
//        v
//   samtools reheader <hdr+PG> ${bam} > *.reheader.tmp.bam       # shell out
//   rename *.reheader.tmp.bam -> ${bam}                          # PG stamped
//        |
//        v
//   sam_index_build(${bam}, 0)                                   # htslib
//     → ${bam}.bai
//
// Every final ${ID}.${suffix}.bam therefore ends up sorted, deduped (where
// applicable), carrying an @PG "svaba_postprocess" line chained onto the
// existing PG chain, and accompanied by a .bai index. The user never has to
// know the intermediate .postprocess.*.tmp.bam files existed.
//
// The dedup step is NOT a straight drop of duplicate (qname, flag) records
// at a locus: overlapping assembly windows can emit the same read twice
// with different bi:Z / bz:Z tags naming different supporting contigs.
// Dropping one would lose that support evidence. Instead we buffer per
// locus and union the comma-token bi/bz lists into the first record, using
// the same boundary-aware merge that SvabaOutputWriter.cpp::stamp_tag()
// performs during `svaba run`.
//
// Progress is reported per 1M processed reads, per suffix, serialized through
// a shared stderr mutex so lines don't interleave. We avoid any per-record
// system call — stat() is only used for file-existence checks and size-based
// ETA estimation.

#include "SvabaPostprocess.h"

#include <fcntl.h>
#include <getopt.h>
#include <glob.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "htslib/sam.h"
#include "zlib.h"

#include "SeqLib/BamHeader.h"
#include "SeqLib/BamReader.h"
#include "SeqLib/BamRecord.h"
#include "SeqLib/BamWriter.h"

#include "R2CDatabase.h"     // SQLite merge for per-thread r2c.db files (v4)
#include "SvabaOptions.h"  // SVABA_VERSION
#include "SvabaUtils.h"    // requireMemHeadroom

namespace {

// RAII helper to suppress stderr (htslib's "[E::idx_find_and_load]" messages
// when opening BAMs without a .bai — expected during merge/dedup phases).
// Thread-safe: uses a mutex so concurrent Open() calls from parallel workers
// don't race on the fd-level redirect.
std::mutex g_suppress_mu;

struct SuppressStderr {
  int saved_fd_, devnull_;
  SuppressStderr() : saved_fd_(-1), devnull_(-1) {
    g_suppress_mu.lock();
    saved_fd_ = dup(STDERR_FILENO);
    devnull_  = open("/dev/null", O_WRONLY);
    if (devnull_ >= 0) dup2(devnull_, STDERR_FILENO);
  }
  ~SuppressStderr() {
    if (devnull_ >= 0) { dup2(saved_fd_, STDERR_FILENO); close(devnull_); }
    if (saved_fd_ >= 0) close(saved_fd_);
    g_suppress_mu.unlock();
  }
  SuppressStderr(const SuppressStderr&) = delete;
  SuppressStderr& operator=(const SuppressStderr&) = delete;
};

// Serialize progress/log output across the per-suffix threads. We intentionally
// keep the critical section tiny — just the single ostringstream flush — so
// workers don't serialize on their own progress prints.
std::mutex g_stderr_mu;

// Suffixes eligible for dedup. `contigs` is sorted but never deduped because
// each contig is emitted exactly once by a single window and there is no
// overlap-induced duplication to clean up.
const std::vector<std::string> kDedupSuffixes = {
  "weird", "corrected", "discordant"
};

// Full suffix list to consider, in the same order as sort_output.sh. The
// contigs suffix goes last so that any shared stderr verbosity from it doesn't
// bury the (more interesting) dedup stats.
const std::vector<std::string> kAllSuffixes = {
  "weird", "corrected", "discordant", "contigs"
};

// ---------- options ----------
struct Opts {
  std::string id;
  int         threads   = 4;
  std::string mem       = "2G";  // per samtools sort thread; matches -m flag
  int         verbose   = 1;
  bool        sort_only  = false;  // skip dedup
  bool        dedup_only = false;  // skip sort (assume sorted)
  bool        split      = false;  // split BAMs by QNAME source prefix
  // maxlod floor for non-INDEL rows entering the .pass/.pass.somatic bps
  // files. Not a FILTER flag: the row keeps conf=PASS in bps.txt.gz and the
  // dedup file, so the threshold stays a tunable sensitivity/specificity knob.
  std::string table_mem;            // --table-mem; empty = auto
  double      sv_maxlod  = kDefaultSvMaxlod;
  bool        sv_maxlod_given = false;
  // same, for INDEL rows
  double      indel_maxlod = kDefaultIndelMaxlod;
  bool        indel_maxlod_given = false;
};

enum { OPT_SORT_ONLY = 1000, OPT_DEDUP_ONLY, OPT_MEM, OPT_SPLIT, OPT_SV_MAXLOD, OPT_TABLE_MEM, OPT_INDEL_MAXLOD };

const char* kShortOpts = "hi:t:m:v:";
const struct option kLongOpts[] = {
  { "help",       no_argument,       nullptr, 'h' },
  { "id",         required_argument, nullptr, 'i' },
  { "threads",    required_argument, nullptr, 't' },
  { "mem",        required_argument, nullptr, 'm' },
  { "verbose",    required_argument, nullptr, 'v' },
  { "sort-only",  no_argument,       nullptr, OPT_SORT_ONLY  },
  { "dedup-only", no_argument,       nullptr, OPT_DEDUP_ONLY },
  { "split",      no_argument,       nullptr, OPT_SPLIT      },
  { "sv-maxlod",  required_argument, nullptr, OPT_SV_MAXLOD  },
  { "indel-maxlod", required_argument, nullptr, OPT_INDEL_MAXLOD },
  { "table-mem",  required_argument, nullptr, OPT_TABLE_MEM  },
  { nullptr, 0, nullptr, 0 }
};

void printUsage() {
  std::cerr <<
    "Usage: svaba postprocess -i <ID> [options]\n"
    "\n"
    "  Coord-sort (via samtools sort) and natively streaming-dedup\n"
    "  svaba's per-suffix output BAMs. Much faster than the legacy\n"
    "  samtools-view | awk | samtools-view pipeline.\n"
    "\n"
    "  Expects files at ${ID}.${suffix}.bam for suffix in:\n"
    "    weird corrected discordant contigs\n"
    "\n"
    "  -i, --id <str>            Analysis ID (required).\n"
    "  -t, --threads <n>         Total threads budget, split across concurrent\n"
    "                            per-suffix jobs. [4]\n"
    "  -m, --mem <str>           Memory per samtools-sort thread (e.g. 2G). [2G]\n"
    "      --sort-only           Only sort; skip dedup.\n"
    "      --dedup-only          Only dedup; skip sort. Assumes input is already\n"
    "                            coord-sorted; output is undefined otherwise.\n"
    "      --split               Split dedup-eligible BAMs by QNAME source prefix\n"
    "                            (first 4 chars). Produces ${ID}.${suffix}.${PREFIX}.bam\n"
    "                            for each observed prefix. Runs after dedup.\n"
    "      --sv-maxlod <x>       maxlod cutoff for SVs (non-INDEL) written to\n"
    "                            ${ID}.bps.sorted.dedup.pass[.somatic].txt.gz.\n"
    "                            Rows below it stay PASS in the dedup file; this\n"
    "                            only trims the final call set. [8, recommended]\n"
    "      --indel-maxlod <x>    Same, for indels (on top of the LOWLOD gate of\n"
    "                            svaba run). [3, recommended]\n"
    "      --table-mem <str>     Memory budget for sorting the bps and discordant\n"
    "                            tables (e.g. 4G). A table over the budget is\n"
    "                            sorted through temp files beside the outputs,\n"
    "                            like sort(1); the result is the same.\n"
    "                            [40% of available memory]\n"
    "  -v, --verbose <0-3>       Verbosity. [1]\n"
    "  -h, --help                This message.\n";
}

Opts parseOpts(int argc, char** argv) {
  Opts o;
  if (argc <= 2) { printUsage(); std::exit(EXIT_FAILURE); }

  for (int c; (c = getopt_long(argc, argv, kShortOpts, kLongOpts, nullptr)) != -1;) {
    std::istringstream arg(optarg ? optarg : "");
    switch (c) {
      case 'h': printUsage(); std::exit(EXIT_SUCCESS);
      case 'i': arg >> o.id; break;
      case 't': arg >> o.threads; break;
      case 'm': arg >> o.mem; break;
      case 'v': arg >> o.verbose; break;
      case OPT_SORT_ONLY:  o.sort_only  = true; break;
      case OPT_DEDUP_ONLY: o.dedup_only = true; break;
      case OPT_SPLIT:      o.split      = true; break;
      case OPT_TABLE_MEM: arg >> o.table_mem; break;
      case OPT_SV_MAXLOD:
        if (!(arg >> o.sv_maxlod)) {
          std::cerr << "ERROR: --sv-maxlod needs a number (recommended: "
                    << kDefaultSvMaxlod << ")\n";
          std::exit(EXIT_FAILURE);
        }
        o.sv_maxlod_given = true;
        break;
      case OPT_INDEL_MAXLOD:
        if (!(arg >> o.indel_maxlod)) {
          std::cerr << "ERROR: --indel-maxlod needs a number (recommended: "
                    << kDefaultIndelMaxlod << ")\n";
          std::exit(EXIT_FAILURE);
        }
        o.indel_maxlod_given = true;
        break;
      default: printUsage(); std::exit(EXIT_FAILURE);
    }
  }
  if (o.id.empty()) {
    std::cerr << "ERROR: --id is required\n";
    printUsage();
    std::exit(EXIT_FAILURE);
  }
  if (o.sort_only && o.dedup_only) {
    std::cerr << "ERROR: --sort-only and --dedup-only are mutually exclusive\n";
    std::exit(EXIT_FAILURE);
  }
  if (o.threads < 1) o.threads = 1;
  return o;
}

// ---------- small utilities ----------

bool fileExists(const std::string& p) {
  struct stat st{};
  return ::stat(p.c_str(), &st) == 0 && S_ISREG(st.st_mode);
}

off_t fileSize(const std::string& p) {
  struct stat st{};
  if (::stat(p.c_str(), &st) != 0) return 0;
  return st.st_size;
}

// ---------- glob helper ----------

// Return all paths matching a glob pattern, sorted. Uses POSIX glob(3).
// Returns empty vector on no match or error. Caller owns the result.
std::vector<std::string> globPaths(const std::string& pattern) {
  std::vector<std::string> result;
  glob_t g{};
  const int rc = ::glob(pattern.c_str(), GLOB_NOSORT, nullptr, &g);
  if (rc == 0) {
    result.reserve(g.gl_pathc);
    for (size_t i = 0; i < g.gl_pathc; ++i)
      result.emplace_back(g.gl_pathv[i]);
    std::sort(result.begin(), result.end());
  }
  ::globfree(&g);
  return result;
}

// Extract the numeric thread index from a filename like
// "${ID}.thread${N}.${suffix}.bam" or "${ID}.thread${N}.r2c.txt.gz".
// Returns -1 if parsing fails.
int extractThreadIndex(const std::string& path) {
  // Find ".thread" then parse the number after it.
  auto pos = path.find(".thread");
  if (pos == std::string::npos) return -1;
  pos += 7;  // skip ".thread"
  int idx = 0;
  bool found_digit = false;
  while (pos < path.size() && std::isdigit(static_cast<unsigned char>(path[pos]))) {
    idx = idx * 10 + (path[pos] - '0');
    found_digit = true;
    ++pos;
  }
  return found_digit ? idx : -1;
}

// Sort paths by their embedded thread index (ascending). Thread 1 first.
void sortByThreadIndex(std::vector<std::string>& paths) {
  std::sort(paths.begin(), paths.end(),
    [](const std::string& a, const std::string& b) {
      return extractThreadIndex(a) < extractThreadIndex(b);
    });
}

// Thread-safe stderr log. Accepts anything streamable into an ostringstream.
template <typename... Args>
void logLine(Args&&... args) {
  std::ostringstream oss;
  (oss << ... << std::forward<Args>(args));
  std::lock_guard<std::mutex> lg(g_stderr_mu);
  std::cerr << oss.str() << std::endl;
}

// Quote a path for use inside a /bin/sh command string. Wraps in single
// quotes and escapes embedded single quotes as '\''. This is safe against
// arbitrary IDs containing spaces or shell metacharacters.
std::string shQuote(const std::string& s) {
  std::string out;
  out.reserve(s.size() + 2);
  out.push_back('\'');
  for (char c : s) {
    if (c == '\'') out += "'\\''";
    else out.push_back(c);
  }
  out.push_back('\'');
  return out;
}

// Forward decl: defined further down in the "per-suffix pipeline" section.
// Declared here so the reheader helper below can use std::rename via the same
// diagnostics-rich wrapper the dedup path uses.
void renameOrThrow(const std::string& from, const std::string& to);

// ---------- Phase 0: merge per-thread outputs ----------
//
// svaba run with -p N produces per-thread BAMs (${ID}.thread${N}.${suffix}.bam)
// and per-thread r2c TSVs (${ID}.thread${N}.r2c.txt.gz). This phase coalesces
// each family into a single ${ID}.${suffix}.bam / ${ID}.r2c.txt.gz.
//
// BAM merge: open all per-thread BAMs, concatenate records into one writer.
// The output is NOT coordinate-sorted (Phase 1 handles that), so we do a
// simple sequential dump — no priority queue needed. We use the header from
// the first input (all per-thread BAMs share the same ref/RG/PG header
// because they're all opened from the same SvabaSharedConfig).
//
// r2c merge: binary byte-copy of gzip streams. Gzip is concatenation-safe
// per RFC 1952, so cat(a.gz, b.gz) → valid .gz whose decompressed content
// is decompressed(a) + decompressed(b). Thread 1's file is placed first
// (it contains the TSV column-header line).

// Merge per-thread BAMs for a single suffix. Returns number of records merged,
// or 0 if nothing to merge (no per-thread files found). Removes per-thread
// inputs on success.
size_t mergeThreadBams(const std::string& id,
                       const std::string& suffix,
                       int threads,
                       int verbose) {
  const std::string pattern = id + ".thread*." + suffix + ".bam";
  std::vector<std::string> inputs = globPaths(pattern);
  if (inputs.empty()) return 0;

  const std::string target = id + "." + suffix + ".bam";

  // Single file — just rename.
  if (inputs.size() == 1) {
    logLine("[merge] mv ", inputs[0], " -> ", target);
    renameOrThrow(inputs[0], target);
    return 0;  // no records actually streamed
  }

  sortByThreadIndex(inputs);

  logLine("[merge] merging ", inputs.size(), " thread BAMs for '", suffix,
          "' -> ", target);

  const auto t0 = std::chrono::steady_clock::now();

  // Open all readers; use header from the first.
  // Suppress htslib "[E::idx_find_and_load]" — per-thread BAMs have no .bai.
  std::vector<SeqLib::BamReader> readers(inputs.size());
  {
    SuppressStderr quiet;
    for (size_t i = 0; i < inputs.size(); ++i) {
      if (!readers[i].Open(inputs[i]))
        throw std::runtime_error("merge: cannot open " + inputs[i]);
    }
  }

  SeqLib::BamWriter writer;
  const std::string tmp = target + ".postprocess.merge.tmp.bam";
  if (!writer.Open(tmp))
    throw std::runtime_error("merge: cannot open output " + tmp);
  writer.SetHeader(readers[0].Header());
  if (!writer.WriteHeader())
    throw std::runtime_error("merge: WriteHeader failed on " + tmp);
  // Enable BGZF thread pool on the writer for throughput.
  writer.SetThreads(std::max(1, threads));

  size_t total = 0;
  for (size_t i = 0; i < readers.size(); ++i) {
    while (auto rec = readers[i].Next()) {
      if (!writer.WriteRecord(*rec))
        throw std::runtime_error("merge: WriteRecord failed on " + tmp);
      ++total;
    }
  }

  if (!writer.Close())
    throw std::runtime_error("merge: Close failed on " + tmp);

  renameOrThrow(tmp, target);

  // Remove per-thread inputs.
  for (const auto& f : inputs)
    ::unlink(f.c_str());

  const double elapsed = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - t0).count();
  logLine("[merge] ", suffix, ": ", total, " records from ", inputs.size(),
          " files in ", std::fixed, std::setprecision(1), elapsed, "s");
  return total;
}

// Merge per-thread r2c.db files into a single ${ID}.r2c.db. Returns the
// number of input files merged, or 0 if nothing to merge OR if svaba was
// built without sqlite3 support (in which case there are no .db files
// to merge anyway — SvabaThreadUnit didn't create them).
//
// Strategy: pick one input as the "base" (rename it to the final target
// path), then ATTACH each remaining input one at a time and run
// `INSERT INTO ... SELECT * FROM` for both tables. This is far cheaper
// than rebuilding from scratch — the base file's data is reused
// in-place, only the additional N-1 files' rows are copied.
//
// All work happens inside a single transaction (R2CDatabase's ctor opens
// one) and gets committed at close. With WAL + synchronous=OFF on the
// merged db, the bulk INSERTs run at SQLite's full bind-bound speed
// (~hundreds of MB/s on local SSD).
//
// Per-thread inputs are unlinked on success.
// Best-effort cleanup of SQLite WAL/SHM sidecars for a given .db path.
// In WAL mode (PRAGMA journal_mode=WAL), SQLite maintains -wal and -shm
// sibling files alongside the main .db. After a clean close + checkpoint
// these only contain coordination state — no real data — so they're
// safe to remove. We unlink them defensively (errno EACCES / ENOENT are
// both fine) so a renamed or unlinked main .db doesn't leave orphans.
void unlinkWalShm(const std::string& db_path) {
  ::unlink((db_path + "-wal").c_str());
  ::unlink((db_path + "-shm").c_str());
}

// file name without its directory: what the merge log records for a source
static std::string baseName(const std::string& path) {
  const size_t k = path.find_last_of('/');
  return k == std::string::npos ? path : path.substr(k + 1);
}

// Restartable: the target carries a merge log (R2CDatabase::begin_merge_log)
// until every per-thread file is in, each source is listed in the same
// transaction as its rows, and a source is deleted as soon as it is merged.
// A postprocess that was killed mid-merge is picked up where it stopped:
// before this, a rerun renamed the next thread file over the half-merged
// target and silently lost everything merged so far.
size_t mergeThreadR2cDbs(const std::string& id, int verbose) {
  if (!R2CDatabase::available()) {
    if (verbose >= 2)
      logLine("[merge] r2c.db merge skipped: svaba built without sqlite3");
    return 0;
  }
  const std::string pattern = id + ".thread*.r2c.db";
  std::vector<std::string> inputs = globPaths(pattern);
  if (inputs.empty()) return 0;

  const std::string target = id + ".r2c.db";

  // Sort by thread index for deterministic output order. Doesn't affect
  // SQL semantics (no row order guarantees in INSERT-from-SELECT) but
  // makes log lines repeatable.
  sortByThreadIndex(inputs);

  // A target that still has its merge log is an earlier merge of these same
  // thread files that did not finish: go on from it. A target without one is
  // a finished database from an earlier run with this ID: replace it.
  const bool resume = fileExists(target) && R2CDatabase::merge_in_progress(target);

  size_t first = 0;   // first input still to be merged into the target
  if (resume) {
    logLine("[merge] ", target, " is an unfinished merge: resuming with ",
            inputs.size(), " thread r2c.db file(s) left");
  } else {
    // out with the old target and, above all, its -wal: SQLite would replay
    // a leftover write-ahead log into whatever file takes this name
    ::unlink(target.c_str());
    unlinkWalShm(target);

    // Single file — just rename (atomic, so no merge log is needed). Also
    // clean up any leftover sidecars from the per-thread run; SQLite will
    // recreate them next time the .db is opened (and they don't carry data
    // because the worker close()'d cleanly + checkpointed).
    if (inputs.size() == 1) {
      logLine("[merge] mv ", inputs[0], " -> ", target);
      renameOrThrow(inputs[0], target);
      unlinkWalShm(inputs[0]);   // orphans of the renamed file
      return 1;
    }

    logLine("[merge] merging ", inputs.size(), " thread r2c.db files -> ", target);

    // Promote the first input to the target path; the others are ATTACHed
    // and copied in. Its merge log is written first, so the file is marked
    // as an unfinished merge from the moment it has the target's name. The
    // checkpoint leaves nothing in its -wal, which the rename does not move.
    {
      R2CDatabase first_db(inputs[0]);
      first_db.begin_merge_log(baseName(inputs[0]));
      first_db.checkpoint_truncate();
      first_db.commit();
      first_db.close();
    }
    renameOrThrow(inputs[0], target);
    // The renamed file's old -wal/-shm siblings now point at a path that
    // doesn't exist anymore. Drop them so SQLite starts fresh on `target`.
    unlinkWalShm(inputs[0]);
    first = 1;
  }

  const auto t0 = std::chrono::steady_clock::now();

  // R2CDatabase's ctor re-runs CREATE TABLE IF NOT EXISTS (harmless) and
  // begins a transaction over the existing tables; merge_from() then runs
  // one transaction per input.
  R2CDatabase out(target);
  for (size_t k = first; k < inputs.size(); ++k) {
    if (verbose >= 2)
      logLine("[merge] r2c: attaching ", inputs[k]);
    if (!out.merge_from(inputs[k], baseName(inputs[k])))
      logLine("[merge] r2c: ", inputs[k], " was merged before the earlier "
              "postprocess stopped; removing it");
    // its rows are committed in the target: the source can go now, which is
    // also what keeps the disk need at one extra source, not all of them
    ::unlink(inputs[k].c_str());
    unlinkWalShm(inputs[k]);
  }
  out.end_merge_log();
  // PRAGMA wal_checkpoint(TRUNCATE) forces all WAL frames into the main
  // .db and shrinks the WAL to zero bytes. Without this, on macOS the
  // -wal file sometimes persists at non-zero size after close even
  // though the .db is self-contained — confusing for users who copy
  // the .db elsewhere.
  out.checkpoint_truncate();
  out.commit();
  out.close();

  // Final cleanup of the merged target's sidecars. After
  // wal_checkpoint(TRUNCATE) + commit + close, both files are content-
  // free and removable. Re-opening the .db (sqlite3 CLI, sql.js, etc.)
  // will recreate them as needed.
  unlinkWalShm(target);

  const double elapsed = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - t0).count();
  logLine("[merge] r2c: ", inputs.size(), " files -> ", target,
          " in ", std::fixed, std::setprecision(1), elapsed, "s");
  return inputs.size();
}

// A postprocess killed after the last source was merged but before the merge
// log was dropped leaves a complete database that still looks unfinished.
// With no thread files left there is nothing to copy: just drop the log.
static void finishR2cMergeLog(const std::string& id) {
  const std::string target = id + ".r2c.db";
  if (!R2CDatabase::available() || !fileExists(target) ||
      !R2CDatabase::merge_in_progress(target))
    return;
  logLine("[merge] ", target, ": all thread files were already merged; "
          "closing the merge log");
  R2CDatabase out(target);
  out.end_merge_log();
  out.checkpoint_truncate();
  out.commit();
  out.close();
  unlinkWalShm(target);
}

// Run Phase 0: merge all per-thread outputs for all suffixes + r2c.
void runMergePhase(const std::string& id, int threads, int verbose) {
  // BAM suffixes that svaba emits per-thread (contigs is NOT per-thread).
  const std::vector<std::string> merge_suffixes = {
    "discordant", "weird", "corrected"
  };

  bool did_anything = false;
  for (const auto& suffix : merge_suffixes) {
    // Check if per-thread files exist BEFORE merging (since merge removes them).
    const std::string pat = id + ".thread*." + suffix + ".bam";
    if (!globPaths(pat).empty()) {
      mergeThreadBams(id, suffix, threads, verbose);
      did_anything = true;
    }
  }

  {
    const std::string pat = id + ".thread*.r2c.db";
    if (!globPaths(pat).empty()) {
      mergeThreadR2cDbs(id, verbose);
      did_anything = true;
    } else {
      finishR2cMergeLog(id);
    }
  }

  if (!did_anything && verbose >= 1)
    logLine("[merge] no per-thread files found; nothing to merge");
}

// ---------- bps.txt.gz sort / dedup / PASS filter ----------
//
// Replaces the GNU sort + awk pipeline from svaba_postprocess.sh step 3.
//
// Approach (see sortDedupFilterBps): rows go through a memory-bounded sorter
// (TableSorter: in memory up to the --table-mem budget, sorted temp runs +
// k-way merge past it), in the shell script's key order
//   chr1(V), pos1(n), strand1, chr2(V), pos2(n), strand2, maxlod(desc), line.
// The merged rows are written to .bps.sorted.txt.gz; the winner of each
// breakpoint pair is found with a second bounded sort of one small record per
// row; .bps.sorted.txt.gz is then read back to write
//   .bps.sorted.dedup.txt.gz              (one row per unique breakpoint pair)
//   .bps.sorted.dedup.pass.txt.gz         (PASS only from the dedup set)
//   .bps.sorted.dedup.pass.somatic.txt.gz (PASS + somatic)
//
// Memory: the budget (default 40% of available memory) + one bit per row +
// the PASS cname sets, whatever the size of the table.
//
// Version-sort (V) for chromosome names: we parse chrN → numeric ID using the
// standard human convention (chr1=1..chr22=22, chrX=23, chrY=24, chrM=25,
// other=1000+lexicographic). This matches GNU sort -V on chr-prefixed names
// and sorts non-standard contigs at the end.

// Column indices (0-based) in bps.txt.gz. From BreakPoint::header():
//   0=chr1, 1=pos1, 2=strand1, 3=chr2, 4=pos2, 5=strand2
//   29=contig_and_region (cname), 31=conf, 35=somatic, 36=somlod, 37=maxlod
// Note: the shell script uses 1-based cols (30,32,36,37,38).
constexpr int kBpsCol_Chr1   = 0;
constexpr int kBpsCol_Pos1   = 1;
constexpr int kBpsCol_Strand1= 2;
constexpr int kBpsCol_Chr2   = 3;
constexpr int kBpsCol_Pos2   = 4;
constexpr int kBpsCol_Strand2= 5;
constexpr int kBpsCol_Cname  = 29;  // contig_and_region (join key for r2c)
constexpr int kBpsCol_Conf   = 31;  // "PASS" / "LOWMAPQ" / etc
constexpr int kBpsCol_Type   = 32;  // "ASSMB" / "ASDIS" / "DSCRD" / "INDEL"
constexpr int kBpsCol_Somatic= 35;  // "0" or "1"
constexpr int kBpsCol_Somlod = 36;  // somatic log-odds (lower = more conservative)
constexpr int kBpsCol_Maxlod = 37;

// Parse a chromosome name to a numeric sort key matching GNU sort -V behavior:
// chr1..chr22 → 1..22, chrX → 23, chrY → 24, chrM → 25.
// Anything else → 1000 + first 8 chars as a stable hash-like key (for
// lexicographic ordering among unknowns).
int chrSortKey(std::string_view name) {
  // Strip "chr" prefix if present.
  std::string_view base = name;
  if (base.size() > 3 && base[0] == 'c' && base[1] == 'h' && base[2] == 'r')
    base = base.substr(3);

  if (base == "X") return 23;
  if (base == "Y") return 24;
  if (base == "M" || base == "MT") return 25;

  // Try parsing as integer.
  int val = 0;
  bool is_num = true;
  for (char c : base) {
    if (c >= '0' && c <= '9') val = val * 10 + (c - '0');
    else { is_num = false; break; }
  }
  if (is_num && val >= 1 && val <= 22) return val;

  // Unknown chromosome — use a stable ordering based on the string.
  // We want deterministic sort so use a simple djb2-ish hash that
  // preserves lexicographic ordering for short strings.
  // Actually just use 1000 + lexicographic comparison in the comparator.
  return 1000;  // all unknowns tie here; comparator breaks tie lexicographically
}

// Get the Nth tab-separated field from a line (0-based). Returns empty view
// if col is out of range.
std::string_view getField(const char* line, uint32_t len, int col) {
  const char* p = line;
  const char* end = line + len;
  int cur = 0;
  while (cur < col && p < end) {
    if (*p == '\t') ++cur;
    ++p;
  }
  if (cur < col) return {};
  const char* start = p;
  while (p < end && *p != '\t') ++p;
  return std::string_view(start, p - start);
}

// Parse an integer from a string_view. Returns 0 on failure.
int32_t parseInt(std::string_view sv) {
  int32_t val = 0;
  bool neg = false;
  size_t i = 0;
  if (!sv.empty() && sv[0] == '-') { neg = true; i = 1; }
  for (; i < sv.size(); ++i) {
    char c = sv[i];
    if (c < '0' || c > '9') break;
    val = val * 10 + (c - '0');
  }
  return neg ? -val : val;
}

// Parse a float from a string_view. Returns 0 on failure or "NA".
float parseFloat(std::string_view sv) {
  if (sv.empty() || sv == "NA" || sv == "na") return -1e30f;  // sorts last
  // Use strtof on a null-terminated copy (string_view isn't guaranteed null-term).
  char buf[32];
  size_t n = std::min(sv.size(), size_t(31));
  std::memcpy(buf, sv.data(), n);
  buf[n] = '\0';
  return std::strtof(buf, nullptr);
}

// ---------- memory-bounded line sorter (like sort(1)) ----------
//
// The bps and discordant tables used to be sorted wholly in memory (osteo7,
// 7 BAMs: 8.6M bps rows = 5.5 GB), so the table size a machine could
// postprocess was set by its RAM. TableSorter keeps rows in memory up to a
// byte budget; when the budget is reached the rows held are sorted and
// written to a temp run file (gzip level 1, beside the outputs), and drain()
// k-way merges the runs. A table under the budget never touches disk.
//
//   Key   trivially copyable sort key, computed once per row
//   Less  bool(const Key&, std::string_view, const Key&, std::string_view),
//         a strict TOTAL order (tie-break on the line bytes), so the merged
//         order is the same whatever the budget
//
// A row may be a key with an empty line (fixed-size records).

// Budget for one table sort, bytes. --table-mem / SVABA_TABLE_MEM; 0 = auto
// (40% of MemAvailable, at least 256 MB; 2 GB when /proc/meminfo is absent).
size_t g_table_mem_bytes = 0;

size_t parseMemSize(const std::string& s) {
  char* end = nullptr;
  const double num = std::strtod(s.c_str(), &end);
  if (end == s.c_str() || num < 0) return 0;
  double mult = 1.0;
  switch (std::toupper(static_cast<unsigned char>(*end))) {
    case 'K': mult = 1024.0; break;
    case 'M': mult = 1024.0 * 1024; break;
    case 'G': mult = 1024.0 * 1024 * 1024; break;
    default: break;
  }
  return static_cast<size_t>(num * mult);
}

size_t tableMemBudget() {
  if (g_table_mem_bytes > 0) return g_table_mem_bytes;
  if (const char* e = std::getenv("SVABA_TABLE_MEM")) {
    const size_t v = parseMemSize(e);
    if (v > 0) return v;
  }
  const long long kb = svabaUtils::memInfoKb("MemAvailable");
  if (kb <= 0) return size_t(2) << 30;
  return std::max<size_t>(size_t(256) << 20, static_cast<size_t>(kb) * 1024 * 2 / 5);
}

std::string memSizeStr(size_t bytes) {
  std::ostringstream o;
  if (bytes >= (size_t(1) << 30)) o << std::fixed << std::setprecision(1) << bytes / double(size_t(1) << 30) << " GB";
  else                            o << bytes / (1024 * 1024) << " MB";
  return o.str();
}

template <class Key, class Less>
class TableSorter {
 public:
  TableSorter(std::string tmp_prefix, size_t budget, Less less)
      : prefix_(std::move(tmp_prefix)), budget_(std::max<size_t>(budget, 64 << 10)),
        block_size_(std::min<size_t>(size_t(32) << 20, std::max<size_t>(budget_ / 8, 4 << 10))),
        less_(less) {}
  ~TableSorter() { removeRuns(); }
  TableSorter(const TableSorter&) = delete;
  TableSorter& operator=(const TableSorter&) = delete;

  void add(const Key& key, std::string_view line) {
    if (bytes_ + line.size() + sizeof(Item) > budget_ && !items_.empty()) spill();
    char* dst = alloc(line.size());
    if (!line.empty()) std::memcpy(dst, line.data(), line.size());
    if (items_.size() == items_.capacity()) {
      // double, but never let the item array alone outgrow the budget
      const size_t max_items = std::max<size_t>(budget_ / sizeof(Item), 16);
      size_t cap = items_.capacity() ? items_.capacity() * 2 : 256;
      cap = std::max(std::min(cap, max_items), items_.capacity() + 16);
      bytes_ += (cap - items_.capacity()) * sizeof(Item);
      items_.reserve(cap);
    }
    items_.push_back({key, dst, static_cast<uint32_t>(line.size())});
    ++n_;
  }

  size_t size() const { return n_; }
  size_t runs() const { return runs_.size(); }

  // Visit every row in sorted order: fn(const Key&, std::string_view line).
  // Call once; the rows are released as it goes.
  template <class F>
  void drain(F&& fn) {
    if (runs_.empty()) {
      sortItems();
      for (const auto& it : items_) fn(it.key, std::string_view(it.ptr, it.len));
      release();
      return;
    }
    if (!items_.empty()) spill();
    release();

    struct Cursor {
      gzFile f = nullptr;
      Key key{};
      std::string line;
      bool next() {
        uint32_t len = 0;
        const int got = gzread(f, &key, sizeof(Key));
        if (got == 0) return false;
        if (got != static_cast<int>(sizeof(Key)) ||
            gzread(f, &len, sizeof(len)) != static_cast<int>(sizeof(len)))
          throw std::runtime_error("table sort: truncated run file");
        line.resize(len);
        if (len && gzread(f, line.data(), len) != static_cast<int>(len))
          throw std::runtime_error("table sort: truncated run file");
        return true;
      }
    };
    std::vector<Cursor> cur(runs_.size());
    struct Closer {
      std::vector<Cursor>& c;
      ~Closer() { for (auto& x : c) if (x.f) gzclose(x.f); }
    } closer{cur};
    // min-heap of run indices by current row
    auto after = [&](size_t a, size_t b) {
      return less_(cur[b].key, cur[b].line, cur[a].key, cur[a].line);
    };
    std::vector<size_t> heap;
    for (size_t i = 0; i < runs_.size(); ++i) {
      cur[i].f = gzopen(runs_[i].c_str(), "rb");
      if (!cur[i].f) throw std::runtime_error("table sort: cannot reopen " + runs_[i]);
      gzbuffer(cur[i].f, 256 * 1024);
      if (cur[i].next()) heap.push_back(i);
    }
    std::make_heap(heap.begin(), heap.end(), after);
    while (!heap.empty()) {
      std::pop_heap(heap.begin(), heap.end(), after);
      const size_t i = heap.back();
      fn(cur[i].key, std::string_view(cur[i].line));
      if (cur[i].next()) std::push_heap(heap.begin(), heap.end(), after);
      else heap.pop_back();
    }
    for (auto& x : cur) if (x.f) { gzclose(x.f); x.f = nullptr; }
    removeRuns();
  }

 private:
  struct Item { Key key; const char* ptr; uint32_t len; };

  char* alloc(size_t n) {
    if (n == 0) return nullptr;
    if (n > block_size_) {                      // oversize line: its own block
      big_blocks_.emplace_back(new char[n]);
      bytes_ += n;
      return big_blocks_.back().get();
    }
    if (!active_ || block_used_ + n > block_size_) {
      blocks_.emplace_back(new char[block_size_]);
      active_ = blocks_.back().get();
      block_used_ = 0;
      bytes_ += block_size_;
    }
    char* p = active_ + block_used_;
    block_used_ += n;
    return p;
  }

  void sortItems() {
    std::sort(items_.begin(), items_.end(), [&](const Item& a, const Item& b) {
      return less_(a.key, std::string_view(a.ptr, a.len), b.key, std::string_view(b.ptr, b.len));
    });
  }

  void spill() {
    if (runs_.size() >= 1000)
      throw std::runtime_error("table sort: more than 1000 temp runs; raise --table-mem");
    sortItems();
    const std::string path = prefix_ + ".run" + std::to_string(runs_.size()) + ".tmp.gz";
    gzFile f = gzopen(path.c_str(), "wb1");
    if (!f) throw std::runtime_error("table sort: cannot write " + path);
    runs_.push_back(path);
    gzbuffer(f, 256 * 1024);
    bool ok = true;
    for (const auto& it : items_) {
      ok = ok && gzwrite(f, &it.key, sizeof(Key)) == static_cast<int>(sizeof(Key));
      ok = ok && gzwrite(f, &it.len, sizeof(it.len)) == static_cast<int>(sizeof(it.len));
      if (it.len) ok = ok && gzwrite(f, it.ptr, it.len) == static_cast<int>(it.len);
    }
    if (gzclose(f) != Z_OK || !ok)
      throw std::runtime_error("table sort: write failed (disk full?): " + path);
    release();
  }

  void release() {
    std::vector<Item>().swap(items_);
    blocks_.clear();
    big_blocks_.clear();
    active_ = nullptr;
    block_used_ = 0;
    bytes_ = 0;
  }

  void removeRuns() {
    for (const auto& r : runs_) std::remove(r.c_str());
    runs_.clear();
  }

  std::string prefix_;
  size_t budget_, block_size_;
  Less less_;
  std::vector<Item> items_;
  std::vector<std::unique_ptr<char[]>> blocks_, big_blocks_;
  char* active_ = nullptr;
  size_t block_used_ = 0, bytes_ = 0, n_ = 0;
  std::vector<std::string> runs_;
};

// Reads lines of a gzip or plain text file (no trailing newline / CR).
class LineReader {
 public:
  explicit LineReader(const std::string& path) : buf_(1 << 16) {
    gz_ = gzopen(path.c_str(), "rb");       // zlib reads plain files too
    if (!gz_) throw std::runtime_error("cannot open " + path);
    gzbuffer(gz_, 256 * 1024);
  }
  ~LineReader() { if (gz_) gzclose(gz_); }
  bool next(std::string& out) {
    out.clear();
    while (gzgets(gz_, buf_.data(), static_cast<int>(buf_.size()))) {
      out.append(buf_.data());
      if (!out.empty() && out.back() == '\n') {
        out.pop_back();
        if (!out.empty() && out.back() == '\r') out.pop_back();
        return true;
      }
    }
    return !out.empty();
  }
 private:
  gzFile gz_ = nullptr;
  std::vector<char> buf_;
};

void gzPutLine(gzFile f, std::string_view line, const std::string& what) {
  if ((!line.empty() &&
       gzwrite(f, line.data(), static_cast<unsigned>(line.size())) != static_cast<int>(line.size())) ||
      gzwrite(f, "\n", 1) != 1)
    throw std::runtime_error(what + ": write failed (disk full?)");
}

// bps sort key: chr1(V asc), pos1, strand1, chr2(V asc), pos2, strand2,
// maxlod(desc), then the raw line bytes.
struct BpsKey {
  int32_t chr1_key;    // chrSortKey(chr1)
  int32_t pos1;
  int32_t chr2_key;
  int32_t pos2;
  float   maxlod;
  char    strand1;
  char    strand2;
};

BpsKey makeBpsKey(std::string_view line) {
  const char* d = line.data();
  const uint32_t n = static_cast<uint32_t>(line.size());
  BpsKey k{};
  k.chr1_key = chrSortKey(getField(d, n, kBpsCol_Chr1));
  k.pos1     = parseInt(getField(d, n, kBpsCol_Pos1));
  const auto s1 = getField(d, n, kBpsCol_Strand1);
  k.strand1  = s1.empty() ? '+' : s1[0];
  k.chr2_key = chrSortKey(getField(d, n, kBpsCol_Chr2));
  k.pos2     = parseInt(getField(d, n, kBpsCol_Pos2));
  const auto s2 = getField(d, n, kBpsCol_Strand2);
  k.strand2  = s2.empty() ? '+' : s2[0];
  k.maxlod   = parseFloat(getField(d, n, kBpsCol_Maxlod));
  return k;
}

struct BpsLess {
  bool operator()(const BpsKey& a, std::string_view la,
                  const BpsKey& b, std::string_view lb) const {
    if (a.chr1_key != b.chr1_key) return a.chr1_key < b.chr1_key;
    // Unknown chromosomes all share key 1000: order them by name.
    if (a.chr1_key >= 1000) {
      const auto na = getField(la.data(), static_cast<uint32_t>(la.size()), kBpsCol_Chr1);
      const auto nb = getField(lb.data(), static_cast<uint32_t>(lb.size()), kBpsCol_Chr1);
      if (na != nb) return na < nb;
    }
    if (a.pos1 != b.pos1) return a.pos1 < b.pos1;
    if (a.strand1 != b.strand1) return a.strand1 < b.strand1;
    if (a.chr2_key != b.chr2_key) return a.chr2_key < b.chr2_key;
    if (a.chr2_key >= 1000) {
      const auto na = getField(la.data(), static_cast<uint32_t>(la.size()), kBpsCol_Chr2);
      const auto nb = getField(lb.data(), static_cast<uint32_t>(lb.size()), kBpsCol_Chr2);
      if (na != nb) return na < nb;
    }
    if (a.pos2 != b.pos2) return a.pos2 < b.pos2;
    if (a.strand2 != b.strand2) return a.strand2 < b.strand2;
    // maxlod descending (so highest comes first within same breakpoint pair).
    if (a.maxlod != b.maxlod) return a.maxlod > b.maxlod;
    // Final total-order tie-break on the raw line bytes: equal-key rows arrive
    // in worker-thread-emission order (nondeterministic at -p>1), and the
    // run-file merge needs a total order to reproduce the in-memory result.
    const size_t m = std::min(la.size(), lb.size());
    const int c = m ? std::memcmp(la.data(), lb.data(), m) : 0;
    if (c != 0) return c < 0;
    return la.size() < lb.size();
  }
};

// One row's entry in the winner selection: the breakpoint pair, canonical
// (lesser breakend first) so that reciprocal A/B and B/A rows share a key,
// and what decides the winner. `ordinal` is the row's rank in sorted order.
struct BpsPairRec {
  int32_t  chr_a_key, pos_a, chr_b_key, pos_b;
  char     strand_a, strand_b;
  bool     pass;
  float    maxlod, somlod;
  uint64_t ordinal;
};

// By pair, then best row first: PASS, higher maxlod, lower somlod, earlier
// in sorted order.
struct BpsPairLess {
  static bool samePair(const BpsPairRec& a, const BpsPairRec& b) {
    return a.chr_a_key == b.chr_a_key && a.pos_a == b.pos_a && a.strand_a == b.strand_a &&
           a.chr_b_key == b.chr_b_key && a.pos_b == b.pos_b && a.strand_b == b.strand_b;
  }
  bool operator()(const BpsPairRec& a, std::string_view,
                  const BpsPairRec& b, std::string_view) const {
    if (a.chr_a_key != b.chr_a_key) return a.chr_a_key < b.chr_a_key;
    if (a.pos_a != b.pos_a) return a.pos_a < b.pos_a;
    if (a.strand_a != b.strand_a) return a.strand_a < b.strand_a;
    if (a.chr_b_key != b.chr_b_key) return a.chr_b_key < b.chr_b_key;
    if (a.pos_b != b.pos_b) return a.pos_b < b.pos_b;
    if (a.strand_b != b.strand_b) return a.strand_b < b.strand_b;
    if (a.pass != b.pass) return a.pass;
    if (a.maxlod != b.maxlod) return a.maxlod > b.maxlod;
    if (a.somlod != b.somlod) return a.somlod < b.somlod;
    return a.ordinal < b.ordinal;
  }
};

// Main bps sort/dedup/filter. Returns number of data lines processed.
// Writes up to 4 output files:
//   ${id}.bps.sorted.txt.gz
//   ${id}.bps.sorted.dedup.txt.gz
//   ${id}.bps.sorted.dedup.pass.txt.gz
//   ${id}.bps.sorted.dedup.pass.somatic.txt.gz
// Populates pass_cnames / som_cnames with cnames of PASS / PASS+somatic
// winners (for downstream r2c filtering).
//
// Memory is bounded by the table budget (tableMemBudget), not the table:
//   1. rows -> TableSorter (spills sorted runs to temp files past the budget)
//   2. merged rows -> .bps.sorted.txt.gz; one BpsPairRec per row -> a second
//      TableSorter
//   3. pair records, sorted: the first of each pair is its winner -> one bit
//      per row
//   4. .bps.sorted.txt.gz is read back; winners -> dedup / pass / somatic
size_t sortDedupFilterBps(const std::string& id, int verbose, double sv_maxlod,
                          double indel_maxlod,
                          std::unordered_set<std::string>& pass_cnames,
                          std::unordered_set<std::string>& som_cnames) {
  // Find the input: try .bps.txt.gz first, then .bps.txt
  const std::string gz_path  = id + ".bps.txt.gz";
  const std::string txt_path = id + ".bps.txt";

  std::string in_path;
  if (fileExists(gz_path))       in_path = gz_path;
  else if (fileExists(txt_path)) in_path = txt_path;
  else {
    if (verbose >= 1)
      logLine("[bps] skipping: neither ", gz_path, " nor ", txt_path, " found");
    return 0;
  }

  const size_t budget = tableMemBudget();
  logLine("[bps] sort + dedup + filter: ", in_path, " (memory budget ", memSizeStr(budget), ")");
  const auto t0 = std::chrono::steady_clock::now();

  const std::string out_sorted  = id + ".bps.sorted.txt.gz";
  const std::string out_dedup   = id + ".bps.sorted.dedup.txt.gz";
  const std::string out_pass    = id + ".bps.sorted.dedup.pass.txt.gz";
  const std::string out_som     = id + ".bps.sorted.dedup.pass.somatic.txt.gz";

  // --- Step 1: read, sort (in memory or as runs on disk) -------------------
  std::string header_line;
  size_t n_lines = 0;
  TableSorter<BpsKey, BpsLess> sorter(id + ".postprocess.bps", budget, BpsLess{});
  {
    LineReader in(in_path);
    std::string line;
    while (in.next(line)) {
      // Header line (starts with #) — save and skip.
      if (n_lines == 0 && !line.empty() && line[0] == '#') {
        header_line = line;
        continue;
      }
      ++n_lines;
      if ((n_lines & 0xFFFF) == 0)
        svabaUtils::requireMemHeadroom("svaba postprocess (bps sort)", n_lines);
      sorter.add(makeBpsKey(line), line);
    }
  }
  if (verbose >= 1) {
    if (sorter.runs() == 0)
      logLine("[bps] loaded ", n_lines, " data lines; sorting in memory");
    else
      logLine("[bps] loaded ", n_lines, " data lines; over the memory budget, sorting via ",
              sorter.runs() + 1, " temp runs (", id, ".postprocess.bps.run*.tmp.gz)");
  }

  // --- Step 2: sorted output + one pair record per row ---------------------
  // Dedup keeps one representative per breakpoint PAIR, canonicalized so
  // that AB == BA. An SV at chr1:100+ ↔ chr5:900- can be emitted from two
  // overlapping assembly windows with the breakends in either order:
  //   row A: chr1 100 + chr5 900 -
  //   row B: chr5 900 - chr1 100 +
  // (not adjacent in sorted order). The representative is:
  //   1. a PASS row beats any non-PASS row;
  //   2. then the higher maxlod (the window that saw the most evidence);
  //   3. then the lower somlod (conservative tie-break on somatic status);
  //   4. then the row that sorts first.
  // This used to be "lowest somlod wins" regardless of confidence, which let
  // a filtered duplicate (BLACKLIST/LOWMAPQ/... from a neighbouring window,
  // or an NA somlod, which parses to -1e30) displace the PASS somatic copy of
  // the same junction — dropping true calls from the dedup/pass outputs.
  auto writeHeader = [&](gzFile f, const std::string& what) {
    if (!header_line.empty()) gzPutLine(f, header_line, what);
  };

  TableSorter<BpsPairRec, BpsPairLess> pairs(id + ".postprocess.bpspair", budget, BpsPairLess{});
  {
    gzFile gz_sorted = gzopen(out_sorted.c_str(), "wb");
    if (!gz_sorted) throw std::runtime_error("bps: cannot open " + out_sorted);
    struct Guard { gzFile& f; ~Guard() { if (f) gzclose(f); } } guard{gz_sorted};
    writeHeader(gz_sorted, out_sorted);
    uint64_t ordinal = 0;
    sorter.drain([&](const BpsKey& k, std::string_view line) {
      gzPutLine(gz_sorted, line, out_sorted);
      const char* d = line.data();
      const uint32_t n = static_cast<uint32_t>(line.size());
      bool swap;
      if (k.chr1_key != k.chr2_key) swap = k.chr1_key > k.chr2_key;
      else if (k.pos1 != k.pos2)    swap = k.pos1 > k.pos2;
      else                          swap = k.strand1 > k.strand2;
      BpsPairRec r{};
      if (!swap) { r.chr_a_key = k.chr1_key; r.pos_a = k.pos1; r.strand_a = k.strand1;
                   r.chr_b_key = k.chr2_key; r.pos_b = k.pos2; r.strand_b = k.strand2; }
      else       { r.chr_a_key = k.chr2_key; r.pos_a = k.pos2; r.strand_a = k.strand2;
                   r.chr_b_key = k.chr1_key; r.pos_b = k.pos1; r.strand_b = k.strand1; }
      r.pass    = (getField(d, n, kBpsCol_Conf) == "PASS");
      r.maxlod  = k.maxlod;
      r.somlod  = parseFloat(getField(d, n, kBpsCol_Somlod));
      r.ordinal = ordinal++;
      pairs.add(r, std::string_view());
    });
    const int rc = gzclose(gz_sorted);
    gz_sorted = nullptr;
    if (rc != Z_OK) throw std::runtime_error("bps: write failed (disk full?): " + out_sorted);
  }

  // --- Step 3: winners ------------------------------------------------------
  std::vector<bool> is_winner(n_lines, false);
  size_t n_pairs = 0;
  {
    BpsPairRec prev{};
    bool have_prev = false;
    pairs.drain([&](const BpsPairRec& r, std::string_view) {
      if (!have_prev || !BpsPairLess::samePair(prev, r)) {
        is_winner[r.ordinal] = true;
        ++n_pairs;
      }
      prev = r;
      have_prev = true;
    });
  }
  if (verbose >= 1)
    logLine("[bps] dedup: ", n_lines, " rows -> ", n_pairs,
            " unique canonical pairs (PASS > maxlod > -somlod selection)");

  // --- Step 4: dedup / pass / somatic from the sorted file -----------------
  gzFile gz_dedup = gzopen(out_dedup.c_str(), "wb");
  gzFile gz_pass  = gzopen(out_pass.c_str(),  "wb");
  gzFile gz_som   = gzopen(out_som.c_str(),   "wb");
  struct Guard3 {
    gzFile &a, &b, &c;
    ~Guard3() { if (a) gzclose(a); if (b) gzclose(b); if (c) gzclose(c); }
  } guard3{gz_dedup, gz_pass, gz_som};
  if (!gz_dedup || !gz_pass || !gz_som)
    throw std::runtime_error("bps: cannot open one or more output gz files");
  writeHeader(gz_dedup, out_dedup);
  writeHeader(gz_pass, out_pass);
  writeHeader(gz_som, out_som);

  size_t n_sorted = 0, n_dedup = 0, n_pass = 0, n_som = 0, n_sv_lowlod = 0, n_indel_lowlod = 0;
  {
    LineReader in(out_sorted);
    std::string line;
    bool first = true;
    while (in.next(line)) {
      if (first) {
        first = false;
        if (!header_line.empty()) continue;   // the header written above
      }
      const size_t i = n_sorted++;
      if (i >= is_winner.size())
        throw std::runtime_error("bps: " + out_sorted + " changed while it was being read");
      if (!is_winner[i]) continue;

      const char* line_ptr = line.data();
      const uint32_t line_len = static_cast<uint32_t>(line.size());

      gzPutLine(gz_dedup, line, out_dedup);
      ++n_dedup;

      if (getField(line_ptr, line_len, kBpsCol_Conf) != "PASS")
        continue;

      // SV maxlod floor for the final call set (see Opts::sv_maxlod). NA
      // maxlod parses to -1e30, so it falls below any cutoff.
      // The same floor for indels, with its own cutoff (indel_maxlod).
      {
        const double ml = parseFloat(getField(line_ptr, line_len, kBpsCol_Maxlod));
        const bool is_indel = getField(line_ptr, line_len, kBpsCol_Type) == "INDEL";
        if (!is_indel && ml < sv_maxlod) { ++n_sv_lowlod; continue; }
        if (is_indel && ml < indel_maxlod) { ++n_indel_lowlod; continue; }
      }

      gzPutLine(gz_pass, line, out_pass);
      ++n_pass;

      // Collect cname for r2c filtering.
      auto cname = getField(line_ptr, line_len, kBpsCol_Cname);
      if (!cname.empty())
        pass_cnames.emplace(cname);

      if (getField(line_ptr, line_len, kBpsCol_Somatic) == "1") {
        gzPutLine(gz_som, line, out_som);
        ++n_som;
        if (!cname.empty())
          som_cnames.emplace(cname);
      }
    }
  }
  if (n_sorted != n_lines)
    throw std::runtime_error("bps: " + out_sorted + " has " + std::to_string(n_sorted) +
                             " rows, expected " + std::to_string(n_lines));
  {
    const int r1 = gzclose(gz_dedup); gz_dedup = nullptr;
    const int r2 = gzclose(gz_pass);  gz_pass  = nullptr;
    const int r3 = gzclose(gz_som);   gz_som   = nullptr;
    if (r1 != Z_OK || r2 != Z_OK || r3 != Z_OK)
      throw std::runtime_error("bps: write failed (disk full?) on a dedup/pass/somatic file");
  }

  const double elapsed = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - t0).count();
  logLine("[bps] done in ", std::fixed, std::setprecision(1), elapsed, "s: ",
          n_sorted, " sorted, ", n_dedup, " dedup, ",
          n_pass, " pass, ", n_som, " somatic (", n_sv_lowlod,
          " PASS SVs held out of pass files by --sv-maxlod ", sv_maxlod, ", ",
          n_indel_lowlod, " PASS indels by --indel-maxlod ", indel_maxlod, ")");

  return n_lines;
}

// ---------- discordant.txt.gz: one row per cluster id, sorted ----------
//
// `svaba run` writes every window's discordant clusters, and the same cluster
// (same id) is often formed by several windows, each with the read counts it
// saw. Keep exactly one row per id -- the one with the most reads (tcount +
// ncount), ties broken by the full line bytes -- and sort by coordinate, so
// the file is identical across runs and -p, and every bps `disc_cluster` id
// joins to one row. Idempotent: a deduplicated, sorted file maps to itself.
// Columns (DiscordantCluster::header): 0 chr1 1 pos1 2 strand1 3 chr2 4 pos2
// 5 strand2 6 tcount 7 ncount ... 13 id.
//
// Two memory-bounded sorts (TableSorter): by (id, reads desc, line) to pick
// each id's row, then those rows by coordinate.
struct DiscIdKey { uint32_t id_off, id_len; long reads; };
struct DiscIdLess {
  bool operator()(const DiscIdKey& a, std::string_view la,
                  const DiscIdKey& b, std::string_view lb) const {
    const std::string_view ia = la.substr(a.id_off, a.id_len), ib = lb.substr(b.id_off, b.id_len);
    if (ia != ib) return ia < ib;
    if (a.reads != b.reads) return a.reads > b.reads;
    return la < lb;
  }
};
struct DiscPosKey { int c1; long p1; int c2; long p2; char s1, s2; };
struct DiscPosLess {
  bool operator()(const DiscPosKey& a, std::string_view la,
                  const DiscPosKey& b, std::string_view lb) const {
    if (a.c1 != b.c1) return a.c1 < b.c1;
    if (a.p1 != b.p1) return a.p1 < b.p1;
    if (a.s1 != b.s1) return a.s1 < b.s1;
    if (a.c2 != b.c2) return a.c2 < b.c2;
    if (a.p2 != b.p2) return a.p2 < b.p2;
    if (a.s2 != b.s2) return a.s2 < b.s2;
    return la < lb;            // total order: unknown contigs share a key
  }
};

size_t sortDedupDiscordant(const std::string& id, int verbose) {
  const std::string path = id + ".discordant.txt.gz";
  if (!fileExists(path)) {
    if (verbose >= 1) logLine("[discordant] skipping: ", path, " not found");
    return 0;
  }
  const auto t0 = std::chrono::steady_clock::now();
  // the two sorters hold rows at the same time while the first is drained
  const size_t budget = tableMemBudget() / 2;

  auto split = [](std::string_view line, std::string_view* f, int want) {
    size_t start = 0;
    int nf = 0;
    for (size_t i = 0; i <= line.size() && nf < want; ++i)
      if (i == line.size() || line[i] == '\t') {
        f[nf++] = line.substr(start, i - start);
        start = i + 1;
      }
    return nf;
  };

  std::string header, line;
  size_t n_in = 0;
  TableSorter<DiscIdKey, DiscIdLess> by_id(id + ".postprocess.discid", budget, DiscIdLess{});
  {
    LineReader in(path);
    bool first = true;
    while (in.next(line)) {
      if (line.empty()) continue;
      if (first) {
        first = false;
        if (line.rfind("chr1\tpos1\t", 0) == 0) { header = line; continue; }
      }
      ++n_in;
      if ((n_in & 0xFFFF) == 0)
        svabaUtils::requireMemHeadroom("svaba postprocess (discordant table)", n_in);
      std::string_view f[14];
      if (split(line, f, 14) < 14) continue;   // malformed: drop
      const long reads = std::atol(std::string(f[6]).c_str()) + std::atol(std::string(f[7]).c_str());
      by_id.add({static_cast<uint32_t>(f[13].data() - line.data()),
                 static_cast<uint32_t>(f[13].size()), reads}, line);
    }
  }
  const size_t id_runs = by_id.runs();

  TableSorter<DiscPosKey, DiscPosLess> by_pos(id + ".postprocess.discpos", budget, DiscPosLess{});
  {
    std::string prev_id;
    bool have_prev = false;
    by_id.drain([&](const DiscIdKey& k, std::string_view l) {
      const std::string_view cid = l.substr(k.id_off, k.id_len);
      if (have_prev && cid == prev_id) return;   // not this id's best row
      prev_id.assign(cid);
      have_prev = true;
      std::string_view f[6];
      split(l, f, 6);
      by_pos.add({chrSortKey(f[0]), std::atol(std::string(f[1]).c_str()),
                  chrSortKey(f[3]), std::atol(std::string(f[4]).c_str()),
                  f[2].empty() ? '.' : f[2][0], f[5].empty() ? '.' : f[5][0]}, l);
    });
  }
  const size_t n_out = by_pos.size();
  if (verbose >= 1 && (id_runs || by_pos.runs()))
    logLine("[discordant] over the memory budget (", memSizeStr(budget * 2),
            "); sorted via temp runs (", id, ".postprocess.disc*.run*.tmp.gz)");

  const std::string tmp = path + ".postprocess.tmp.gz";
  gzFile out = gzopen(tmp.c_str(), "wb");
  if (!out) throw std::runtime_error("discordant: cannot open " + tmp);
  try {
    if (!header.empty()) gzPutLine(out, header, tmp);
    by_pos.drain([&](const DiscPosKey&, std::string_view l) { gzPutLine(out, l, tmp); });
  } catch (...) {
    gzclose(out);
    std::remove(tmp.c_str());
    throw;
  }
  if (gzclose(out) != Z_OK) {
    std::remove(tmp.c_str());
    throw std::runtime_error("discordant: write failed (disk full?): " + tmp);
  }
  if (std::rename(tmp.c_str(), path.c_str()) != 0) {
    std::remove(tmp.c_str());
    throw std::runtime_error("discordant: cannot rename " + tmp + " -> " + path);
  }
  const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  logLine("[discordant] one row per cluster id, sorted in ", std::fixed, std::setprecision(1), elapsed,
          "s: ", n_in, " rows -> ", n_out, " clusters");
  return n_out;
}

// ---------- r2c.db PASS / somatic flagging ----------
//
// Replaces the old TSV-era filterR2c, which produced two derived files
// (${id}.r2c.pass.txt.gz / ${id}.r2c.pass.somatic.txt.gz). In the v4
// SQLite world we don't need separate output files — the merged
// ${id}.r2c.db gets a small `pass_cnames` lookup table containing
// every cname that passed Phase 3's bps.txt.gz filtering, with a
// boolean `somatic` column. Downstream queries get filtering for free:
//
//   SELECT r.* FROM reads r JOIN pass_cnames p USING(cname);
//   SELECT r.* FROM reads r JOIN pass_cnames p USING(cname) WHERE p.somatic = 1;
//
// This is much smaller than the redundant filtered files (one ~50-byte
// row per pass cname vs. potentially gigabytes of duplicated rows) and
// strictly more powerful — viewers and CLI users can filter on any
// arbitrary predicate, not just the two we anticipated upfront.

size_t filterR2c(const std::string& id,
                 const std::unordered_set<std::string>& pass_cnames,
                 const std::unordered_set<std::string>& som_cnames,
                 int verbose) {
  if (!R2CDatabase::available()) {
    if (verbose >= 2)
      logLine("[r2c] pass_cnames stamp skipped: svaba built without sqlite3");
    return 0;
  }

  const std::string db_path = id + ".r2c.db";
  if (!fileExists(db_path)) {
    if (verbose >= 1)
      logLine("[r2c] skipping pass_cnames stamp: ", db_path, " not found");
    return 0;
  }

  if (pass_cnames.empty()) {
    if (verbose >= 1)
      logLine("[r2c] skipping pass_cnames stamp: no PASS cnames");
    return 0;
  }

  logLine("[r2c] stamping pass_cnames into ", db_path, " (",
          pass_cnames.size(), " PASS cnames, ",
          som_cnames.size(), " somatic cnames)");
  const auto t0 = std::chrono::steady_clock::now();

  // R2CDatabase::stamp_pass_cnames does the SQL work directly, keeping
  // raw sqlite3 calls confined to R2CDatabase.cpp. This module then
  // doesn't need to include sqlite3.h, which keeps the build clean
  // when SVABA_HAS_SQLITE3 isn't defined.
  R2CDatabase::stamp_pass_cnames(db_path, pass_cnames, som_cnames);

  const double elapsed = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - t0).count();
  logLine("[r2c] pass_cnames stamped in ",
          std::fixed, std::setprecision(1), elapsed, "s (",
          pass_cnames.size(), " entries)");
  return pass_cnames.size();
}

// ---------- @PG stamping ----------
//
// Every final BAM produced by `svaba postprocess` gets a new @PG line stamped
// onto its header so downstream tools (and humans) can tell at a glance that
// postprocess ran and with what arguments. The line chains onto the existing
// @PG chain via PP: so samtools' `--pg` resolution keeps working.
//
// Conventions:
//   ID: "svaba_postprocess" (or ".1", ".2", ... if already present — IDs must
//       be unique within a header)
//   PN: "svaba"
//   VN: SVABA_VERSION
//   CL: the original argv reassembled, with "svaba " prepended so the CL
//       matches what the user actually typed
//   PP: the tail of the existing PG chain (the ID that is nobody's PP pointer)

struct PgChainInfo {
  std::vector<std::string> ids;   // all @PG IDs, in file order
  std::string              tail;  // ID that is nobody else's PP (or "" if none)
};

PgChainInfo scanPgChain(const std::string& hdr_text) {
  PgChainInfo info;
  std::set<std::string> is_pp_target;
  std::istringstream iss(hdr_text);
  std::string line;
  while (std::getline(iss, line)) {
    if (line.rfind("@PG\t", 0) != 0) continue;
    std::string id, pp;
    std::istringstream ls(line);
    std::string field;
    while (std::getline(ls, field, '\t')) {
      if      (field.rfind("ID:", 0) == 0) id = field.substr(3);
      else if (field.rfind("PP:", 0) == 0) pp = field.substr(3);
    }
    if (!id.empty()) info.ids.push_back(id);
    if (!pp.empty()) is_pp_target.insert(pp);
  }
  // Tail = an ID that no one else's PP points at. If multiple, take the last
  // one in file order — matches what samtools reheader/markdup do in practice.
  for (const auto& id : info.ids) {
    if (is_pp_target.find(id) == is_pp_target.end()) info.tail = id;
  }
  return info;
}

// Idempotency check: has *any* svaba_postprocess @PG line (including
// uniquified variants svaba_postprocess.1, .2, ...) already been stamped
// onto this header? Used to auto-skip the dedup/reheader phase on
// re-runs so `scripts/svaba_postprocess.sh` is safely rerunnable.
//
// Matches both the bare "svaba_postprocess" ID emitted on the first run
// and the "svaba_postprocess.<n>" variants uniquifyId() would produce if
// the user deliberately runs postprocess twice in a row. Either form
// means "dedup+PG-stamp has already happened at least once."
bool hasSvabaPostprocessPg(const std::string& hdr_text) {
  const PgChainInfo info = scanPgChain(hdr_text);
  for (const auto& id : info.ids) {
    if (id == "svaba_postprocess") return true;
    if (id.rfind("svaba_postprocess.", 0) == 0) return true;
  }
  return false;
}

std::string uniquifyId(const std::string& base,
                       const std::vector<std::string>& existing) {
  auto has = [&](const std::string& s) {
    return std::find(existing.begin(), existing.end(), s) != existing.end();
  };
  if (!has(base)) return base;
  for (int i = 1; i < 10000; ++i) {
    std::string cand = base + "." + std::to_string(i);
    if (!has(cand)) return cand;
  }
  return base + ".new";  // extremely unreachable fallback
}

// Strip tab/newline/CR from a value so it can't break @PG line structure.
std::string sanitizeHeaderValue(const std::string& s) {
  std::string out;
  out.reserve(s.size());
  for (char c : s) {
    if (c == '\t') out.push_back(' ');
    else if (c == '\n' || c == '\r') continue;
    else out.push_back(c);
  }
  return out;
}

// Append a single @PG line to hdr_text. Does not otherwise touch the header.
std::string appendSvabaPostprocessPg(const std::string& hdr_text,
                                     const std::string& cl) {
  const PgChainInfo info = scanPgChain(hdr_text);
  const std::string id   = uniquifyId("svaba_postprocess", info.ids);
  const std::string vn   = SVABA_VERSION;
  const std::string cl_s = sanitizeHeaderValue(cl);

  std::string line = "@PG\tID:" + id + "\tPN:svaba\tVN:" + vn + "\tCL:" + cl_s;
  if (!info.tail.empty()) line += "\tPP:" + info.tail;
  line.push_back('\n');

  std::string out = hdr_text;
  if (!out.empty() && out.back() != '\n') out.push_back('\n');
  out += line;
  return out;
}

// Build a new SeqLib::BamHeader with our @PG line appended onto `src`.
SeqLib::BamHeader stampedHeader(const SeqLib::BamHeader& src,
                                const std::string& cl) {
  return SeqLib::BamHeader(appendSvabaPostprocessPg(src.AsString(), cl));
}

// Read the header of `bam` (without walking records) and return it as a
// SeqLib::BamHeader. The BamReader is closed on scope exit.
SeqLib::BamHeader readHeaderOnly(const std::string& bam) {
  SeqLib::BamReader r;
  { SuppressStderr quiet;
    if (!r.Open(bam))
      throw std::runtime_error("reheader: cannot open " + bam);
  }
  return r.Header();
}

// Return true iff the BAM's header declares it coordinate-sorted via an
// @HD line with SO:coordinate. Samtools, SeqLib, and bwa all emit that
// form when producing a sorted BAM, so a simple substring check on the
// first @HD line is sufficient.
//
// Used by processSuffix() to short-circuit the sort step when it would be
// a no-op — lets the user rerun postprocess on already-sorted inputs
// without paying the sort cost again (e.g. after a --skip-dedup rerun).
//
// Errors (can't open, no @HD at all, @HD without SO:) conservatively
// return false so we fall through to running sort, which will produce a
// correct result regardless.
bool isCoordinateSorted(const std::string& bam) {
  try {
    const SeqLib::BamHeader h = readHeaderOnly(bam);
    const std::string text = h.AsString();
    std::istringstream iss(text);
    std::string line;
    while (std::getline(iss, line)) {
      if (line.rfind("@HD\t", 0) == 0) {
        // @HD line found; check for the SO:coordinate tag. Tags are
        // tab-separated, any order — a plain substring search on the
        // line is accurate enough because "SO:coordinate" can't appear
        // as a substring of any other valid @HD tag value.
        return line.find("SO:coordinate") != std::string::npos;
      }
      // @HD, if present, is required to be the first header line. If
      // the first non-empty line isn't @HD we can stop looking.
      if (!line.empty() && line[0] == '@') break;
    }
  } catch (...) {
    // header unreadable — let the sort step run and produce its own
    // error with better context.
  }
  return false;
}

// Use `samtools reheader` to swap in a new header on an existing BAM. Fast
// because samtools reheader streams the BGZF body as opaque blocks. We use
// this for the suffixes whose pipeline doesn't already rewrite the file
// (i.e. `contigs`, or any suffix when --sort-only is passed).
int reheaderBamWithPg(const std::string& bam,
                      const std::string& cl,
                      const std::string& tag,
                      int verbose) {
  const std::string tmp_hdr = bam + ".postprocess.hdr.tmp.sam";
  const std::string tmp_bam = bam + ".postprocess.reheader.tmp.bam";

  try {
    const SeqLib::BamHeader src = readHeaderOnly(bam);
    const std::string new_text = appendSvabaPostprocessPg(src.AsString(), cl);

    {
      std::ofstream ofs(tmp_hdr, std::ios::binary);
      if (!ofs)
        throw std::runtime_error("cannot write temp header " + tmp_hdr);
      ofs << new_text;
      if (!ofs)
        throw std::runtime_error("short write on " + tmp_hdr);
    }

    const std::string cmd = "samtools reheader " + shQuote(tmp_hdr) + " " +
                            shQuote(bam) + " > " + shQuote(tmp_bam);
    if (verbose >= 2) logLine("[", tag, "] exec: ", cmd);

    const auto t0 = std::chrono::steady_clock::now();
    const int rc = std::system(cmd.c_str());
    const double elapsed =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

    ::unlink(tmp_hdr.c_str());

    if (rc != 0) {
      ::unlink(tmp_bam.c_str());
      logLine("[", tag, "] samtools reheader FAILED (exit ", rc, ") after ",
              std::fixed, std::setprecision(1), elapsed, "s");
      return rc;
    }

    renameOrThrow(tmp_bam, bam);
    if (verbose >= 1)
      logLine("[", tag, "] PG stamped via reheader in ",
              std::fixed, std::setprecision(1), elapsed, "s");
    return 0;
  } catch (const std::exception& e) {
    ::unlink(tmp_hdr.c_str());
    ::unlink(tmp_bam.c_str());
    logLine("[", tag, "] reheader error: ", e.what());
    return -1;
  }
}

// ---------- BAI indexing ----------

// Build a .bai alongside `bam`. Uses htslib directly rather than shelling out
// to `samtools index` — one less fork, and we're already linked against
// htslib through SeqLib. `sam_index_build(fn, 0)` emits BAI; min_shift > 0
// would emit CSI (which svaba's consumers don't expect).
int indexBam(const std::string& bam, const std::string& tag, int verbose) {
  const auto t0 = std::chrono::steady_clock::now();
  const int rc = sam_index_build(bam.c_str(), 0);
  const double elapsed =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (rc < 0) {
    logLine("[", tag, "] indexing FAILED (sam_index_build rc=", rc, ") after ",
            std::fixed, std::setprecision(2), elapsed, "s");
    return rc;
  }
  if (verbose >= 1)
    logLine("[", tag, "] indexed (.bai) in ",
            std::fixed, std::setprecision(2), elapsed, "s");
  return 0;
}

// ---------- sort step ----------

// samtools sort allocates its whole in-memory buffer (-m × -@) up front, so
// the default 2G per thread at -p 24 asks for 48 GB and fails outright on a
// 32 GB node ("couldn't allocate memory for bam_mem"), leaving the BAM
// unsorted and unindexed. Cap the per-thread -m so that all concurrently
// running sort threads together stay within half of MemAvailable. samtools
// spills to temp files when the buffer fills, so a smaller -m only costs a
// merge pass, never correctness. Unparseable -m or no /proc/meminfo: as given.
std::string capSortMem(const std::string& mem, int total_threads,
                       int verbose) {
  if (mem.empty() || total_threads < 1) return mem;
  char* end = nullptr;
  const double num = std::strtod(mem.c_str(), &end);
  if (end == mem.c_str() || num <= 0) return mem;
  double mult = 1.0;
  if (*end) {
    switch (std::toupper(static_cast<unsigned char>(*end))) {
      case 'K': mult = 1024.0; break;
      case 'M': mult = 1024.0 * 1024; break;
      case 'G': mult = 1024.0 * 1024 * 1024; break;
      default: return mem;
    }
  }
  const double requested = num * mult;

  std::ifstream mi("/proc/meminfo");
  std::string key;
  long long kb = -1, val;
  std::string unit;
  while (mi >> key >> val) {
    std::getline(mi, unit);
    if (key == "MemAvailable:") { kb = val; break; }
  }
  if (kb <= 0) return mem;

  const double budget = 0.5 * static_cast<double>(kb) * 1024.0;
  if (requested * total_threads <= budget) return mem;

  const double kMin = 64.0 * 1024 * 1024;  // samtools' own floor is ~1M; keep sane
  const long long per_mb = static_cast<long long>(
      std::max(kMin, budget / total_threads) / (1024.0 * 1024));
  const std::string capped = std::to_string(per_mb) + "M";
  if (verbose >= 1)
    logLine("svaba postprocess: capping samtools sort -m ", mem, " -> ", capped,
            " (", total_threads, " concurrent sort threads, MemAvailable ",
            kb / (1024 * 1024), " GB)");
  return capped;
}

// Run samtools sort on in_bam producing out_bam. Returns process exit code.
// We don't parse samtools' progress output; samtools -v isn't universally
// respected and its stderr format changes. Caller emits start/end log lines
// with timing.
int runSort(const std::string& in_bam,
            const std::string& out_bam,
            int sort_threads,
            const std::string& mem,
            const std::string& tag,
            int verbose) {
  std::string cmd =
      "samtools sort -@ " + std::to_string(std::max(1, sort_threads)) +
      " -m " + shQuote(mem) +
      " -o " + shQuote(out_bam) +
      " "    + shQuote(in_bam);

  if (verbose >= 2)
    logLine("[", tag, "] exec: ", cmd);

  const auto t0 = std::chrono::steady_clock::now();
  const int rc = std::system(cmd.c_str());
  const double elapsed =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();

  if (rc != 0) {
    logLine("[", tag, "] samtools sort FAILED (exit ", rc, ") after ",
            std::fixed, std::setprecision(1), elapsed, "s");
    return rc;
  }
  if (verbose >= 1)
    logLine("[", tag, "] sort done in ",
            std::fixed, std::setprecision(1), elapsed, "s");
  return 0;
}

// ---------- dedup step ----------

struct DedupStats {
  std::size_t in_records = 0;  // records read
  std::size_t kept       = 0;  // unique (qname, flag) per locus, written out
  std::size_t merged     = 0;  // duplicates folded into an earlier record's tags
  std::size_t tag_edits  = 0;  // number of bi/bz merges that actually changed tag
  double      seconds    = 0;
};

// Boundary-aware comma-token union: adds any tokens in `incoming` that aren't
// already in `cur` as comma-separated atoms. Mirrors stamp_tag() in
// SvabaOutputWriter.cpp so the postprocess dedup produces exactly the same
// bi:Z / bz:Z strings svaba run would have written if the two contributing
// windows had been merged in-memory.
//
// Returns true iff cur was modified.
bool mergeCommaTokens(std::string& cur, std::string_view incoming) {
  if (incoming.empty()) return false;
  if (cur.empty()) { cur.assign(incoming); return true; }

  bool changed = false;
  std::size_t s = 0;
  while (s <= incoming.size()) {
    std::size_t e = incoming.find(',', s);
    if (e == std::string_view::npos) e = incoming.size();
    std::string_view tok = incoming.substr(s, e - s);
    if (!tok.empty()) {
      bool present = false;
      std::size_t pos = 0;
      while ((pos = cur.find(tok, pos)) != std::string::npos) {
        const bool left_ok  = (pos == 0) || cur[pos - 1] == ',';
        const bool right_ok = (pos + tok.size() == cur.size()) ||
                              cur[pos + tok.size()] == ',';
        if (left_ok && right_ok) { present = true; break; }
        pos += tok.size();
      }
      if (!present) {
        cur.push_back(',');
        cur.append(tok);
        changed = true;
      }
    }
    if (e == incoming.size()) break;
    s = e + 1;
  }
  return changed;
}

// Pull `tag` off `incoming` and union it into `existing`'s `tag`. Returns
// true iff the existing record's tag string actually changed.
bool mergeZTagInto(SeqLib::BamRecord& existing,
                   const SeqLib::BamRecord& incoming,
                   const char* tag) {
  std::string incoming_val;
  if (!incoming.GetZTag(tag, incoming_val) || incoming_val.empty())
    return false;

  std::string cur;
  existing.GetZTag(tag, cur);
  if (!mergeCommaTokens(cur, incoming_val))
    return false;

  existing.RemoveTag(tag);
  existing.AddZTag(tag, cur);
  return true;
}

// Streaming dedup + tag-merge. Reads in_bam, writes out_bam, collapses exact
// (qname, flag) duplicates at the same (chr, pos). Duplicates are not simply
// discarded: their bi:Z and bz:Z tags (the comma-joined alt-supporting and
// all-supporting contig lists) are unioned into the first record's tags
// using the same boundary-aware merge that stamp_tag() in
// SvabaOutputWriter.cpp uses during `svaba run`. Since a duplicate record
// typically comes from an overlapping assembly window, its bi/bz may name
// a different contig than the first record — dropping it would lose that
// support evidence. Requires input to be coord-sorted.
//
// Memory: O(reads at a single locus). The per-locus index and record buffer
// are cleared whenever (chr, pos) advances, so even pathological pileups
// only blow up transiently.
DedupStats streamDedup(const std::string& in_bam,
                       const std::string& out_bam,
                       const SeqLib::BamHeader& out_hdr,
                       const std::string& tag,
                       int threads,
                       int verbose) {
  using clock = std::chrono::steady_clock;
  DedupStats st;
  const auto t0 = clock::now();
  auto last = t0;
  const off_t in_size = fileSize(in_bam);

  SeqLib::BamReader r;
  { SuppressStderr quiet;
    if (!r.Open(in_bam))
      throw std::runtime_error("dedup: cannot open input " + in_bam);
  }
  // Enable BGZF decompression thread pool on the reader. Must happen
  // after Open() (where fp_ is populated) and before the first Next().
  // Typical 3–5x end-to-end speedup at threads=4..8 on dense BAMs,
  // because without it the main thread does every BGZF block inflate
  // sequentially.
  const int io_threads = std::max(1, threads);
  r.SetThreads(io_threads);

  SeqLib::BamWriter w;
  if (!w.Open(out_bam))
    throw std::runtime_error("dedup: cannot open output " + out_bam);
  // Matching BGZF compression thread pool on the write side. The
  // output is the expensive half of this function — every kept record
  // goes through deflate — so pooling here matters most.
  w.SetThreads(io_threads);
  // Use the caller-supplied header (which already carries our @PG stamp)
  // rather than blindly mirroring the reader's — that's how postprocess
  // marks its output without a separate reheader pass for dedup suffixes.
  w.SetHeader(out_hdr);
  if (!w.WriteHeader())
    throw std::runtime_error("dedup: cannot write header " + out_bam);

  // Per-locus buffer. We must hold records in insertion order so flush
  // preserves the original coord-sort: same (chr, pos) records keep whatever
  // secondary ordering samtools sort produced (qname-stable tiebreak).
  //
  //   keep_buf[i] holds the record we're emitting for the i'th unique key.
  //   idx_by_key[key] is that buffer index, used to fold duplicate tags into
  //     the already-buffered record.
  std::vector<SeqLib::BamRecord> keep_buf;
  std::unordered_map<std::string, std::size_t> idx_by_key;
  keep_buf.reserve(64);
  idx_by_key.reserve(64);

  int32_t cur_chr = -2;  // -2 is a sentinel that won't match any valid ChrID
  int32_t cur_pos = -2;
  // Cached display name for cur_chr. ChrName() hits the header every call, so
  // we resolve it only on (rare) chromosome change, not per record.
  std::string cur_chr_name = "*";

  // When bucket_count() drifts beyond this threshold (after a pileup locus
  // inflates the map), flushLocus() swaps in a fresh small map instead of
  // calling clear(). See comment below for why this matters.
  constexpr std::size_t kBucketResetThreshold = 256;

  // Flush buffered records for the current locus in insertion order.
  //
  // Perf note: std::unordered_map::clear() is O(bucket_count), NOT O(size)
  // — it walks the entire bucket array to zero out each slot, even when
  // the map currently has 0 elements. The bucket array grows with the
  // max number of entries ever held and NEVER shrinks. So after one
  // pileup locus (centromere, simple repeat, HLA, etc.) bloats buckets
  // to ~130k, every subsequent locus transition — hundreds of millions
  // of them — pays a full memset of that inflated array. A perf profile
  // showed 95% of main-thread CPU going to this single memset before
  // this fix landed, explaining why the BGZF thread pools were starving.
  //
  // Fix: when the bucket count has grown past kBucketResetThreshold,
  // swap the inflated map with a fresh small one. The inflated map's
  // destructor pays the O(bucket_count) cost ONCE (on pileup exit)
  // instead of once per locus transition. Subsequent small loci see a
  // small bucket array and their clear() is fast.
  auto flushLocus = [&]() {
    for (auto& kept : keep_buf) {
      if (!w.WriteRecord(kept))
        throw std::runtime_error("dedup: WriteRecord failed on " + out_bam);
    }
    keep_buf.clear();
    if (idx_by_key.bucket_count() > kBucketResetThreshold) {
      std::unordered_map<std::string, std::size_t> fresh;
      fresh.reserve(64);
      idx_by_key.swap(fresh);
      // `fresh` (now holding the inflated map) destructs at end of this
      // lambda — that's where we pay the one-time big memset.
    } else {
      idx_by_key.clear();
    }
  };

  while (auto opt = r.Next()) {
    SeqLib::BamRecord& rec = *opt;

    const int32_t chr = rec.ChrID();
    const int32_t pos = rec.Position();
    if (chr != cur_chr || pos != cur_pos) {
      flushLocus();
      if (chr != cur_chr) {
        // Resolve name once per chromosome. Unmapped (chr == -1) stays "*".
        cur_chr_name = (chr >= 0) ? rec.ChrName(r.Header()) : std::string("*");
      }
      cur_chr = chr;
      cur_pos = pos;
    }

    // Build the dedup key: qname + '\t' + decimal flag. Decimal keeps keys
    // ASCII / comparable across platforms; '\t' as the separator can never
    // appear inside a BAM qname.
    std::string key = rec.Qname();
    key.push_back('\t');
    {
      char buf[16];
      const int n = std::snprintf(buf, sizeof(buf), "%u", rec.AlignmentFlag());
      key.append(buf, n);
    }

    auto [it, inserted] = idx_by_key.try_emplace(std::move(key), keep_buf.size());
    if (inserted) {
      // BamRecord is move-only (shared_ptr<bam1_t> under the hood); move
      // it into the buffer so we transfer the htslib pointer without
      // ref-bumping.
      keep_buf.emplace_back(std::move(rec));
      ++st.kept;
    } else {
      // Duplicate at same (chr, pos). Fold its bi/bz tags into the kept copy
      // so we don't drop alt/contig support from the overlapping window. We
      // read from rec here (still alive — only moved in the other branch).
      SeqLib::BamRecord& existing = keep_buf[it->second];
      if (mergeZTagInto(existing, rec, "bi")) ++st.tag_edits;
      if (mergeZTagInto(existing, rec, "bz")) ++st.tag_edits;
      ++st.merged;
    }
    ++st.in_records;

    // Progress print every 25M reads. Was 1M originally, then 5M; post
    // BGZF-threading + bucket-clear fix the dedup runs fast enough that
    // 5M was firing too often on deep BAMs. 25M gives ~a screenful of
    // lines for a typical 100–500M-read WGS BAM.
    constexpr std::size_t PROGRESS_EVERY = 25'000'000ULL;
    if (verbose >= 1 && (st.in_records % PROGRESS_EVERY) == 0) {
      const auto now = clock::now();
      const double elapsed = std::chrono::duration<double>(now - t0).count();
      const double dt      = std::chrono::duration<double>(now - last).count();
      const double inst_rps = dt > 0 ? static_cast<double>(PROGRESS_EVERY) / dt : 0.0;
      const double avg_rps  = elapsed > 0 ? st.in_records / elapsed : 0.0;
      last = now;

      // Column widths chosen so the line never shifts as counters grow:
      //   chr:    5 chars right-padded   ("chr22" max)
      //   :
      //   pos:    left-justified, with thousands separators
      //             (flush against colon; human chr1 max "248,956,422" = 11 chars)
      //   locus total padded to 17 so subsequent columns stay anchored.
      //   counts: 11 chars right-aligned with thousands separators
      //             (fits "999,999,999" = 9 figures + 2 commas)
      //   rps:    6 chars "%6.2f"        (up to 999.99 M/s)
      //   elapsed 8 chars "%8.1f"        (up to 99999.9 s ≈ 27 hr)
      //   MiB:    7 chars                (up to 9,999,999 MiB ≈ 10 TB)
      auto fmtN = [](std::size_t n) {
        std::ostringstream oss;
        oss << std::setw(11) << std::right << SeqLib::AddCommas<std::size_t>(n);
        return oss.str();
      };

      // Locus = right-padded chr + ':' + left-justified comma'd pos.
      // Flush to 17 chars total so " | " lands at a fixed column regardless
      // of chr length or position magnitude.
      std::ostringstream locus_oss;
      locus_oss << std::setw(5) << std::right << cur_chr_name
                << ":"
                << SeqLib::AddCommas<int32_t>(cur_pos >= 0 ? cur_pos + 1 : 0);
      std::string locus_str = locus_oss.str();
      if (locus_str.size() < 17) locus_str.append(17 - locus_str.size(), ' ');

      // Input-size hint for a coarse "how far into the job" feel. A true
      // ETA would need bytes-read from htslib, which SeqLib doesn't expose.
      std::string size_hint;
      if (in_size > 0) {
        std::ostringstream oss;
        oss << " (input " << std::setw(7) << std::right
            << (in_size / (1024 * 1024)) << " MiB)";
        size_hint = oss.str();
      }

      logLine("[", tag, "] dedup: at ", locus_str, " | ",
              fmtN(st.in_records), " reads | ",
              fmtN(st.kept),       " kept, ",
              fmtN(st.merged),     " merged (",
              fmtN(st.tag_edits),  " tag-edits) | ",
              std::fixed, std::setprecision(2),
              std::setw(6), inst_rps / 1e6, "M/s last-25M, ",
              std::setw(6), avg_rps  / 1e6, "M/s avg, ",
              std::setprecision(1), std::setw(8), elapsed, "s elapsed",
              size_hint);
    }
  }

  // Final locus flush.
  flushLocus();

  if (!w.Close())
    throw std::runtime_error("dedup: writer Close failed on " + out_bam);

  st.seconds = std::chrono::duration<double>(clock::now() - t0).count();
  return st;
}

// ---------- per-suffix pipeline ----------

// Move one file to another atomically within the same filesystem, via
// std::rename. Throws on failure so the caller can decide what to do.
void renameOrThrow(const std::string& from, const std::string& to) {
  if (std::rename(from.c_str(), to.c_str()) != 0) {
    throw std::runtime_error("rename " + from + " -> " + to +
                             " failed: " + std::strerror(errno));
  }
}

bool isDedupSuffix(const std::string& s) {
  for (const auto& d : kDedupSuffixes)
    if (d == s) return true;
  return false;
}

// Run the full sort + dedup + reheader + index pipeline for a single suffix.
// Safe to invoke from its own thread. Never throws out — caller joins; any
// failure is logged and the pipeline aborts for this suffix only.
//
// End state on success: the file at ${id}.${suffix}.bam is the final output,
// coord-sorted, dedup-collapsed (for dedup-eligible suffixes), @PG-stamped,
// and accompanied by a ${id}.${suffix}.bam.bai index. All intermediate
// filenames use a .postprocess.*.tmp.bam suffix so anything left behind on
// failure is obviously transient and trivially cleanable.
// do_finalize controls whether the dedup + reheader + index phase runs.
// Phase-splitting the driver lets sort run in parallel across suffixes
// (narrow thread budget each) and dedup run serially with the full thread
// budget, which is what the user wants since htslib BGZF pools are
// per-file — sharing them across concurrent workers oversubscribes.
void processSuffix(const std::string& id,
                   const std::string& suffix,
                   int  per_job_threads,
                   const std::string& mem,
                   bool do_sort,
                   bool do_dedup,
                   bool do_finalize,
                   const std::string& cl,
                   int  verbose) {
  const std::string bam       = id + "." + suffix + ".bam";
  // Intermediate temp files. Named so there's no ambiguity about the step
  // that produced them — anything matching .postprocess.*.tmp.bam is safe
  // to remove after the run is done.
  const std::string sort_tmp  = id + "." + suffix + ".postprocess.sort.tmp.bam";
  const std::string dedup_tmp = id + "." + suffix + ".postprocess.dedup.tmp.bam";

  auto cleanup_tmps = [&]() {
    ::unlink(sort_tmp.c_str());
    ::unlink(dedup_tmp.c_str());
  };

  if (!fileExists(bam)) {
    logLine("[", suffix, "] skipping: ", bam, " not found");
    return;
  }

  bool pg_stamped = false;

  try {
    // --- Sort -----------------------------------------------------------
    // Skip the sort step if the BAM already declares itself coordinate-
    // sorted. Cheap O(header) check; turns a repeat postprocess run on
    // an already-postprocessed BAM into an effectively instant no-op
    // for this suffix. Lets users pass --skip-dedup at the shell layer
    // (or --sort-only from the C++ CLI) and rerun without paying 30+s
    // per suffix for a redundant sort.
    if (do_sort && isCoordinateSorted(bam)) {
      logLine("[", suffix, "] already coordinate-sorted (per @HD SO:coordinate); "
              "skipping sort");
    } else if (do_sort) {
      const int rc = runSort(bam, sort_tmp, per_job_threads, mem, suffix, verbose);
      if (rc != 0)
        throw std::runtime_error("samtools sort exited " + std::to_string(rc));
      renameOrThrow(sort_tmp, bam);
    }

    if (!do_finalize) {
      // Caller wants sort-only (the parallel Phase 1 of the driver); leave
      // dedup + reheader + index to the caller's Phase 2 invocation. This
      // split exists so Phase 2 can run serially with the full thread
      // budget dedicated to BGZF read/write pooling per BAM, instead of
      // fragmenting threads across concurrent workers.
      return;
    }

    // Read the current header ONCE and reuse it for both the PG-idempotency
    // check and (if we do run dedup) the stamped output header. Avoids a
    // second BAM open just to look up PG state.
    const SeqLib::BamHeader existing_hdr = readHeaderOnly(bam);
    const std::string       existing_txt = existing_hdr.AsString();
    const bool already_postprocessed     = hasSvabaPostprocessPg(existing_txt);

    // --- Dedup (also stamps PG on the way) ------------------------------
    if (do_dedup && isDedupSuffix(suffix) && !already_postprocessed) {
      if (verbose >= 1)
        logLine("[", suffix, "] starting dedup on ", bam);

      // Append our @PG line to the existing header text, then hand the
      // stamped header to the writer. This is free — dedup is already
      // rewriting the file, so we avoid a separate reheader pass.
      const SeqLib::BamHeader stamped =
          SeqLib::BamHeader(appendSvabaPostprocessPg(existing_txt, cl));

      const DedupStats ds =
          streamDedup(bam, dedup_tmp, stamped, suffix,
                      per_job_threads,   // BGZF read/write pool size
                      verbose);
      renameOrThrow(dedup_tmp, bam);
      pg_stamped = true;

      logLine("[", suffix, "] dedup complete: ",
              ds.in_records, " in, ",
              ds.kept, " kept, ",
              ds.merged, " merged (",
              (ds.in_records ?
                100.0 * ds.merged / static_cast<double>(ds.in_records) : 0.0),
              "% dup, ",
              ds.tag_edits, " bi/bz tag-edits) in ",
              std::fixed, std::setprecision(1), ds.seconds, "s");
    } else if (do_dedup && isDedupSuffix(suffix) && already_postprocessed) {
      // BAM has already been through svaba_postprocess. Skip the expensive
      // dedup rewrite AND the reheader below — PG is already stamped.
      logLine("[", suffix, "] already has svaba_postprocess @PG in header; "
              "skipping dedup (rerun-safe no-op)");
      pg_stamped = true;
    } else if (do_dedup && !isDedupSuffix(suffix)) {
      if (verbose >= 2)
        logLine("[", suffix, "] dedup skipped (not a dedup suffix)");
    }

    // --- Reheader to stamp @PG for any suffix that didn't go through -----
    // --- dedup (e.g. `contigs`, or anything under --sort-only). Also      -----
    // --- skipped when `already_postprocessed` set `pg_stamped` above      -----
    // --- (nothing to add to an already-PG-stamped header).                -----
    if (!pg_stamped && !already_postprocessed) {
      const int rc = reheaderBamWithPg(bam, cl, suffix, verbose);
      if (rc != 0)
        throw std::runtime_error("reheader failed with rc " + std::to_string(rc));
    }

    // --- Index ----------------------------------------------------------
    // Index last so the .bai matches the BGZF offsets of the final file.
    // Any earlier index would be invalidated by the dedup/reheader rewrite.
    // Always runs — even on a rerun, the .bai may be missing or stale
    // (e.g. if the user renamed the BAM after a previous run). Cheap op.
    (void) indexBam(bam, suffix, verbose);

  } catch (const std::exception& e) {
    logLine("[", suffix, "] ERROR: ", e.what());
    cleanup_tmps();
  }
}

// ==========================================================================
// Phase 5: split-by-source — demux each dedup-eligible BAM by the first 4
// characters of QNAME into per-prefix BAMs, then sort + index each.
// ==========================================================================

void splitBySource(const std::string& id, const std::string& suffix,
                   int threads, const std::string& mem, int verbose) {
  const std::string input_bam = id + "." + suffix + ".bam";
  if (!fileExists(input_bam)) {
    if (verbose >= 1)
      std::cerr << "  [split/" << suffix << "] no input BAM, skipping"
                << std::endl;
    return;
  }

  if (verbose >= 1)
    std::cerr << "  [split/" << suffix << "] reading " << input_bam
              << std::endl;

  // Open input (suppress missing-index warning — we only need sequential access)
  SeqLib::BamReader reader;
  { SuppressStderr quiet;
    if (!reader.Open(input_bam)) {
      std::cerr << "  [split/" << suffix << "] ERROR: cannot open " << input_bam
                << std::endl;
      return;
    }
  }
  const SeqLib::BamHeader& hdr = reader.Header();

  // Single-pass approach: open writers on-demand as new prefixes are
  // encountered. Each prefix gets its own unsorted tmp BAM.
  std::unordered_map<std::string, std::unique_ptr<SeqLib::BamWriter>> writers;
  std::unordered_map<std::string, std::string> tmp_paths;  // prefix -> tmp path

  size_t n_records = 0;
  while (auto rec = reader.Next()) {
    std::string qname = rec->Qname();
    std::string prefix = qname.substr(0, std::min<size_t>(4, qname.size()));

    auto it = writers.find(prefix);
    if (it == writers.end()) {
      // Open a new writer for this prefix
      std::string out_path = id + "." + suffix + "." + prefix
                             + ".postprocess.split.tmp.bam";
      auto w = std::make_unique<SeqLib::BamWriter>();
      w->Open(out_path);
      w->SetHeader(hdr);
      w->WriteHeader();
      writers[prefix] = std::move(w);
      tmp_paths[prefix] = out_path;
    }
    writers[prefix]->WriteRecord(*rec);
    ++n_records;

    if (verbose >= 2 && (n_records % 5000000) == 0)
      std::cerr << "  [split/" << suffix << "] " << n_records
                << " records routed to " << writers.size()
                << " prefixes" << std::endl;
  }
  reader.Close();

  if (verbose >= 1)
    std::cerr << "  [split/" << suffix << "] " << n_records
              << " records -> " << writers.size() << " prefixes" << std::endl;

  // Close all writers
  for (auto& [pfx, w] : writers)
    w->Close();
  writers.clear();

  // Sort + index each prefix BAM
  int n_sorted = 0;
  for (auto& [prefix, tmp_path] : tmp_paths) {
    const std::string final_path = id + "." + suffix + "." + prefix + ".bam";

    // Sort via samtools
    std::ostringstream cmd;
    cmd << "samtools sort"
        << " -@ " << threads
        << " -m " << mem
        << " -o " << final_path
        << " " << tmp_path;

    if (verbose >= 2)
      std::cerr << "  [split/" << suffix << "/" << prefix << "] "
                << cmd.str() << std::endl;

    int rc = std::system(cmd.str().c_str());
    if (rc != 0) {
      std::cerr << "  [split/" << suffix << "/" << prefix
                << "] ERROR: samtools sort failed (rc=" << rc << ")"
                << std::endl;
      // Clean up tmp and skip indexing
      std::remove(tmp_path.c_str());
      continue;
    }

    // Remove tmp
    std::remove(tmp_path.c_str());

    // Index
    int idx_rc = sam_index_build(final_path.c_str(), 0);
    if (idx_rc != 0) {
      std::cerr << "  [split/" << suffix << "/" << prefix
                << "] WARNING: index build failed for " << final_path
                << std::endl;
    }

    ++n_sorted;
    if (verbose >= 2)
      std::cerr << "  [split/" << suffix << "/" << prefix << "] done -> "
                << final_path << std::endl;
  }

  if (verbose >= 1)
    std::cerr << "  [split/" << suffix << "] sorted+indexed "
              << n_sorted << "/" << tmp_paths.size() << " prefix BAMs"
              << std::endl;
}

}  // namespace

// Phase 3 on its own (see header): used by `svaba refilter` so a refiltered
// bps.txt.gz gets exactly the sorted/dedup/pass/pass.somatic files that
// `svaba postprocess` writes for a fresh run.
size_t sortDedupFilterBpsFiles(const std::string& id, int verbose,
                               double sv_maxlod, double indel_maxlod) {
  std::unordered_set<std::string> pass_cnames, som_cnames;
  try {
    return sortDedupFilterBps(id, verbose, sv_maxlod, indel_maxlod, pass_cnames, som_cnames);
  } catch (const std::exception& e) {   // caught so temp run files are removed
    std::cerr << "ERROR: bps sort: " << e.what() << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

void runPostprocess(int argc, char** argv) {
  // Reconstruct the invocation string for the @PG CL: tag BEFORE parseOpts
  // consumes argv via getopt_long. We prepend "svaba" so the CL in the
  // final BAM headers reads as the user actually typed it (the dispatch in
  // svaba.cpp strips the "svaba" token before calling us).
  std::string cl = "svaba";
  for (int i = 0; i < argc; ++i) { cl.push_back(' '); cl += argv[i]; }

  const Opts o = parseOpts(argc, argv);

  // Always state the SV call-set threshold: it decides what lands in the
  // .pass files, and a silent default would hide that choice.
  if (o.sv_maxlod_given)
    std::cerr << "svaba postprocess: SV maxlod cutoff for pass files = "
              << o.sv_maxlod << " (--sv-maxlod; recommended "
              << kDefaultSvMaxlod << ")" << std::endl;
  else
    std::cerr << "svaba postprocess: --sv-maxlod not given; using the "
              << "recommended SV maxlod cutoff of " << kDefaultSvMaxlod
              << " for pass files (lower = more sensitive, higher = more "
              << "specific)" << std::endl;
  if (o.indel_maxlod_given)
    std::cerr << "svaba postprocess: indel maxlod cutoff for pass files = "
              << o.indel_maxlod << " (--indel-maxlod; recommended "
              << kDefaultIndelMaxlod << ")" << std::endl;
  else
    std::cerr << "svaba postprocess: --indel-maxlod not given; using the "
              << "recommended indel maxlod cutoff of " << kDefaultIndelMaxlod
              << " for pass files" << std::endl;

  // --- Phase 0: merge per-thread outputs ---------------------------------
  // Must run BEFORE active-suffix detection, since merge creates the single
  // ${ID}.${suffix}.bam files that the subsequent phases operate on.
  // Auto-detects per-thread files by glob; no-ops if none found.
  runMergePhase(o.id, o.threads, o.verbose);

  // Pick active suffixes — only the ones whose BAM actually exists. No point
  // reserving a thread budget slice for a missing file.
  std::vector<std::string> active;
  for (const auto& s : kAllSuffixes) {
    const std::string bam = o.id + "." + s + ".bam";
    if (fileExists(bam)) active.push_back(s);
  }

  if (active.empty()) {
    std::cerr << "No BAMs found for ID '" << o.id << "' (checked suffixes: ";
    for (size_t i = 0; i < kAllSuffixes.size(); ++i) {
      if (i) std::cerr << ", ";
      std::cerr << kAllSuffixes[i];
    }
    std::cerr << ")" << std::endl;
    return;
  }

  // Split the thread budget across concurrent suffix jobs, matching the
  // shell script's behavior: floor(THREADS / n_active), min 1. If threads <
  // n_active, cap concurrency to threads so we don't oversubscribe.
  const int n_active = static_cast<int>(active.size());
  const int max_parallel   = std::min(o.threads, n_active);
  const int per_job_sort_t = std::max(1, o.threads / n_active);

  if (o.verbose >= 1) {
    std::ostringstream act;
    for (size_t i = 0; i < active.size(); ++i) {
      if (i) act << " ";
      act << active[i];
    }
    std::cerr << "svaba postprocess: id=" << o.id
              << " threads=" << o.threads
              << " mem=" << o.mem
              << " parallel=" << max_parallel
              << " per-job-sort-threads=" << per_job_sort_t
              << " sort=" << (o.dedup_only ? "off" : "on")
              << " dedup=" << (o.sort_only  ? "off" : "on")
              << "\n  active: " << act.str() << std::endl;
  }

  // samtools sort buffers are -m per thread, all allocated up front; keep the
  // phase-1 jobs (max_parallel × per_job_sort_t threads) within RAM.
  const std::string sort_mem =
      capSortMem(o.mem, per_job_sort_t * max_parallel, o.verbose);

  // Two-phase execution:
  //
  //   Phase 1 (PARALLEL): run samtools sort across all active suffixes
  //     concurrently. Sort is disk+CPU bound and perfectly parallelizable
  //     across files, so each worker gets `per_job_sort_t = o.threads /
  //     n_active` threads — total thread usage ≈ o.threads.
  //
  //   Phase 2 (SERIAL): dedup + reheader + index, one suffix at a time,
  //     each with the FULL `o.threads` budget for its BGZF read/write
  //     pool. Running the dedup phase in parallel would fragment the
  //     thread budget (4 suffixes × 2 threads/pool = 2× oversubscription
  //     once you count read+write pools per suffix), yielding worse wall
  //     time than serial-with-wide-pools because BGZF parallelism has
  //     diminishing returns — 8 threads get ~5x vs single-thread, but 4
  //     parallel workers with 2 threads each get only 4 × 1.8x / 4 ≈ 1.8x
  //     effective per-BAM.
  //
  // Each phase is itself idempotent: Phase 1 skips sort when the BAM is
  // already @HD SO:coordinate; Phase 2 skips dedup when the header
  // already carries a `svaba_postprocess` @PG line. Rerunning a
  // completed postprocess is essentially instant.

  // --- Phase 1: parallel sort ----------------------------------------
  if (!o.dedup_only) {
    if (o.verbose >= 1)
      std::cerr << "svaba postprocess: phase 1 — parallel sort across "
                << active.size() << " suffixes ("
                << per_job_sort_t << " threads each)" << std::endl;
    std::vector<std::thread> workers;
    workers.reserve(active.size());
    for (const auto& suffix : active) {
      workers.emplace_back(
          processSuffix,
          o.id,
          suffix,
          per_job_sort_t,
          sort_mem,
          /*do_sort=*/    true,
          /*do_dedup=*/   false,  // deferred to phase 2
          /*do_finalize=*/false,  // phase 1 exits right after sort
          cl,
          o.verbose);
    }
    for (auto& t : workers) t.join();
  }

  // --- Phase 2: serial dedup + reheader + index ----------------------
  // `o.threads` per invocation — one BAM at a time gets the whole budget.
  if (o.verbose >= 1)
    std::cerr << "svaba postprocess: phase 2 — serial dedup+reheader+index"
              << " (" << o.threads << " threads per BAM)" << std::endl;
  for (const auto& suffix : active) {
    processSuffix(
        o.id,
        suffix,
        o.threads,                   // full BGZF pool budget
        o.mem,
        /*do_sort=*/    false,       // already sorted in phase 1 (or skipped by --dedup-only)
        /*do_dedup=*/   !o.sort_only,
        /*do_finalize=*/true,
        cl,
        o.verbose);
  }

  if (o.verbose >= 1)
    std::cerr << "svaba postprocess: BAM processing done (sorted"
              << (o.sort_only ? "" : ", deduped where applicable")
              << ", PG-stamped, indexed)" << std::endl;

  // --- Phase 3: sort + dedup + filter bps.txt.gz -------------------------
  // Auto-detects bps.txt.gz (or .bps.txt); no-ops if absent.
  // Collects PASS/somatic cname sets for Phase 4 r2c filtering.
  std::unordered_set<std::string> pass_cnames, som_cnames;
  if (!o.table_mem.empty()) {
    g_table_mem_bytes = parseMemSize(o.table_mem);
    if (g_table_mem_bytes == 0) {
      std::cerr << "ERROR: --table-mem: cannot parse '" << o.table_mem << "' (e.g. 4G, 500M)\n";
      std::exit(EXIT_FAILURE);
    }
  }
// An exception here must be caught (not left to std::terminate) so the
  // sorters' destructors run and remove their temp run files.
  try {
    sortDedupFilterBps(o.id, o.verbose, o.sv_maxlod, o.indel_maxlod, pass_cnames, som_cnames);

    // --- Phase 3b: discordant.txt.gz -> one row per cluster id, sorted -----
    sortDedupDiscordant(o.id, o.verbose);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: svaba postprocess: " << e.what() << std::endl;
    std::exit(EXIT_FAILURE);
  }

  // --- Phase 4: filter r2c.txt.gz to PASS / PASS+somatic contigs ----------
  // Auto-detects r2c.txt.gz; no-ops if absent or no PASS cnames.
  filterR2c(o.id, pass_cnames, som_cnames, o.verbose);

  // --- Phase 5: split-by-source (optional, --split) --------------------------
  // Demux each dedup-eligible BAM by the first 4 chars of QNAME.
  if (o.split) {
    if (o.verbose >= 1)
      std::cerr << "svaba postprocess: phase 5 — split-by-source" << std::endl;
    for (const auto& suffix : kDedupSuffixes) {
      splitBySource(o.id, suffix, o.threads,
                    capSortMem(o.mem, o.threads, o.verbose), o.verbose);
    }
  }

  if (o.verbose >= 1)
    std::cerr << "svaba postprocess: done" << std::endl;
}
