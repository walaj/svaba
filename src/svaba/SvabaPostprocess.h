#pragma once

// Post-process svaba outputs: merge per-thread files, coordinate-sort BAMs,
// streaming-dedup, sort/dedup/filter bps.txt.gz, filter r2c.txt.gz, and
// optionally split BAMs by QNAME source prefix.
//
// Fully replaces svaba_postprocess.sh. Everything runs natively in C++
// except `samtools sort` (shelled out — htslib doesn't expose its sort
// as a library call).
//
// Phases (all auto-detect inputs; no-op if absent):
//
//   Phase 0: Merge per-thread outputs.
//     - BAMs: ${ID}.thread*.${suffix}.bam → ${ID}.${suffix}.bam via native
//       htslib record streaming. No samtools dependency.
//     - r2c: ${ID}.thread*.r2c.txt.gz → ${ID}.r2c.txt.gz via binary gzip
//       concatenation (RFC 1952 concat-safe).
//
//   Phase 1: Parallel coordinate-sort of BAMs (samtools sort).
//     One thread-pool slice per suffix, all suffixes concurrently.
//
//   Phase 2: Serial dedup + reheader + index per BAM.
//     - Streaming dedup: (qname, flag) keyed per-locus, with bi:Z/bz:Z
//       comma-token union (preserves contig support evidence from
//       overlapping assembly windows). Full BGZF thread pool per BAM.
//     - @PG stamp: chained onto existing PG chain.
//     - .bai index: native sam_index_build.
//     Idempotent: auto-skips when header already has svaba_postprocess PG.
//
//   Phase 3: Sort + dedup + filter bps.txt.gz.
//     Memory-bounded sort (in memory up to --table-mem, temp run files
//     beyond it; same output either way). Canonical AB==BA
//     dedup; winner = PASS row first, then highest maxlod, then lowest
//     somlod. Outputs: .sorted, .sorted.dedup, .sorted.dedup.pass,
//     .sorted.dedup.pass.somatic.
//
//   Phase 4: Filter r2c.txt.gz to PASS / PASS+somatic contigs.
//     Single streaming pass writing two gzipped outputs, keyed on the PASS
//     cname sets collected during Phase 3.
//
//   Phase 5: Split-by-source (optional, --split).
//     For each dedup-eligible suffix (weird/corrected/discordant), reads
//     the BAM and routes records by the first 4 chars of QNAME into
//     per-prefix BAMs. Each prefix BAM is then sorted + indexed.
//     Output: ${ID}.${suffix}.${PREFIX}.bam(.bai).
//
// CLI:  svaba postprocess -i <ID> [-t THREADS] [-m MEM] [-v V]
//                         [--sort-only | --dedup-only] [--split]
//                         [--sv-maxlod X] [--indel-maxlod X]
void runPostprocess(int argc, char** argv);

#include <cstddef>
#include <string>

// Phase 3 only: ${id}.bps.txt.gz -> ${id}.bps.sorted / .sorted.dedup /
// .sorted.dedup.pass / .sorted.dedup.pass.somatic (.txt.gz). Returns the
// number of input rows. No-op (returns 0) when the input is absent.
// Non-INDEL PASS rows with maxlod < sv_maxlod are kept out of the .pass
// files (they stay in .sorted.dedup). kDefaultSvMaxlod is the recommended value.
inline constexpr double kDefaultSvMaxlod = 8.0;
// Same for INDEL PASS rows with maxlod < indel_maxlod (2.8.0). svaba run's
// LOWLOD gate (--lod, default 1) is deliberately loose; at that level most
// somatic indel calls in homopolymer runs >= 9 bp are sequencing errors.
inline constexpr double kDefaultIndelMaxlod = 3.0;
std::size_t sortDedupFilterBpsFiles(const std::string& id, int verbose,
                                    double sv_maxlod = kDefaultSvMaxlod,
                                    double indel_maxlod = kDefaultIndelMaxlod);
