# Changelog

All notable changes to svaba are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and svaba follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html)
(`MAJOR.MINOR.PATCH`):

- **MAJOR** — incompatible changes to output schemas (e.g. `bps.txt.gz`
  columns), the VCF representation, or CLI behavior that breaks existing
  pipelines.
- **MINOR** — new functionality (subcommands, flags, outputs) that is
  backward compatible.
- **PATCH** — bug fixes and internal changes with no interface impact.

## How versioning works in this repo

- The human-edited version and date are the two constants
  `SVABA_VERSION` / `SVABA_DATE` in
  [`src/svaba/SvabaOptions.h`](src/svaba/SvabaOptions.h). To cut a release,
  bump those, add a section here, and tag the commit (`git tag vX.Y.Z`).
- The **build commit** is stamped automatically by CMake at build time into
  a generated header (`SvabaGitVersion.h`) — no manual step. `svaba
  --version` prints the semantic version plus that commit (and `describe`,
  and a `dirty` flag if the working tree had uncommitted changes), so a
  binary's exact provenance is recoverable even from a Docker image whose
  `.git` was removed. The commit also appears in the run startup banner and
  in the `@PG` lines of output BAMs.
- If svaba is built from a non-git source tree, the commit shows as
  `unknown` and `--version` prints only the semantic version.

## [Unreleased]

### Removed
- The vendored String Graph Assembler (`src/SGA`, 236 files) and svaba's
  interfaces to it (`SvabaAssemblerEngine`, `SvabaOverlapAlgorithm`,
  `SvabaASQG`, `SvabaAssemble`, `KmerFilter`). svaba 2.x has assembled with
  fermi-lite only; SGA was reachable only by compiling with
  `-DSVABA_ASSEMBLER_FERMI=0`, which is now a compile error. Calls are
  unchanged. `gzstream` (the gz output stream svaba uses for its tables)
  moved from `src/SGA/Util` to `src/svaba`.
- `--min-overlap`, `--error-rate` and `--rounds` (SGA parameters; parsed and
  ignored since 2.0) are no longer accepted.
- `--ec-type s` (SGA k-mer correction) is rejected. It had no corrector
  behind it in 2.x and silently ran with no error correction, like
  `--ec-type 0`. The accepted values are `f` (BFC, the default) and `0`.
- The `SGA minOverlap` figure and the `seedLength` line are gone from the
  startup log.

### Fixed
- `--jabba`: the GC / mappability correction under-corrected libraries with
  strong GC bias (a low-GC to high-GC depth ratio of 0.89 -> 1.31 stayed at
  that after "correction" in one tumor; now 1.00 -> 1.03). The loess curve is
  fit to depth relative to its 5 Mb neighbourhood, and that neighbourhood
  median carries its own bias, which flattened the curve; the fit now iterates
  until the curve settles. Outlying bins are also now trimmed by corrected
  rather than raw depth: in a biased library the lowest raw counts are just
  the bins at one end of the GC range.
- `svaba run` now exits non-zero when it did not produce its outputs. Before,
  it exited 0 after an option error (missing `-G`, unreadable `--annotation`
  or `--me-fasta`), and also when `bps.txt.gz`, `discordant.txt.gz`,
  `runtime.txt` or `contigs.bam` could not be written (full disk): the run
  printed its completion banner over truncated files. Write errors on these
  and on the per-thread `--dump-reads` files are now checked; the run stops,
  names the file and exits 1.
- A failure inside a worker thread (unreadable BAM region, write error,
  database error) no longer ends in `std::terminate`. The first error is
  logged with its region, the other workers stop taking regions, and
  `svaba run` exits 1 without the completion banner.
- An input BAM with no index is rejected at startup, before the BWA index is
  loaded and before any output file is opened. Before, the run truncated the
  outputs of an earlier run with the same `-a` and then aborted in a worker.
- `--learn-only` no longer opens (and so truncates) `bps.txt.gz`,
  `discordant.txt.gz`, `runtime.txt` and `contigs.bam` of a finished run with
  the same `-a`. Output files are now opened after all startup checks.
- Thread safety: the set of read groups already warned about
  (`getIsizeCutoff`) was read and written by all workers with no lock. A BAM
  whose reads carry a read group that insert-size learning did not sample
  makes every worker insert into it at once. Now locked. The region counter
  is atomic and each BAM walker has its own copy of the read filter (its
  pass/fail counters were shared). Calls are unchanged.
- `--dump-reads`, `r2c.db`: reads that are also written to
  `discordant.bam` got a doubled name prefix in `reads.read_id`
  (`t001_83_t001_83_...`) and, because the doubled name matched nothing,
  `support = none` with empty `split_bps` / `disc_bps`. No row had
  `support = disc` or `both`. The database rows are now written before the
  reads are renamed for the dump BAMs. Databases from 2.x runs up to this
  fix lack discordant support, and they also show `none` for split-supporting
  reads that were written to `discordant.bam` (about 5% of the split rows on
  a simulated 30x pair). Rows with a normal `read_id` are correct.
- `--dump-reads`, `r2c.db`: rows are committed with each batch of regions a
  thread flushes. Before, each per-thread database held one transaction for
  the whole run: nothing was readable or recoverable until the end, the
  write-ahead log grew to the size of the data (85 GB per thread on a
  7-BAM genome), and the final commit and checkpoint took 2.5 hours.
- `svaba run` removes per-thread `--dump-reads` files
  (`ID.thread<N>.{r2c.db,discordant.bam,corrected.bam}`) left by an earlier
  run with the same `-a`. Before, a rerun appended to the old databases and
  aborted on the first repeated contig name, and files of higher-numbered
  threads from a run with more threads were merged into the new result by
  postprocess.
- `svaba postprocess`: the merge of the per-thread `r2c.db` files can be
  restarted. Each source is recorded in the target in the same transaction
  as its rows and is deleted as soon as that transaction commits (so the
  merge no longer needs room for a second copy of everything). A rerun after
  an interrupted merge continues with the files that are left; before, it
  deleted the half-merged target and started from the remaining files,
  silently losing the rows of the file that had been renamed to the target.

### Added
- `svaba jabba-cov -i IN -o OUT` redoes the correction of an existing
  `--jabba` coverage file from the raw counts, GC and mappability it holds
  (no BAM or reference), to bring files from an older svaba up to date.
- `svaba run --jabba-hets SITES` writes `${ID}.jabba.hets.txt.gz`: REF and ALT
  read counts at known SNP sites (e.g. `hapmap_3.3.hg38.vcf.gz`) in tumor and
  normal, counted while svaba reads the BAMs, for `jba --hets`. With it JaBbA
  estimates purity and ploidy from allele fractions instead of from coverage
  alone. This replaces a separate hetpileups run and has the columns of its
  `sites.txt`. The counting rule is that pipeline's (Rsamtools pileup as
  called by `bamUtils::mafcount`): every mapped record covering a site
  counts, duplicates, secondary and supplementary alignments included, at any
  MAPQ, both mates of an overlapping pair, for bases of quality >= 20.
  Checked against hetpileups' own `Pileups.R` on two tumor/normal pairs
  (7,766 of 7,766 sites identical, all four counts) and against
  `samtools mpileup -A -B -x -q 0 -Q 20 -d 0 --ff UNMAP`. Differences from
  hetpileups: no depth cap (its `--maxdepth`), only biallelic single-base
  SNPs are read from the site list (it writes the others with no ALT count),
  and the first record of the site file is counted (its header-skipping loop
  drops it).
  Needs a tumor and a normal BAM. `--jabba-hets` turns `--jabba` on. One file
  per tumor BAM (`${ID}.t001.jabba.hets.txt.gz`, ...), each with the pooled
  normal counts; by default only sites where the normal shows both alleles
  are written (hetpileups' default), `--jabba-hets-all` writes every site.
  Counts do not depend on `-p`; sites in regions the run did not read in full
  are left out. Without the flag nothing is allocated, counted or written
  (`JabbaHets.cpp`).
- `svaba jabba-hets -t T.bam -n N.bam -s SITES -a ID [-p N]` does the same
  counting as a standalone pass over the BAMs, for runs that already exist.

### Added
- `svaba run --jabba` writes `${ID}.jabba.cov.txt.gz`: binned read depth for
  JaBbA, counted while svaba reads the BAMs, so a separate fragCounter pass is
  not needed. Fragment-midpoint counts per bin (`--jabba-window`, default
  1000 bp) use fragCounter's rule (forward read of each proper pair, MAPQ >= 20,
  |TLEN| <= 10000) and match its raw counts exactly: 3,095,689 of 3,095,689
  bins on the HCC1954 CCLE genome. Counts are corrected for GC (computed from
  the reference) and for mappability with a robust loess fit, as fragCounter
  does. The mappability covariate is by default the bin's own share of
  fragments at MAPQ >= 20, so no external track is needed; `--jabba-map FILE`
  (BED/bedGraph, chrom/start/end/score) supplies a mappability track instead,
  which brings the corrected depth closer to fragCounter's (log-scale r 0.995
  vs 0.969 on HCC1954, using fragCounter's own hg19 track). Columns: `seqnames start end gc map
  tumor.reads tumor.corrected [normal.reads normal.corrected] ratio`; `ratio`
  is tumor/normal with a normal, else the corrected tumor depth, scaled to
  mean 1. Each tumor BAM is counted separately: with more than one, a file per
  tumor is written (`${ID}.t001.jabba.cov.txt.gz`, ...), each against the
  pooled normal BAMs, for one JaBbA run per tumor from a joint svaba run.
  Nothing is counted or written without the flag. A `-k` shard writes
  coverage for its own regions only, with the bias fit made on that shard
  (`JabbaCoverage.cpp`).

### Fixed
- The `--bw-*` options (contig-to-genome BWA-MEM scoring) were parsed, shown
  in the help and logged, but never passed to the aligner since the 2.x
  refactor (`ebfa450`, June 2025); every 2.x release aligned contigs with
  bwa mem's defaults whatever was given. They are applied again
  (`SvabaThreadUnit.cpp`). Their defaults are now bwa mem's own (match 1,
  mismatch 4, gap open 6, bandwidth 100), so output without the flags is
  unchanged; 1.x used `--bw-ms 2 --bw-mm 18 --bw-op 32 --bw-bw 1000`.
  Negative values (or `--bw-ms 0`) stop at startup with a message.
- Alignment scores are divided by `--bw-ms` before the score-per-base filters
  (`LOWAS`, the contig-confidence score density rule), which assume a match
  score of 1. The `as1/as2/sub1/sub2` bps columns are on that scale too.

### Added
- Junction refinement (`BreakPoint::refineJunction`): an SV junction is placed
  where the contig has the fewest mismatches against the two references, and
  `homol` / `HOMSEQ` is the exact microhomology (the run of equally good
  placements; a SNP inside it is tolerated). Breakend positions move with it.
  Before, both were the overlap of the two contig alignments, which takes in
  imperfect homology whenever the aligner's scoring lets a fragment run past
  a mismatch. A stretch left uncovered because the aligner clipped at a SNP
  near the junction is read as reference (not as an insertion) when at least
  6 of its bases match with at most 1 mismatch.
- bps column 61 `homol_ne` and `INFO/HOMSEQNE`: the alignment-overlap
  homology, written when it differs from the exact one. The
  `HIGHHOMOLOGY` / `NODISC` / `LOWMATCHLEN` gates use the longer of the two,
  so filtering is as before. Scripts that read sample columns by index need
  to shift by one.
- `test/simulate_hom.py`, `test/score_hom.py`, `test/run_hom_sweep.sh`:
  simulation with planted junction homology (exact, imperfect, diverged
  blocks, SNP near the junction) and an alignment-parameter sweep.

## [2.8.0] - 2026-12-03

### Added
- `svaba postprocess --indel-maxlod X` (default 3), also on `svaba refilter`
  and `svaba tovcf`: passing indels with `maxlod` below the cutoff are left
  out of the `.pass` / `.pass.somatic` tables, the r2c `pass_cnames` table and
  the indel VCF (written with `FILTER=LOWINDELLOD` under `--include-nonpass`).
  They stay `PASS` in the raw and dedup tables, like the `--sv-maxlod` floor.
  Applies to germline and somatic indels; `--indel-maxlod 1` gives the 2.7.1
  call set. Measured by re-running postprocess on the 2.7.1 tables: 10,917-SV
  simulation false call rows 129 -> 56 with 3 true events lost (precision
  98.9% -> 99.5%); HG008 156/58/54 -> 155/54/55 (TP/FP/FN).

### Fixed
- `sim/mix_tumor_normal.sh` subsampled the normal reads for the tumour mix
  with the same seed used to build the pool it draws from, so the mix got more
  normal reads than asked (the "30x, 80% purity" tumour is about 35.5x at 68%).
  The normal now uses a different seed. Existing simulated BAMs were not rebuilt.

## [2.7.1] - 2026-11-30

### Changed
- `WEAKCONTIG` for assembly + discordant SVs (ASDIS): a near-equal second
  placement of a contig fragment (Rule E, XS/AS > 0.8) no longer vetoes the
  call on its own. The discordant cluster joins the same two loci
  independently of the contig placement, and both ends already need
  MAPQ >= 10. The veto stays when the other rules (indels, mismatches, low
  AS) bring the confidence under 0.5 by themselves, on a dead tie (XS == AS),
  and for assembly-only, indel and mobile-element rows. The decision is
  rebuilt from the `contig_conf`, `as` and `sub` columns, so `svaba refilter`
  gives the same result.
- New contig-alignment rule: when a fragment placed far from the rest of its
  contig (other chromosome or > 1 Mb) has a near-equal secondary placement
  within 1 Mb of another fragment, its confidence is set to 0
  (`local_competitor`): the long-range junction has a local explanation.
  Uses the secondaries BWA already reports (>= 90% of the score, up to 10).

## [2.7.0] - 2026-11-28

### Added
- `svaba run --contigs-from BAM`: reuse the contigs and their genome
  alignments from the `contigs.bam` of an earlier run instead of assembling
  and aligning them again. Reads are still walked, error-corrected, aligned
  to the contigs and scored, so this is for re-running after changes
  downstream of assembly (filters, scoring, read crediting). The reference
  sequence table must match; inputs, regions, read filtering and error
  correction are assumed unchanged. `svaba_cloud.sh --contigs-from-gcs URL`
  (`{part}` = shard number) does the same per worker.

### Fixed
- `malloc_trim()` is no longer called when jemalloc is loaded with
  `LD_PRELOAD` on a binary built without `SVABA_USE_JEMALLOC` (checked at
  run time). Suspected cause of the occasional `Fatal glibc error: malloc
  assertion failure in __malloc_arena_thread_freeres` abort at the end of a
  run on the cloud workers.

### Changed
- The read-to-contig index is built only from the contigs svaba keeps (at
  least 1.2x read length and with a genome alignment), i.e. exactly the
  contigs in `contigs.bam`. Shorter or unaligned contigs used to be in the
  index although no breakpoint is ever built from them. A contig with no
  genome alignment is now dropped before an (empty) AlignedContig is made.

## [2.6.5] - 2026-11-28

### Fixed
- Small tandem duplications (about 300-700 bp) lost their discordant
  evidence. The read filter for "outward-facing pairs that are really
  overlapping short fragments" tested `|isize| < max(200, 2*readlen)`, which
  also matches the everted pairs of a tandem duplication up to about
  (fragment length + 300) bp. It now tests the overlap directly: an
  outward-facing same-chromosome pair is dropped only when its two reads are
  less than 10 bp apart on the reference (`RF_OVERLAP_MIN_GAP`; mate end from
  the `MC` tag, else mate start + read length, which errs toward dropping).

## [2.6.4] - 2026-11-26

### Fixed
- Mobile-element events: the DUPREADS gate now counts distinct split-read
  starts over all rows of an event when support is pooled, so a junction
  that credited 0-1 reads itself is no longer vetoed as DUPREADS.

## [2.6.3] - 2026-11-26

### Changed
- `svaba postprocess` sorts the bps and discordant tables within a memory
  budget, like sort(1): rows are held in memory up to the budget, beyond it
  sorted runs go to temp files beside the outputs
  (`${ID}.postprocess.*.run*.tmp.gz`, removed afterwards) and are merged.
  Output is byte-identical whatever the budget. Before, the whole table was
  held in memory (5.5 GB for 8.6M rows) and the largest table a machine could
  postprocess was set by its RAM.
- A failed bps / discordant step now ends with an error message and exit 1
  (it used to abort on an uncaught exception); write errors (disk full) are
  detected.

### Added
- `svaba postprocess --table-mem SIZE` (e.g. `4G`; default 40% of available
  memory; `SVABA_TABLE_MEM` for `svaba refilter`).

## [2.6.2] - 2026-11-26

### Changed
- `svaba tovcf` is now a single streaming pass (`VCFFile::convertStreaming`):
  each bps row is parsed, formatted and freed. Indel records are written as
  they are read; SV records are held as finished text lines and sorted at the
  end (a pair's second record sits at the mate position); rows of a
  mobile-element event are held until the event is complete. The 7-BAM
  whole-genome table (5.1M rows) takes 0.5 GB and 2m16s (2.6.1: 8.2 GB;
  2.6.0: ~28 GB). `--include-nonpass` no longer needs the table in memory.
  Input that is not coordinate-sorted is detected and converted with the
  indel lines held and sorted. `--dedup` keeps the old in-memory path.
- Record order: ties at one position are in input order; in the indel VCF
  the chromosome blocks follow the input (bps) order, which differs from
  BAM-header order only among non-standard contigs.
- `<INS:ME>` records no longer depend on the order of an event's rows: with
  several equally long transduction candidates (or equal poly-A runs) the
  best-supported row (PASS, maxlod) decides. Before, the choice followed
  hash-map order. 21 of the osteo7 MEI records changed SVLEN/TRANSDUCTION;
  the MEI simulation scores the same.

## [2.6.1] - 2026-11-26

### Fixed
- `svaba tovcf` no longer builds a BreakPoint for every row of the input.
  Without `--include-nonpass` (and without `--dedup`), non-PASS rows that no
  writer uses are dropped from the raw line; non-PASS rows carrying an
  `me_event` are kept (they feed their event's `<INS:ME>` record). A
  5.1M-row, 7-BAM whole-genome table needed ~28 GB before and 8.2 GB now.
  Same records as before; the order of records at the same position and the
  ID of a few records (32-bit id collisions with dropped rows) can differ.

### Added
- Low-memory stop: `svaba tovcf` and the `svaba postprocess` bps sort check
  `MemAvailable` while loading and exit with a message when it falls under
  max(1 GB, 5% of RAM), instead of thrashing a machine that has no swap.
  `SVABA_MEM_FLOOR_MB` sets the floor (0 = off).
- `scripts/svaba_cloud.sh --merge` runs postprocess and tovcf under a memory
  cap (`--merge-mem-gb N`, default 85% of RAM; systemd scope, else
  `ulimit -v`) and stops with a message when a step fails.

## [2.6.0] - 2026-11-25

### Added
- **Library-artifact QC during insert-size learning, and chimera-aware SV
  scoring.** Learning now tallies, per read group, up to 50,000 primary
  MAPQ >= 30 reads (at most 5,000 per sampling window) and reports the
  chimeric-read fraction (reads with an `SA` tag), the fraction clipped
  >= 20 bp, and for the chimeric reads: partner on another chromosome, partner
  in a repeat (MAPQ < 20), 1-9 bp microhomology at the junction, and the
  opposite-strand (foldback) share of partners within 1 kb. Written to the
  log, to the new `${ID}.bamqc.tsv` (one row per BAM read group) and to the
  `--bam-params` cache (8 extra columns; older caches load as unflagged).
  A BAM whose chimeric fraction is >= 2% (`HIGH_CHIMERIC_FRAC`; clean WGS is
  0.05-0.5%) is flagged with a WARNING, and its chimeric fraction becomes the
  per-read error floor in that sample's SV (non-INDEL) LOD
  (`BreakPoint::scoreBreakpoint` -> `SampleInfo::modelSelection`), so `maxlod`
  reflects how far the support exceeds the random-chimera background. Indel
  scoring and `somlod` are unchanged; unflagged BAMs score exactly as before.
  `--no-artifact-adjust` keeps the QC and warning but leaves scoring alone.
- **Strict split-read crediting for reads from a flagged BAM**
  (`BreakPoint::splitCoverage`). The rule follows each read's source BAM, so
  one contig is scored as before against clean BAMs and strictly against
  flagged ones. Strict = supplementary records never count (their native
  alignment is mostly clipped, so they pass the r2c-vs-native gate for free).
  Applies to flagged tumors, and to flagged normals only when the run has no
  tumor (a flagged normal paired with a tumor stays lenient so germline
  events are not turned somatic). Indels exempt. Off with
  `--no-artifact-adjust`. osteo7 test regions (5.8 Mb): somatic PASS SVs
  128 (off) -> 27 (error floor only) -> 1 (the known real T1/T2 event);
  47 of 48 germline SVs kept; ALT counts in clean BAMs unchanged; ALT counts
  on germline SVs in the two flagged tumors x0.78. Ablation: adding a 90%
  aligned-fraction, 15 bp anchor, or 20-point score margin removed no further
  false calls and cut flagged-tumor germline support to x0.45-0.5.
  `svaba refilter` has no learned stats and does not apply the floor.
  Motivation: two FFPE-like tumor BAMs (2.5% and 3.2% chimeric) produced
  ~27,000 false somatic SVs in a 7-BAM run.
- **`svaba postprocess --sv-maxlod X` (default 8).** SV (non-INDEL) PASS rows
  with `maxlod < X` are left out of `.bps.sorted.dedup.pass[.somatic].txt.gz`.
  The SV scoring paths have had no evidence floor since the read-count gates
  (LOWSPLITSMALL, NODISC, LOWSUPPORT) were removed in c0ffadb, so weak SVs
  flooded the pass files. The rows keep `PASS` in `bps.txt.gz` and
  `.sorted.dedup` (it is a tunable call-set threshold, not a filter flag), and
  postprocess always prints the cutoff in use. `svaba refilter --sv-maxlod`
  and `svaba tovcf --sv-maxlod` take the same flag (default 8), so the SV VCF
  holds the same SVs as the pass file; with `--include-nonpass` tovcf writes
  the held-out SVs with the new `FILTER=LOWSVLOD`. GIAB HG008 (V0.6 draft): F1 0.51 → 0.77, false
  positives 373 → 51, 2 truth SVs lost; 10,917-SV simulation recall
  93.1% → 92.9%.
- **Mobile-element insertion (MEI) recognition.** An L1/Alu/SVA insertion's
  junction contigs pair a unique insertion-site flank with element sequence
  that BWA can only place on one of the element's many reference copies
  (MAPQ ~0), so svaba reported it as a translocation to a random copy and
  vetoed it (LOWMAPQ / BLACKLIST / COMPETEDISC); only 3' transductions passed,
  as BNDs to the source. Now each contig fragment is matched against built-in
  L1HS / AluY / SVA_F consensus sequences (`tracks/mobile_elements.fa`, a 13-mer
  colinear-chain index; `--me-fasta FILE` replaces the set, `--no-mei` turns it
  off). A junction between a unique anchor and an element fragment that is
  *not* confidently placed (MAPQ < 20, and not within 1 Mb of the anchor --
  otherwise it is an ordinary SV ending in a reference repeat) is scored on
  the anchor alone (new `score_mei`: the element side's MAPQ / NM / AS /
  match length / blacklist are not gated). Junction rows at one site are
  grouped into an insertion event, with 3' transductions (partnered, orphan,
  and from non-reference source elements) attached by their shared site and
  source, and read support is pooled per sample across the event's junctions
  before the LOD model runs. A single-alignment contig whose soft clip is
  element sequence (BWA did not place it at all) now yields a single-breakend
  row (`pos1 == pos2`, element side virtual) scored the same way. Three
  checks keep SVs whose partner lies in a reference repeat from being
  relabelled as insertions: the element sequence also present within 3 kb of
  the anchor in the reference; discordant mates mapping confidently (mean
  MAPQ >= 30) at the element-side placement; and a confidently placed distant
  junction at the site whose partner is not just downstream of a reference L1
  3' end (so not a partnered transduction) -- that event is dissolved unless
  one of its junctions carries a poly-A tail. `svaba tovcf` writes each event as one
  `<INS:ME:LINE1|ALU|SVA>` record (`<INS:ME>` for orphan transductions) with
  `SVLEN`, `MEINFO=NAME,START,END,POLARITY`, `POLYA`, `TSDLEN`, `TRANSDUCTION`
  and `EVENT` (`--always-bnd` keeps the old BND pairs). MEI simulation
  (`test/run_mei_test.sh`, 56 somatic + 11 germline insertions aligned to the
  full genome): somatic recall 12/56 → 52/56, no germline insertion called
  somatic, no false positives, every `<INS:ME>` record of the right family and
  polarity; main test suite calls unchanged.

### Changed (breaking)
- **`svaba tovcf` now requires `-G/--reference-genome`** (a faidx-indexed
  FASTA). SV REF bases come from it, because records are now left-shifted
  through microhomology and symbolic `<DUP>`/`<INV>` POS can be a padding
  base svaba does not store. The path is also written to `##reference=`.
- **SV VCF coordinates follow the Manta convention.** With microhomology of
  length h a junction has h+1 equivalent placements; svaba reports a `+`
  breakend at its right-most and a `-` breakend at its left-most. tovcf now
  emits the placement whose first coordinate is left-most, plus
  `CIPOS`/`CIEND` (new INFO keys, Number=2) for the slide range: `CIPOS=0,h`;
  `CIEND=0,h` for `<DEL>`/`<DUP>` (END moves with POS) and `-h,0` for `<INV>`
  (END moves the other way). BND pairs: b1 left-most with `CIPOS=0,h`, the
  mate at the coupled position with `0,h` (opposite strands) or `-h,0` (same
  strands). bps.txt.gz positions are unchanged.
- **`svaba refilter` writes the same files as `svaba run` + `svaba
  postprocess`**: `ID.bps.txt.gz` plus `.sorted`, `.sorted.dedup`,
  `.sorted.dedup.pass`, `.sorted.dedup.pass.somatic` (the postprocess bps
  sort/dedup/filter code, not a copy). It no longer writes the legacy
  `ID.svaba[.unfiltered].germline.{sv,indel}.vcf`; run `svaba tovcf` on the
  `.sorted.dedup` file as for a fresh run. It refuses an `-a` that would
  overwrite its input, and rejects unknown options.
- **Indel per-sample block gains a trailing `CN` field** (bps and indel VCF
  FORMAT): reads with an indel CIGAR within 4 bp of the call. The normal's CN
  feeds the somatic veto, so refilter needs it.
- **`bps.txt.gz` v8: two new trailing core columns `me_info`, `me_event`**
  (cols 59-60, mobile-element insertion annotation, `.` when none).
  `me_info` = `FAMILY/NAME/CSTART-CEND/STRAND/POLYA/SIDE` (e.g.
  `L1/L1HS/5243-5390/+/0/2`; `TD/<source>/1-<len>/./<polyA>/<side>` for a
  transduction junction), `SIDE` = the breakend that is element / source
  sequence (1 or 2) or 3 when the element is the inserted sequence between two
  anchored ends. `me_event` groups the rows of one insertion. Older files still
  parse; refilter re-scores MEI rows from `me_info`.
- **`bps.txt.gz` v7: two new trailing core columns `matchlen1`, `matchlen2`**
  (cols 57-58, per-end contig-alignment match length). Readers that locate the
  sample block by its `t`/`n` prefix (refilter, tovcf, `docs/bps_explorer.html`)
  handle both layouts; older files still parse.

### Changed
- **fermi-lite error correction: ~23% less CPU, identical output.**
  `fml_correct_core` sized BFC's k-mer hash with a 20-bit partition prefix
  (`l_pre`), i.e. ~1M mostly empty partitions per call -- per local
  assembly. For k <= 35 the prefix is now capped at 12 bits (the 2k-bit key
  is still kept whole). 10,917-SV simulation, 16 threads: `svaba run` wall
  39:42 -> 32:31, CPU 37,655 -> 30,705 s (sys time halved), peak RSS
  7.3 -> 6.7 GB; calls, VCFs and contigs byte-identical (`SeqLib/fermi-lite/bfc.c`).

### Fixed
- **`svaba postprocess` corrupted bps rows past 4 GiB.** The in-memory bps
  sort indexed its slab with 32-bit offsets, so on a bps.txt.gz that inflates
  to more than 4 GiB (a 7-sample WGS: 8.7M rows, 4.9 GB) every later row was
  read from the wrong place: rows spliced together, 13% of sorted rows had
  the wrong column count, and the pass files lost or garbled calls.
  Offsets are now 64-bit (`SvabaPostprocess.cpp`).
- **bps parser misread rows with a colon in a core column.** The parser
  told the optional core columns from the per-sample `GT:AD:...` blocks by
  "contains no ':'", but GRCh38 HLA contig names contain colons (e.g.
  disc_cluster `FR_chr1_19473016___HLA-DQB1*02:02:01_3513`). Those rows
  were parsed as legacy rows, with sample blocks read from the wrong
  columns (tovcf/refilter: "N extra trailing token(s) ignored"). A sample
  block is now recognized by its genotype prefix (`0/1:`, `./.:`) instead
  (`BreakPoint.cpp`).
- **Only the first tumor BAM was checked against the reference.** `svaba run`
  compared contig count and names of `-t` #1 with the bwa index and never
  looked at the other BAMs, although every read's contig id is interpreted
  against the reference. Now every `-t`/`-n` BAM must match the reference's
  contig names *and* lengths in order. Extra contigs appended after the last
  reference contig (e.g. oncoanalyser's `phix`) are allowed when the BAM
  index shows no reads on them, and are logged; otherwise svaba exits naming
  the BAM and contig. `--override-ref-check` was parsed but never read; it
  now skips this check (with a warning), and the error text names it
  correctly (it said `--override-reference-check`).
- **`discordant.txt.gz` varied between identical runs.** The same discordant
  cluster (same id) is often formed by several 25 kb windows. Each worker
  thread collected its windows' clusters in a map keyed by id until a memory
  flush, so a duplicated cluster was written once when its windows happened to
  share a thread's batch and once per thread otherwise -- and when the copies'
  read counts differed, which one survived depended on order. Calls were never
  affected (each window scores against its own clusters), but the file, and
  the join from a bps `disc_cluster` id to it, changed run to run. `svaba run`
  now writes every window's clusters, and `svaba postprocess` sorts the file
  and keeps one row per cluster id (most reads, ties by line), so it is
  byte-identical across runs and `-p`. New test check G7.
- **DUPREADS vetoed real one-sided junctions.** The gate counts distinct
  split-read start positions, using `Position()`; reads crossing a junction
  whose far side does not map (an MEI, or any junction into unplaceable
  sequence) are all soft-clipped there, so every read with its clip on the
  left started at the junction and the call looked like one duplicated
  molecule. It now uses each read's unclipped 5' end (strand-aware, as
  duplicate marking does).
- **`svaba postprocess` bps dedup dropped true calls.** Per duplicate
  breakpoint pair it kept the row with the *lowest somlod* regardless of
  confidence, so a filtered copy of the same junction from a neighbouring
  assembly window (BLACKLIST, LOWMAPQ, …, or an `NA` somlod, which parsed to
  −1e30) displaced the PASS somatic copy. The winner is now PASS first, then
  highest maxlod, then lowest somlod. On the 10,917-SV simulation this
  recovers 54 true events (recall 92.4% → 92.8%, precision unchanged).
- **Indel junction kmer taken from the wrong place on flipped contigs.**
  `junctionKmer()` converted the indel's contig position to assembly-native
  orientation, but an indel's `seq` is the BAM/genome-forward contig, so on
  flipped contigs the "junction" kmer (bps col 53) was ordinary reference
  sequence ~tens of bp away. The somatic-safety kmer net then counted plain
  reference reads in the normal as alt support (`KC` > 0) and flipped true
  somatic indels to germline. Indel `jxn_kmer`/`KC` values change; SVs are
  unaffected. Simulation chr1–3: small-indel recall 94.8% → 95.3%.
- **Near-indel normal veto narrowed.** Normal reads counted as "nearby"
  evidence (`CN`) for an indel now must carry the same kind of indel (D vs I)
  of length ±1 bp within ±4 bp, instead of any indel of any length. Small
  effect in practice (+1 indel on simulation chr1–3), but it removes a path
  by which unrelated homopolymer slippage in the normal could veto a call.
- **Per-thread contig buffer back to 250** (`THREAD_CONTIG_LIMIT`, was 5,000
  since 2025-06). Workers hold contigs plus their reads and r2c records until
  the limit, so RSS climbed through the run (chr1 at `-p 24`: 9.6 → 14.1 GiB;
  with 250 it stays flat at ~9.7 GiB). Output is identical.
- **`svaba postprocess` contigs BAM was left unsorted and unindexed** on
  machines with less than `threads × -m` of RAM: samtools sort allocates its
  whole buffer up front (default 2G × 24 threads = 48 GB) and failed with
  "couldn't allocate memory for bam_mem". `-m` is now capped so all
  concurrent sort threads fit in half of MemAvailable (logged when capped).
- **Symbolic `<DEL>`/`<DUP>`/`<INV>` POS, END and SVLEN** were the raw
  breakends: DEL END was the first retained base (|SVLEN| one too large), DUP
  and `--` INV POS was the first affected base instead of the padding base
  before it, and microhomology (matched by both contig fragments) shrank DELs
  and grew DUPs by its length. POS is now the padding base and END the last
  affected base of the left-most placement, so |SVLEN| = END - POS is the event
  size (for INV, the size at that placement).
- **`FORMAT/PL` header** declared `Number=.,Type=Float`; now
  `Number=G,Type=Integer` (bcftools no longer warns).
- **`svaba refilter` did not reproduce run verdicts.** The contig sequence and
  per-end matchlen are not in `bps.txt.gz`, so re-scoring tripped TOOSHORT on
  assembly-only calls and LOWICSUPPORT on inter-chromosomal ASDIS calls. The
  scorer now uses the `ctglen` column when the sequence is absent and reads
  the new `matchlen1/2` columns (an older file without them skips the matchlen
  gates). The bps `somatic` value `NOTSET` (BLACKLIST rows) now round-trips
  instead of becoming `0`.
- **Indel LOD scored a different alt count than it printed.** Cigar-supported
  reads were added after the per-sample alt was computed, so LO used the
  split-read count while AD printed max(split, cigar). alt is now recomputed
  after the CIGAR scan (LO can only rise; on the test suite 14 of ~330
  indels moved, no verdict changed).
- **refilter now applies the run's post-scoring somatic veto** (a somatic
  indel at a germline PASS indel's site is not somatic).
- **VCF `SOMATIC` flag** now requires the bps verdict (`somatic` = 1) as well
  as `SOMLOD >= --somlod`. A hard somatic veto prints as `0` in bps.txt.gz, so
  the old `!= FAILED` test could not see it after a round trip and re-flagged
  vetoed calls with a high SOMLOD.

## [2.5.0] - 2026-08-18

### Added
- **`svaba extract-pairs` accepts a multi-record FASTA** as `-f`. The file
  format is auto-detected from the first non-empty line, so `-f` now takes a
  FASTA, a plain one-sequence-per-line list, or a `bps.txt[.gz]` dump (plain
  or gzip in every case). A record's name is the first whitespace-delimited
  token of its `>` header; wrapped sequence lines are concatenated; duplicate
  names are uniquified (`name`, `name.2`, …) so each record keeps its own
  row; records with an empty sequence are skipped with a warning.
- **`--counts` gained an `n_unique_qnames` column** — the number of distinct
  read pairs (QNAMEs) carrying each query, alongside the existing
  `n_unique_reads` (distinct mates). A pair whose two mates both match counts
  once in the new column and twice in the old one.

### Changed
- **`--counts` works for every query source, not just `bps.txt[.gz]`.** The
  row id is the `bp_id` (bps), the FASTA record name, or the sequence itself
  (`-s` / plain list); the header labels follow (`bp_id`/`jxn_kmer` vs
  `seq_name`/`sequence`). For FASTA / plain / `-s` queries every query gets a
  row, including ones that matched nothing (zero counts are a real answer for
  a small probe set); `bps` input still lists only ids with at least one
  match. The previous "`--counts` requires `-f` to be a bps file" error is
  gone; `--counts` remains incompatible with `--no-pairs`.
- **`--counts` writes CSV when the output filename ends in `.csv`** (RFC-4180
  quoted), TSV otherwise. Existing TSV output is unchanged apart from the
  appended fifth column.

## [2.4.0] - 2026-06-25

### Added
- **Recurrent 5′ soft-clip "tag" detection + auto-trim.** An untrimmed 5′
  molecular tag (UMI / inline barcode / adapter / library spacer) mismatches the
  reference at the read's 5′ end on nearly every read. That mismatch lands at the
  leading edge of each read's overlap with its neighbor, which breaks the overlap
  (string-graph) assembly genome-wide — so svaba can silently lose calls on an
  otherwise-fine BAM (measured: 133→94 calls on a 2 Mb region with a synthetic
  5 bp tag).
  - **Detect during learning:** `BamReadGroup::addRead` accumulates a
    5′-soft-clip-length histogram (strand-aware) and `detectTag()` flags a sharp
    short-clip spike (≥20% of reads at the modal length, ±1 bp) as a tag,
    classifying *fixed-sequence* (adapter/spacer) vs *variable* (UMI).
  - **Warn:** a prominent per-read-group `WARNING` naming the length, fraction,
    and fixed sequence (or "likely UMI"), with a pointer to trim upstream.
  - **Record + propagate:** `tag_trim_5p` is written to the `.learn.tsv.gz` and
    to the `--bam-params` cache, so scatter-gather shards reuse the detected
    value with no re-detection.
  - **Auto-trim:** svaba trims `min(5′-softclip, L)` bases off each read's 5′ end
    before assembly (`svabaRead::TrimTag5p`). Self-targeting (only clipped,
    non-genomic bases up to `L`; a long split-read clip keeps everything past
    `L`) and assembly-only (the original BAM record/CIGAR is untouched, so r2c,
    scoring, and coordinates are unaffected).
  - **Flags:** `--tag-trim N` forces N bp; `--no-tag-trim` disables the action
    (detection + warning still run).
  - Verified: auto-trim fully recovers the broken assembly (94→133, exact match
    to the untagged control); inert and byte-identical on clean BAMs (no false
    positives).

## [2.3.3] - 2026-06-25

### Fixed
- **`--max-cov` no longer changes the error model of clean reads in the same
  window.** The weird-coverage subsample demotes pileup reads out of fermi
  assembly to cut the (super-linear) assembly cost, but it had *also* removed
  them from BFC k-mer **training**. Because BFC auto-learns `k` and its k-mer
  spectrum from the pooled window reads, capping a pileup changed how *every*
  read in that ~25 kb assembly window was error-corrected — silently re-calling
  (and sometimes dropping) clean variants nowhere near the pileup.
  - Diagnosed on a clean somatic Alu–Alu deletion at `chr1:44147919/44149082`
    (somlod 2.14): instrumentation showed **0 of its breakend reads were
    demoted** — every demoted read was in a pileup ~9 kb upstream — yet the call
    vanished at `--max-cov 100`, and only with error-correction on (`--ec-type 0`
    never produced it). The coupling was the window-global BFC spectrum, not the
    coverage measure (which is already per-base).
  - **Fix:** demoted reads now carry `svabaRead::cov_demoted` and remain in the
    BFC **training** pool (Phase 1) while staying excluded from the correction
    pool and from fermi. Training is ~linear and cheap, so the k/spectrum match
    the no-cap run → reads elsewhere correct identically → the call returns
    **byte-identical** (same somlod/maxlod/FILTER; only the contig serial
    differs). Measured chr1 runtime give-back: ~+27 s CPU (~1.5%), i.e. the
    `--max-cov` speedup is preserved.
  - Remaining cap-vs-no-cap differences are now only the unavoidable fermi-graph
    effect of not assembling a pileup, confined to the marginal (somlod ≤ 3)
    tier. An env-gated probe `SVABA_DEBUG_SUBSAMPLE=1` reports per-region
    demotion counts and the max weird-coverage seen.

## [2.3.2] - 2026-06-25

### Fixed
- **Byte-identical output across runs (determinism, part 2).** After 2.3.1 made
  the *calls* deterministic, two remaining sources of run-to-run variation
  remained, both cosmetic but enough to make a plain `diff` of the output look
  different:
  - **`bp_id` (bps col 52) was thread-derived.** The old format
    `bpTTTNNNNNNNN` encoded the worker-thread ID + a per-thread counter, so the
    same variant got a different id depending on which thread (and in what
    order) processed its region. The `bi:Z` BAM tag, `r2c.db`
    `split_bps`/`disc_bps`, and the VCF `EVENT` field all key on it, so those
    joins weren't reproducible across runs either. It is now derived from the
    BP's stable content (contig name + both breakends + their contig positions +
    SV kind) via FNV-1a → `bp` + 16 hex digits. The same BP yields the same id
    across runs, threads, and `-p` settings; the tuple uniquely identifies a BP,
    so the hash can never merge two distinct variants onto one id.
  - **`svaba postprocess` bps sort could reorder equal-key rows.** The sort
    (`std::sort`, unstable) keyed on coords + maxlod, so rows with identical
    keys were left in worker-thread emission order. Added a final total-order
    tie-break on the raw line bytes (now deterministic), so the sorted output is
    stable.
  - **Result:** a plain `diff` of `.bps.sorted.txt.gz` (and the
    `.dedup` / `.pass` / `.pass.somatic` subsets) is now `0` across runs.

### Changed
- **`bp_id` format** changed from `bpTTTNNNNNNNN` (thread+counter) to `bp` + 16
  hex digits (content hash). Tools that treat bp_id opaquely (all of svaba's
  own — `extract-pairs`, the viewers, the r2c/VCF joins) are unaffected;
  anything that parsed the old thread+counter layout must adapt.

## [2.3.1] - 2026-06-24

### Fixed
- **Nondeterminism under multithreading (`-p > 1`).** Identical inputs and
  command produced different calls run-to-run: ~0.3% of all breakpoints, and
  ~8% of the somatic-PASS subset (somatic classification is a threshold on the
  sensitive `somlod`, which amplifies any upstream wobble). Confirmed by
  bisection: deterministic at `-p 1`, nondeterministic at `-p 8`, and
  deterministic again with error-correction disabled (`--ec-type 0`).
  - **Root cause:** the BFC error-corrector auto-learns its k-mer size from the
    reads, but that value was **cached in the per-thread BFC object, which is
    reused across regions** (an alloc-reuse perf optimization). So `k` was
    frozen from whichever region a worker thread processed *first*. Because
    region→thread assignment is nondeterministic with multiple threads, the EC
    k-mer — and therefore error-correction, assembly, and the entire call set —
    varied between runs.
  - **Fix:** re-learn `k` from each region's own reads on every `BFC::Train()`
    (SeqLib), rather than caching it; an explicit `SetKmer()` still pins it
    (`kmer_fixed`). The count-hash allocation is still reused when consecutive
    regions resolve to the same `k`, so the perf optimization is preserved.
    **Verified:** `-p 8` now produces byte-identical calls to `-p 1`, and
    repeated `-p 8` runs are identical.
  - **Behavior change:** results differ slightly from 2.3.0 for regions whose
    own learned `k` differed from the frozen one — this is the corrected,
    reproducible output. (Not an RNG; there was no missing seed.)

## [2.3.0] - 2026-06-23

### Added
- **`--max-normal-weird-cov N` (opt-in, 0 = off) — somatic-safe artifact skip.**
  In any sub-region where the **normal** weird-read coverage exceeds `N`, the
  reads are dropped from assembly + error-correction + r2c + scoring entirely
  (DP coverage and discordant clustering already happened, so both are
  unaffected). Rationale: a pathological *normal* weird-read pileup is a shared
  artifact/repeat, and a somatic event requires a **clean** normal — so skipping
  these regions can never drop a somatic call. It is keyed on the **normal** only
  (a tumor-only pileup, which could be real somatic, is never skipped), which is
  what makes it somatic-safe by construction. Targets the few high-pileup regions
  that dominate runtime even after `--max-cov`: measured ~40%+ region-time
  reduction once it fires. The threshold must sit above germline weird-coverage
  (which scales with normal depth); ~200 is reasonable for deep WGS normals.
  Validate recall/precision on the sim panel at your depth before relying on it.
  Implemented cross-walker in `SvabaRegionProcessor::process` (after discordant
  clustering, before BFC), querying each normal walker's `weird_cov`.

## [2.2.1] - 2026-06-23

### Fixed
- **`--max-cov` was dead code; now enforced.** The per-position weird-coverage
  subsampler (`subSampleToWeirdCoverage`) had its only call site commented out in
  `svabaBamWalker::readBam`, and `walker->max_cov` was never wired to
  `opts.maxCov` — so the cap was parsed, stored, and even logged ("Max cov to
  assemble: N") but never applied. High-weird-coverage pileups therefore flooded
  the BFC + fermi-assembly + r2c pipeline (the dominant cost on deep regions),
  which is why high-depth windows had outsized runtime despite `--max-cov 100`.
  Fix: wire `walker->max_cov = opts.maxCov` in `SvabaRegionProcessor`, restore
  the call guarded by `if (get_coverage && max_cov > 0)`.
  - **Demote, don't delete.** Where per-position **weird-read** coverage exceeds
    the cap, the excess reads are not discarded — they're **demoted to
    second-class** (`to_assemble=false`): excluded from fermi assembly + BFC
    error-correction (the read-count-scaling costs, ~43% of compute on deep
    regions = the speedup) but **kept** in the read set so they are still
    r2c-aligned, discordant-clustered, and scored. This preserves support for
    very-high-coverage real events (amplicons / double-minutes) and — critical
    for somatic safety — never samples away a normal read that could refute a
    somatic call. Deterministic hash-by-qname (mate pairs demoted together);
    symmetric across tumor/normal. `--max-cov 0` disables it.
  - **Behavior change:** results differ from 2.2.0 only in regions whose
    weird-read coverage exceeds the cap; validate recall/precision on the sim
    panel before relying on it for calling.

## [2.2.0] - 2026-06-22

### Added
- **`--bam-params FILE` / `--learn-only` — cache insert-size learning across a
  scatter-gather run.** `learnParams()` samples up to ~1 M reads/window across
  every chromosome midpoint (≈ many millions of reads, ×2 for tumor+normal) to
  estimate per-read-group insert size — and it ran on **every** `svaba run`
  regardless of `-k`. In a 322-shard scatter that genome-wide sweep (+ 5.4 GB
  index load) was paid 322×, ≈ 5 CPU-min/shard of pure redundant overhead (≈ a
  quarter of the total CPU-h) plus billions of random reads against the shared
  BAM disk. Now: `svaba run --learn-only --bam-params p.tsv` learns once and
  writes a tiny TSV; every shard runs `--bam-params p.tsv` to LOAD it and skip
  the sweep entirely. The cache stores per-RG `isize_median`/`sd_isize` + per-BAM
  `readlen/mapq/isize` maxima, matched to the run's BAMs by path; if the file is
  missing/incomplete svaba transparently learns (and writes it). No effect on
  results — only on how insert size is obtained.

## [2.1.2] - 2026-06-22

### Changed
- **Contig-alignment confidence now penalizes alignment non-uniqueness.**
  `scoreContigAlignment` gained Rule E: when BWA's suboptimal score `XS`
  approaches the primary `AS` (`XS/AS > 0.80`, scaling to a full penalty at a
  dead tie), the contig has another near-equal placement — a repeat / paralog /
  segmental-dup locus that BLATs to many sites — so `contig_conf` is lowered and
  the existing `WEAKCONTIG` gate catches it. The `as_xs_gap` signal was already
  computed but unused; the prior confidence measured only absolute quality
  (mismatch rate, AS-density), not multi-mapping. Targets the dominant remaining
  false-positive mode: weak/ambiguous contig alignments svaba treated as
  confident. Caller-side → needs a fresh run. The per-breakend `contig_conf`
  (bps cols 40/41) is unchanged in meaning, just better calibrated; `benchmark.py
  --events-out` now also records it (min over breakends) so it can be tuned as a
  slider in `docs/sim_commit_compare.html`.

## [2.1.1] - 2026-06-22

### Fixed
- **Span-0 FR discordant false somatics.** `score_dscrd`'s `LOWSPANDSCRD` gate
  guarded on `getSpan() > 0`, but an intrachromosomal same-position discordant
  cluster has `getSpan() == 0` — a degenerate zero-length "deletion" formed when
  mildly-over-insert FR pairs (tagged discordant by a low insert cutoff) collapse
  to a single base. These leaked straight to `PASS` as false somatic DSCRD calls
  (e.g. 312 of 319 somatic-PASS DSCRD at 10× in the sim panel). Changed the guard
  to `getSpan() >= 0`, so span-0 FR clusters are correctly labeled `LOWSPANDSCRD`;
  interchromosomal events (`getSpan()` = −1) remain excluded. Caller-side → needs
  a fresh run.

## [2.1.0] - 2026-06-21

Backward-compatible feature additions plus a batch of false-somatic / coordinate
correctness fixes accumulated since 2.0.0. The `bps.txt.gz` and VCF additions are
trailing/additive (older parsers that read by name or early columns are
unaffected), so this is a MINOR release. See [`CLAUDE.md`](CLAUDE.md) for the
full engineering notes. Versioning is now Claude-maintained (see CLAUDE.md
"Versioning").

### Added
- **`--annotation <BED>`** (repeatable): overlap each breakend with a labeled
  BED (RepeatMasker / segmental-dups / custom). New trailing bps columns
  **`repeat_anno`** (col 55, `b1labels|b2labels`) and **`poly_a`** (col 56,
  longest poly-A/T run in the insertion = MEI signal); VCF `INFO/REPEAT_ANNO`
  and `INFO/POLYA`. Non-filtering. (bps schema v5 → **v6**.)
- **Somatic-safety junction-kmer net** → new per-sample FORMAT subfield
  **`KC`**. Reads excluded from assembly/r2c (adapter read-through,
  blacklist-self) that carry a breakpoint's junction kmer (≥19/20 bp, either
  strand) are counted and folded into the normal alt count for the somatic LOD,
  so a junction-spanning normal read can never be silently lost.
- **`sim/`** — self-contained SV simulator: non-overlapping SVs across the
  genome → diploid donor → ART → BWA-MEM, in-silico tumor impurity admixture,
  ground truth (VCF/BEDPE/TSV), `benchmark.py`, and one-shot panel/run drivers
  (`build_sim_panel.sh`, `run_svaba_on_panel.sh`).
- **Viewers**: `docs/sim_benchmark.html` (ROC / PR vs truth, dual somlod+maxlod
  gate, IGV-linked TP/FP/FN tables, blacklist masking) and `docs/truth_store.js`
  (in-browser Valid/Artifact/Germline/Ambiguous labeling with auto-save to a
  committed `ground_truth.json`), wired into `bps_explorer.html` /
  `comparison.html`. New `tracks/hg38.rmsk.bed.gz`, `tracks/hg38.segdups.bed.gz`.

### Changed
- **DUPREADS** now keys on the number of UNIQUE split-read genomic start
  positions (`nsplit_starts`), not the contig-footprint span — fixes
  false-flagging of real low-coverage / short-contig / duplicate-free events.
- Distant-read recovery for assembly-only large SVs; blacklist-aware
  region-queue pruning; coverage (DP) now counts blacklist-overlapping reads;
  `addCovs` averages only populated breakends.

### Fixed
- **`hasAdapter`**: a 5′-end soft-clip is split-read signal, never adapter
  read-through — adapter geometry is judged on the 3′ clip only, so
  junction-spanning reads across small SVs are no longer dropped.
- **SV breakend off-by-one**: `gbreak` stored 0-based; every SV breakend
  coordinate shifts −1 vs prior output (indels unaffected). Symbolic-SV REF base
  in `tovcf` now taken at the min breakend. VCF POS/END now consistently 1-based.
- **Insert-size robust SD (MAD)**: tames heavy-tailed isize → fixes inflated
  discordant cutoffs that blinded the normal and produced false somatic calls;
  interchromosomal RF discordant reads no longer dropped.
- Confidence read-count vetoes removed for SV paths (evidence sufficiency is the
  LOD's job); `LOWICSUPPORT` intra-chrom guard restored.

## [2.0.0] - 2026-06-07

The **SvABA 2.0** overhaul. This is a major release: output schemas, the
VCF representation, and several internal pipelines changed relative to the
1.x line. See [`CLAUDE.md`](CLAUDE.md) for the exhaustive engineering notes;
the highlights:

### Added
- **`svaba --version`** — prints the semantic version, the git commit the
  binary was built from, `git describe`, a dirty flag, and the build date.
- **`svaba postprocess`** subcommand — in-process merge, BAM sort/dedup
  (with BGZF thread pools), `bps.txt.gz` sort/dedup, and r2c stamping;
  replaces the old `sort_output.sh` / `sort_and_deduplicate_bps.sh`
  shell pipeline.
- **`svaba tovcf`** subcommand — standalone converter from a deduped
  `bps.txt.gz` to VCFv4.5 (`*.sv.vcf.gz` + `*.indel.vcf.gz`), with
  symbolic `<DEL>/<DUP>/<INV>` alleles where orientation is unambiguous
  and paired BND records otherwise.
- **`svaba extract-pairs`** subcommand — BAM-native read-pair extraction
  by sequence match (Aho-Corasick, both strands), replacing
  `extract_pairs_by_seq.sh`.
- **Per-breakpoint stable IDs** (`bp_id`, `bps.txt.gz` col 52) threaded
  through the BAM `bi:Z` tag and the r2c database for end-to-end read↔
  variant traceability.
- **Junction k-mer** (`jxn_kmer`, `bps.txt.gz` col 53) — a 20 bp
  contig-native sequence spanning each breakend junction.
- **r2c SQLite database** (`${ID}.r2c.db`) — queryable per-read
  read-to-contig alignment dump, written per-thread and merged in
  postprocess; replaces the pre-rendered `alignments.txt.gz`.
- **Blacklist-aware region pruning** — fully blacklisted regions are
  dropped before reaching a worker thread.
- **jemalloc support** via `-DUSE_JEMALLOC=ON` (recommended on Linux at
  `-p 16+`), plus the `svaba_jemalloc` LD_PRELOAD wrapper.
- **HTML viewer suite** under `docs/` (bps / r2c / runtime / learn
  explorers and a two-run comparison view).

### Changed
- **Somatic statistical model** reworked (`SvabaModels.cpp`): split-error
  somatic LOD with additional germline sub-hypotheses (`GERM_shared`
  shaping terms and a new independent-MLE `GERM_free` branch with a BIC
  penalty).
- **Split-coverage gate** is now a direct comparison — a read supports a
  breakend iff its r2c alignment scores strictly higher than its native
  alignment and it spans the breakend. The old homology-conditioned
  `both_split`/`one_split` branching and the `T_R2C_MIN_MARGIN` percentage
  margin were removed (the margin was read-length-dependent and silently
  dropped tumor support for small indels).
- **fermi-lite** is the default local-assembly engine; its k-mer hash is
  pooled per worker thread and reused across regions.
- **VCF output** declares `VCFv4.5`; somatic and germline records share one
  SV file and one indel file, distinguished by the `SOMATIC` INFO flag.
- **Homology / inserted sequence / junction k-mer** are canonicalized to
  side-1 forward-strand spelling in `bps.txt.gz`.
- Under jemalloc, the per-flush `malloc_trim(0)` calls are now compiled out
  (gated on `SVABA_USE_JEMALLOC`): `malloc_trim` is a glibc-only call that
  can't reclaim jemalloc-held memory and only exercised glibc's arena
  machinery. They remain active for glibc builds, where they bound RSS on
  high-coverage samples.

### Removed
- `alignments.txt.gz` and its ASCII emitter (superseded by the r2c
  database).
- The standalone post-processing and pair-extraction shell scripts
  (`sort_output.sh`, `sort_and_deduplicate_bps.sh`,
  `extract_pairs_by_seq.sh`), now built-in subcommands.

[Unreleased]: https://github.com/walaj/svaba/compare/v2.0.0...HEAD
[2.0.0]: https://github.com/walaj/svaba/releases/tag/v2.0.0
