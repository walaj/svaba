# CLAUDE.md — svaba working notes

This file captures conventions, file landmarks, and open investigations for the
svaba SV/indel caller project so future sessions can pick up quickly. Update it
as understanding changes — it's the crash-safety net, not the README.

## Project at a glance

svaba is a structural variant (SV) and indel caller that uses local assembly +
read realignment to call variants from short-read BAMs. The canonical use case
is tumor/normal somatic calling, but it also supports germline and multi-sample
modes.

Top-level layout:

- `src/svaba/` — main C++ sources. Entry point is `run_svaba.cpp`; assembly,
  realignment, breakpoint scoring, VCF output, and postprocess all live here.
  File-naming convention is **PascalCase** — e.g. `SvabaOptions.cpp`,
  `SvabaOutputWriter.h`. A few intentional exceptions: `refilter.cpp/h`,
  `run_svaba.cpp`, `svaba.cpp`, `threadpool.h`, `tovcf.cpp`, `vcf.cpp/h`,
  and the third-party `gzstream.cpp/h`.
- `src/svaba/JabbaCoverage.cpp/.h` — `--jabba` binned fragment coverage for
  JaBbA (fragCounter's counting rule, GC + mappability loess correction).
  Counted in `svabaBamWalker::readBam` on the main read of each chunk only
  (`jabba_on`); each read is owned by the chunk whose "core" holds its start,
  so counts are exact-once across overlapping chunks and independent of `-p`.
  One counter set per tumor BAM (one output file each when there are several),
  normals pooled. Written at the end of `run_svaba`. Validated bin-for-bin against fragCounter
  on HCC1954 (see CHANGELOG).
- `src/svaba/JabbaHets.cpp/.h` — `--jabba-hets SITES` (turns `--jabba` on): REF / ALT read
  counts at known SNP sites (HapMap VCF or chrom/start0/end/ref/alt) for `jba --hets`, counted
  at the same hook as coverage (`readBam`, `jabba_on`, chunk-core exact-once rule, same sample
  slots via `JabbaHets::assignSlots`). Counting rule = mskilab hetpileups (`Pileups.R` ->
  `bamUtils::mafcount` -> Rsamtools `applyPileups`, htslib 1.7 pileup): every MAPPED record
  counts, duplicates / secondary / supplementary / QC-fail included, MAPQ >= 0, base quality
  >= 20, both mates where they overlap, no BAQ; no depth cap here (hetpileups: 500). Do not
  "fix" those filters: they are the spec, checked site-for-site against `Pileups.R` in the
  `mskilab/hetpileups` image and against
  `samtools mpileup -A -B -x -q 0 -Q 20 -d 0 --ff UNMAP`. Output `${ID}[.t00N].jabba.hets.txt.gz`
  has hetpileups' 13 `sites.txt` columns; default rows = sites where the pooled normal shows
  both alleles (`--jabba-hets-all` for all). Needs a tumor AND a normal BAM (error at startup
  otherwise). `svaba jabba-hets` (`runJabbaHets`) is the standalone pass over BAMs (osteo7,
  7 BAMs, 10 threads: 22 min, 0.4 GB). Sites closer than `kPad` (1 kb) to the left edge of a
  read stretch, or outside the chunk cores (100%-blacklisted chunks are pruned), are left out.
  JaBbA before June 2026 ignores hets whose contigs carry `chr` (see README).
  hetpileups itself drops the first record of its site VCF (header-skipping loop); svaba
  counts it, so one extra row against `Pileups.R` output is expected.
- `src/SGA/` is GONE (Dec 2026): the vendored String Graph Assembler and svaba's
  interfaces to it (`SvabaAssemblerEngine`, `SvabaOverlapAlgorithm`, `SvabaASQG`,
  `SvabaAssemble`, `KmerFilter`) were removed; fermi-lite is the only assembler
  (`-DSVABA_ASSEMBLER_FERMI=0` is a compile error; `--min-overlap`,
  `--error-rate`, `--rounds` and `--ec-type s` are rejected). The one piece
  still in use, the third-party `gzstream` (LGPL), now lives at
  `src/svaba/gzstream.{h,cpp}`. Everything under `src/` is now `src/svaba`.
- `SeqLib/` — vendored htslib/bwa/fermi-lite wrapper used for BAM I/O,
  alignment, and assembly primitives. See "Build system" for how its flags
  get set.
- `bin/`, `build/` — build artifacts; don't edit by hand.
- `R/`, `docs/`, `tracks/` — downstream analysis/visualization helpers. The
  HTML viewer suite now lives in `docs/` (it used to be `viewer/`; see the
  "Viewer suite" section).
- `test/` — end-to-end regression suite (`test/run_tests.sh`, ~8-20 min):
  deterministic stdlib-Python simulation of a 60 Mb tumor/normal genome with
  ~560 known events → BWA → six svaba invocations → `check_outputs.py`
  (bps schema, postprocess subsets, exact-breakpoint recall/orientation/
  homology/insert vs truth, VCF validity, determinism across `-p`, refilter,
  `--dump-reads`, `--annotation`, tumor-only, `-k`/`--blacklist`). Golden
  digests in `test/golden.json`; confirmed-but-unfixed bugs are listed in
  `test/known_issues.json` (reported XFAIL). See `test/README.md` — notably
  the breakpoint conventions it pins (INDEL rows left-normalized with deletion
  `pos2` = last deleted base; SV rows at contig-fragment alignment ends, homology
  double-covered). After an intentional output change:
  `UPDATE_GOLDEN=1 SKIP_SIM=1 test/run_tests.sh`.
- `sim/` — self-contained SV simulator (truth set + simulated WGS BAMs for
  benchmarking; see `sim/README.md`). Only the code is tracked; all generated
  outputs (donor genomes, reads, BAMs, `truth.*`) are gitignored via the
  `sim/**` block in the root `.gitignore`.
- `scripts/` — post-processing and utility shell helpers, all kept here
  (not at the repo root). Current set: `svaba_postprocess.sh`,
  `combine_blacklists.sh`, `mosdepth_lowmapq_blacklist.sh`,
  `extract_discordants.sh`, `filter_contig_supporting_reads.sh`,
  `r2c_for_contig.sh`, `discordant_for_cluster.sh` (pull one discordant
  cluster's read pairs into an IGV BAM by its `DC:Z` id + print its
  discordant.txt.gz tcount/ncount row), `extract_by_qname.sh`,
  `search_sequence.sh`,
  `sort_bps.sh`, `sort_and_dedupe_bps_old.sh` (legacy standalone sorter,
  kept for reference; the live path is `svaba postprocess`),
  `svaba_cloud.sh`, `gcloud_teardown.sh`, `update_svaba_image.sh`,
  `build_svaba_image.sh` (build a worker image from a specific git ref:
  boots the builder VM, checks out the commit, rebuilds svaba+submodules at
  `-O3 -march=native`, verifies the on-PATH binary is the new build, snapshots
  to `svaba-<hash>`),
  `svaba_cloud_serve.py` (optional local backend for the cloud launcher —
  stdlib http.server, localhost-only, token-guarded; serves the HTML +
  `/api/images|progress|vms|serial|run|joblog` shelling to gcloud/gsutil so the
  page gets a live image dropdown, auto-polling monitor, ▶ run buttons, and a
  per-worker svaba-log viewer — `/api/serial` SSH-tails the worker's
  `/var/log/svaba_startup.log`, falling back to the serial console),
  `plot_learn.sh`, `svaba_explore.sh` (one-shot launcher for the bps
  explorer), `svaba_local_function.sh` (sourceable bash helpers, incl.
  `svaba_bps_cols`). Profiling helpers (`memprof*.sh`) live under `opt/`
  (the user's ad-hoc tooling dir).

The somatic-model deep-dive writeup is documented inline in the
"Statistical model" and "somlod / maxlod investigation" sections below;
the standalone `somlod_maxlod_analysis.html` it used to live in is no
longer in the tree.

Scripts that used to live here and are gone, in case you're looking for
them: `sort_output.sh` and `sort_and_deduplicate_bps.sh` were subsumed into
the postprocess pipeline (now the `svaba postprocess` subcommand);
`extract_pairs_by_seq.sh` was subsumed
into the `svaba extract-pairs` subcommand.

## Versioning — Claude owns this

**Claude is responsible for svaba's version number and the printed header.**
**Do not bump for every change** (author, 2026-12-04: the bumps were too
frequent): collect changes under `[Unreleased]` in the CHANGELOG and bump at a
real milestone (a commit / release, or when asked). When a bump is due, on a
*meaningful* change (a feature, a fix that alters output, a schema/CLI
change — not pure comments/docs), before finishing:

1. Bump `SVABA_VERSION` (and set `SVABA_DATE` to the current `MM/YYYY`) in
   `src/svaba/SvabaOptions.h`. These two `constexpr` constants drive the startup
   banner, `svaba --version`, and the `@PG` lines — so a rebuild is required for
   the new header to show.
2. Follow **semver** (`MAJOR.MINOR.PATCH`): MAJOR = output-schema/CLI changes
   that break existing pipelines; MINOR = backward-compatible new
   functionality/outputs (trailing bps columns, new flags, new FORMAT subfields
   count as MINOR since they're additive); PATCH = fixes with no interface
   impact. Judge from the actual diff.
3. Add/extend the matching `CHANGELOG.md` section (Keep-a-Changelog format:
   Added / Changed / Fixed), dated. Roll the `[Unreleased]` bucket into the new
   version.

The git **commit** is stamped automatically by CMake (`SvabaGitVersion.h`) — do
not hand-edit that. Current line: **2.8.0 (12/2026)** (uncommitted; see
CHANGELOG for the 2.3.1→2.4.0 determinism + tag-trim work and the 2.5.0
extract-pairs FASTA/counts work this cycle).

## Build system

`cmake -B build && cmake --build build` defaults to `CMAKE_BUILD_TYPE =
RelWithDebInfo`, which gives you **`-O2 -g -DNDEBUG -fno-omit-frame-pointer`**
for the svaba/SeqLib C++ code. Not O0, not O3.

Critical gotcha: **the `-O2` is hardcoded across all of the vendored
submodules**, and CMake's build-type doesn't reach them:

- `SeqLib/bwa/Makefile`: `CFLAGS = -g -Wall -Wno-unused-function -O2`
  (hardcoded; doesn't read the parent CMake). Makes `libbwa.a`, owner of ~38%
  of wall-time in real runs.
- `SeqLib/fermi-lite/Makefile`: `CFLAGS = -g -Wall -O2 -Wno-unused-function`
  (same story). Makes `libfml.a`, ~27% of wall-time.
- `SeqLib/CMakeLists.txt:10` does `set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O2")`
  — appends `-O2` to whatever you passed, and because later `-O` wins on
  gcc/clang, this silently defeats any top-level attempt to set `-O3` via
  `CMAKE_CXX_FLAGS` unless you pass it via `CMAKE_CXX_FLAGS_<CONFIG>` (which
  is appended after, and therefore wins).
- htslib is external; whoever built yours picked its flags.

To push the submodules to `-O3 -mcpu=native` (the single biggest free-perf
knob on Apple Silicon — 65% of compute is at -O2 generic right now):

```bash
make -C SeqLib/bwa        clean
make -C SeqLib/fermi-lite clean
make -C SeqLib/bwa        -j CFLAGS="-g -O3 -mcpu=native -fno-omit-frame-pointer -Wall -Wno-unused-function"
make -C SeqLib/fermi-lite -j CFLAGS="-g -O3 -mcpu=native -fno-omit-frame-pointer -Wall -Wno-unused-function"
cd build && make -j
```

Sanity-check: `make VERBOSE=1 2>&1 | grep -oE -- "-O[0-9sg]" | sort | uniq -c`.

## Statistical model — the files that matter

For anything related to how variants are scored (LOD, somatic vs germline,
error model), the two files to read first are:

- `src/svaba/SvabaModels.cpp` / `.h` — self-contained statistical primitives.
  - `LogLikelihood(d, a, f, e_fwd, e_rev)` (~lines 11-63) is the per-sample
    two-state error model: `p_ref = (1-f)(1-e_fwd) + f*e_rev` and
    `p_alt = f(1-e_rev) + (1-f)*e_fwd`. Returns log10 likelihood of observing
    `a` alt reads out of `d`. This is the primitive every higher-level score
    is built from.
  - `SomaticLOD(...)` (~lines 70-83) — public wrapper; sets the per-sample
    forward-error caps (`eN_fwd`, `eT_fwd`) and forwards to the split-error
    implementation.
  - `SomaticLOD_withSplitErrors(...)` (~lines 86-335) — the active somatic
    model. Returns `log10( P(somatic) / P(any non-somatic) )` from the max
    over these sub-hypotheses:
      - SOMATIC (H1) = max of `SOM_true` (clean normal, tumor at its MLE VAF)
        and `SOM_art` (shared low-VAF artifact).
      - GERMLINE (H0) = max of `GERM_het` (0.5), `GERM_hom` (~1.0),
        `GERM_art` (low-VAF artifact), `GERM_shared` (pooled MLE; see below),
        and `GERM_free` (independent MLE; see below).
    (This note previously listed only `GERM_shared` on the germline side and
    capped the function at line ~189 — the model has since gained `GERM_free`
    and the `GERM_shared` shaping terms, and the function now runs to ~335.)
  - Line ~79: `const double eN_fwd = std::min(e_art_fwd, 0.005);` — hard cap
    on the normal-sample forward error rate. This cap is important: it means
    even in regions where the artifact model infers a high error rate, the
    normal sample is assumed to be clean. That's the knob you'd relax if you
    want somlod to be "artifact-aware" on the normal side. (`eT_fwd` is capped
    to `[1e-4, 0.02]` on line ~80.)
  - `GERM_shared` (~lines 143-231): pooled-MLE allele fraction across
    tumor+normal, to catch LOH germline events where tumor VAF can be much
    higher than 0.5 while normal is still ~0.5. No longer a plain free-MLE
    branch — the old 0.15 floor is gone and three shaping terms ride on top
    of the raw pooled-MLE log-likelihood: (1) a "cleanliness" penalty,
    `kCleanPenalty·exp(-3·excess_alt_N)`, that holds the branch back when the
    normal looks clean so a low-VAF tumor can still win as somatic; (2) a
    VAF-similarity bonus gated by `(1 - cleanliness)`; (3) a both-samples-
    low-VAF shared-artifact bonus. Still a main reason `somlod` approaches its
    ceiling slowly at sub-clonal tumor VAFs (see below).
  - `GERM_free` (~lines 238-277): NEW relative to the original writeup. MLEs
    `f_N` and `f_T` *independently* (not tied like `GERM_shared`), filling the
    gap where the normal carries low-but-real evidence while the tumor is
    near-clonal (LOH, clonal hematopoiesis, tumor-in-normal contamination,
    mosaic germline). Charges a BIC penalty `0.5·log10(dN+dT)` for the extra
    free parameter, and only activates when `aN > expected_errors_N + 1`
    (where `expected_errors_N = dN·eN_fwd`) so it doesn't degenerate to
    "SOM_true minus BIC" on every clean-normal event.

- `src/svaba/BreakPoint.cpp` / `.h` — per-breakpoint scoring glue. Points of
  interest:
  - `BreakPoint::score_somatic()` at ~line 1341 is the entry point that sets
    `LO_s` (the somatic LOD). Calls
    `SvabaModels::SomaticLOD(scaled_alt_n, a_cov_n, scaled_alt_t, a_cov_t, error_fwd, error_rev)`
    around line ~1394.
  - `SampleInfo::modelSelection()` (starts ~line 1954) computes the per-sample
    `LO = ll_alt - ll_err` at line ~2002. These are unnormalized log10
    likelihoods — absolute value is not meaningful, the difference is.
  - `max_lod` is computed at lines ~247-249 and ~1567-1569 as the max of
    `al.LO` across samples. This is the "is this artifact or not" score; it
    does grow with additional supporting reads because it compares a variant
    hypothesis to a pure-error hypothesis with no germline branch.
  - Lines ~1434-1439: the current INDEL somatic gate only tests `somlod`
    (`LO_s > cutoff`) — it does not use `maxlod` as a co-gate. This is one of
    the levers in the proposed fixes. (The SV gate is the sibling branch at
    ~1449.)

## Confidence gates — read-count vetoes removed (June 2026)

The `confidence` column (PASS vs NODISC/LOWMAPQ/…) is a **hard verdict set
before, and independent of, the LOD**, in the four `BreakPoint::score_*`
functions dispatched from `scoreBreakpoint()` (`BreakPoint.cpp` ~1759):
`score_assembly_only` (ASSMB), `score_assembly_dscrd` (ASDIS),
`score_dscrd` (DSCRD), `score_indel` (INDEL). It's an if/else chain; the
first matching condition wins, falling through to `PASS`.

**Design decision (user, the svaba author):** read-count sufficiency is the
LOD's job — the user titrates `somlod`/`maxlod` downstream — so svaba should
*not* hard-veto a variant to non-PASS purely on raw read counts. Crucial
asymmetry to keep in mind: **only `score_indel` has a LOD-based gate**
(`LOWLOD`, via `--lod`/`--lod-db`). The three SV paths have *no*
`max_lod < cutoff` gate, so their read-count gates *were* the entire
evidence-sufficiency floor for SVs. Removing them means SV evidence
sufficiency is now decided purely by the downstream `somlod`/`maxlod` filter
on the bps columns — postprocess now applies one by default, `--sv-maxlod 8`
(a real behavior shift: a well-aligned contig with even
1 split read can now reach PASS).

**Removed (all pure read-count gates):**
- `score_assembly_only`: `a.split < 7 && (span > 1500 || span == -1)` →
  `NODISC` (large/interchrom assembly-only needed 7+ split). *This was the
  one that triggered the investigation* (chr1:157139452/157128846, span
  10606, split 4).
- `score_assembly_only`: `a.split <= 3 && span <= 1500` → `LOWSPLITSMALL`
  (small SV, few split reads).
- `score_assembly_dscrd`: both `LOWSUPPORT` gates —
  `total_count < 4 || (max(t.split,n.split) <= 5 && cov_span < readlen+5 &&
  disc_count < 7)` and `total_count < 15 && germline && interchrom`. The now-
  orphaned locals (`total_count`, `disc_count`, `cov_span`, `germ`, `span`,
  `t_reads`/`n_reads` loop) were deleted to avoid `-Wall` churn.
- `score_dscrd`: the `disc_count < 8` requirement — dropped from the
  `LOWMAPQDISC` disjunction (now just `min(dc.mapq1,dc.mapq2) < 15`) and the
  redundant `WEAKDISC` branch removed entirely (it was dead anyway —
  subsumed by the old `LOWMAPQDISC`). `disc_count`/`disc_cutoff` locals gone.

**Deliberately KEPT — alignment-quality / artifact gates** (the LOD literally
can't see these; they answer "is this even a real alignment/contig?"):
`NOLOCAL`, `LOCALMATCH`, `DUPREADS`, `TOOSHORT`, all `LOWMAPQ`,
`LOWAS`/`HIGHNM`, `LOWMATCHLEN`, `LOWICSUPPORT`, `SECONDARY`,
`HIGHHOMOLOGY`, `WEAKCONTIG`, `COMPETEDISC`, `LOWSPANDSCRD` (sub-2kb FR is
within normal insert range — a resolution limit, not a count), `BLACKLIST`,
the indel `LOWLOD` (that *is* the `--lod` knob), and the indel
`SHORTALIGNMENT`. Also kept: `score_assembly_only`'s `LOWQINVERSION`
(`num_split < 6 && span < 300 && same-strand`) and its homology-flavored
`NODISC` (`homology >= 20 && span > 1500 && mapq < 60`) — small same-strand
events and high-homology large events are artifact *classes*, not merely
thin support, so those stay.

**`DUPREADS` reworked — unique split-read starts, not contig-footprint span
(June 2026).** The old gate fired when `num_split>1 && cov_span<=readlen+5`
(`cov_span = split_cov_bounds.second-first`, the span of contig positions
covered by split reads). That proxy false-flagged real low-coverage /
short-contig / dup-free (ART-simulated) somatic SVs whose few *independent*
reads happen to cluster within ~one read length (e.g. a short 243 bp contig
with the breakend near one end → only ~58 bp flank → cov_span pinned at
readlen+5, tripping `<=` exactly). The duplicate signature is really "many
split reads but ~one source fragment", so the gate now counts **unique genomic
start positions** of credited split reads: `BreakPoint::nsplit_starts` (set in
`splitCoverage`, a `std::unordered_set<int>` of `j->Position()`), and fires
`num_split>1 && nsplit_starts>=0 && nsplit_starts<=1`. PCR/optical duplicates
share a start (collapse to 1); independent molecules don't. svaba already drops
MarkDuplicates-flagged reads at intake (`SvabaBamWalker.cpp` dup hard-drop), so
this is just a thin secondary guard for *un-marked* duplicate inputs and is a
near-no-op on properly-deduped/simulated BAMs. `nsplit_starts` is **live-only**
(not emitted to bps → no schema change); `-1` (refilter, where `splitCoverage`
didn't run) disables the gate. `split_cov_bounds`/`scov1`/`scov2` are still
emitted for inspection but no longer drive DUPREADS. Verified: the
`c_fermi_chr22_50470001_50495001_11C` 9.5 kb somatic DUP (split 5, somlod 8.84,
maxlod 14.17, scov 88/243) flips DUPREADS→PASS.

**`LOWICSUPPORT` missing-interchrom-guard fix (June 2026).** In
`score_assembly_only` there are three `LOWICSUPPORT` anchor gates
(`BreakPoint.cpp` ~1341/1343/1345). The first two are correctly guarded with
`b1.gr.chr != b2.gr.chr`, but the third — `std::min(b1.matchlen, b2.matchlen)
< 0.6 * sc->readlen` — had **lost its inter-chrom guard**, so it fired on
*intra-chrom* events too and mislabeled them `LOWICSUPPORT` (= inter-chromosomal
support) even though no chromosome boundary was crossed. It also sat *before*
the `LOWMATCHLEN` gates (`< 40`), so a strong intra-chrom SV with an anchor
merely below `0.6*readlen` (~90 bp for 150 bp reads) was vetoed — e.g.
chr22:17674665/17674550, intra-chrom, mapq 60/60, maxlod 23, anchor ~86. Fix:
restored the `b1.gr.chr != b2.gr.chr &&` guard on the third gate. Now the
0.6*readlen strong-anchor floor applies only to inter-chrom assembly-only SVs
(where it belongs — no discordant support, two chromosomes), the label is
honest, and intra-chrom anchor sufficiency is handled by the `LOWMATCHLEN < 40`
gates with read-count adequacy left to the downstream LOD. Caller-side →
needs a fresh run.

## The somlod / maxlod investigation (still open)

**Problem statement.** Users observe that `maxlod` grows with tumor alt
support, but `somlod` barely moves once tumor alt-support gets high. For a
clean normal (`aN=0` or `aN=1`) you'd naively expect `somlod` to also keep
climbing as tumor evidence accumulates, but it asymptotes around ~9 for
`dN ≈ 30`.

**Diagnosis.**
- There is a real statistical ceiling on somlod roughly equal to
  `dN · log10(1/(1-fT_hat))`. With 30 normal reads you can only ever rule out
  a shared germline hypothesis so hard — it's a finite amount of evidence.
- The `GERM_shared` free-MLE branch makes `somlod` *approach* that ceiling
  slowly at sub-clonal tumor VAFs: when the MLE of a pooled AF lands in a
  germline-plausible band, it provides a strong non-somatic explanation that
  the somatic hypothesis has to beat.
- You cannot simply delete `GERM_shared` because doing so makes LOH germline
  cases (e.g. `aN=15/dN=30, aT=285/dT=300`) return `somlod ≈ +36`, a false
  positive. Verified numerically while writing the analysis.
- The `eN_fwd ≤ 0.005` cap means that in truly high-artifact regions, the
  model refuses to "forgive" 2-3 alt reads in the normal as artifacts, which
  is both good (prevents somatic false positives where normal is contaminated
  by real signal) and limiting (prevents somatic calls where the artifact
  model really does explain the normal reads).

**Proposed fixes — current status.** (The standalone `somlod_maxlod_analysis.html`
writeup this list used to point at is no longer in the tree; this section is
now the reference, and `SvabaModels.cpp` has moved past the original proposal.)
- Fix 1 — error-rate-aware gate on the free-MLE pooled branch. **Partly
  landed.** Instead of a disjunction gate on `GERM_shared`, the model now
  (a) shapes `GERM_shared` with a cleanliness penalty keyed on
  `expected_errors_N = dN·eN_fwd`, and (b) added a separate `GERM_free`
  branch whose activation gate is `aN > expected_errors_N + 1` — both
  error-rate aware in the spirit of this fix.
- Fix 2 — loosen `eN_fwd` cap in known high-artifact regions. **Not landed**
  (cap still hard-coded at 0.005, `SvabaModels.cpp:79`).
- Fix 3 — BIC penalty on the free-MLE branch. **Landed** as `GERM_free`'s
  `kGermFreeBIC = 0.5·log10(dN+dT)`.
- Fix 4 — joint `maxlod` + `somlod` gate for INDELs. **Not landed** — the
  INDEL gate still tests only `LO_s` (`BreakPoint.cpp` ~1434-1439).
- Fix 5 — debug dump of sub-hypothesis LLs. **Present but disabled** — a full
  sub-hypothesis dump exists in `SomaticLOD_withSplitErrors` guarded by
  `if (false)` (`SvabaModels.cpp` ~284); flip it to debug a specific call.

**Related fix landed already (SvABA2.0 v3 split-coverage gate):** the
old `both_split && homlen > 0` / `one_split && homlen == 0` branching
in `BreakPoint::splitCoverage` was removed. A read is now credited as
a split-supporter iff (a) its r2c alignment scores strictly higher
than its native alignment (`r2c_score > native_score`, no percentage
margin — see `src/svaba/SvabaOptions.h`), and (b) it spans at least
one breakend on the contig. Long junction homology → r2c and native
tie → read doesn't credit either sample, which is the correct
conservative behavior (rather than the old "homology=0 one_split is
fine, homology>0 you need both_split" which nuked normal support
specifically when homology was long, biasing toward somatic calls).
The repeat_seq-length padding on the buffers is also gone — same
rationale, subsumed by the comparative score gate. See the user-
facing bp-id (v3 schema) work for how to trace a specific read's
current support attribution end-to-end.

**v3.1 fix — remove T_R2C_MIN_MARGIN (set to 0):**
the 10% `T_R2C_MIN_MARGIN` was killing all tumor alt-supporting reads
for small indels. A 1bp deletion on a 150bp read gives r2c=150 vs
native=143, a 4.9% improvement — mathematically impossible to clear
the 10% threshold. Traced via the `SVABA_TRACE_CONTIG` system on
contig `c_fermi_chr2_215869501_215894501_13C` (CIGAR `392M1D530M`):
every tumor read hit TP8 with r2c=150 vs threshold=157.3 → SKIP →
0 split support → LOWLOD → hasMinimal fail → variant dropped.

Fix: set `T_R2C_MIN_MARGIN` to 0.0 in `SvabaOptions.h` — same as
normal, strict greater-than only. Any percentage margin is inherently
read-length-dependent: a 1bp del gives 4.9% improvement on 150bp
reads but only 2.9% on 250bp reads, so any fixed percentage either
blocks long reads or is too loose for short reads. There's no
percentage that works across all read lengths.

The margin was belt-and-suspenders on top of the LOD model. In the
junction-homology case it was designed for: if both tumor and normal
credit borderline reads equally (r2c barely > native by 1-2 points),
the downstream LOD model sees similar split support in both samples →
low somlod → correctly not called somatic. Normal already used
margin=0, so the asymmetry was the only thing preventing normal from
crediting those reads — and it wasn't, because N_R2C_MIN_MARGIN was
always 0. The somatic/germline distinction is the LOD model's job.

**Important correctness notes (earned the hard way):**
- Don't propose `aN >= 2` style hard count gates without an error-rate
  adjustment. In a high-artifact region, 2-3 normal alt reads can be
  genuine artifacts, and gating on raw counts overcalls the case away. Always
  reason about `normal_evidence` (LL delta against `f=0`) instead of raw `aN`.
- A LL ratio reported by `LogLikelihood` is log10. Multiplying by ~3.32 gives
  bits. Per-read surprise is `(LL_alt - LL_ref) / d`. Absolute LL values have
  no meaning — always compare two hypotheses at the same data.
- The ~9 ceiling at `dN=30` is a real statistical bound; no reformulation of
  the somatic test can push above it. `GERM_shared` changes the *slope* of
  approach, not the asymptote.

## Postprocess pipeline

Everything post-`svaba run` is now done by the **`svaba postprocess` C++
subcommand** (`src/svaba/SvabaPostprocess.cpp::runPostprocess`). It used to be
orchestrated by `scripts/svaba_postprocess.sh` (itself the replacement for the
old `sort_output.sh` + `sort_and_deduplicate_bps.sh` pair); the subcommand has
since absorbed every step that wrapper did -- per-thread merge, BAM sort/dedup,
the `bps.txt.gz` sort/dedup (formerly GNU `gsort`), and the r2c stamping -- so
the shell wrapper is now legacy/superseded. One command:

```bash
svaba postprocess -i ${ID} -t 8 -m 4G
```

Six phases per invocation, all idempotent (each auto-skips when its work is
already done, so reruns are near-instant):

0. **Merge per-thread outputs** (`mergeThreadBams` + `R2CDatabase::merge_from`)
   -- `${ID}.thread*.${suffix}.bam` -> `${ID}.${suffix}.bam` for `discordant`
   / `corrected` (open all, concatenate records, header from the first input;
   not yet coordinate-sorted -- Phase 1 does that), and per-thread
   `${ID}.thread${N}.r2c.db` -> `${ID}.r2c.db` via SQLite ATTACH + INSERT.
   Single-file inputs are renamed; no-file inputs skipped.
1. **Parallel sort** + **2. serial dedup / reheader / index** -- the BAM half
   of the job, structured exactly as before but now Phases 1-2 of the
   subcommand. For each suffix (`corrected`, `discordant`, `contigs`):
   - `samtools sort -@ per_job_threads -m MEM` (shell out — htslib doesn't
     expose its sort as a library call). **Auto-skipped** when the BAM
     already declares `@HD SO:coordinate` — `isCoordinateSorted()`
     inspects the header via `readHeaderOnly()` and logs
     "already coordinate-sorted; skipping sort" so reruns are a no-op.
   - Native streaming dedup (only for `corrected`/`discordant`):
     reads BAM via SeqLib::BamReader, collapses exact (qname, flag)
     duplicates at each locus, and **unions their `bi:Z` / `bz:Z` comma-token
     lists** so alt-supporting-contig evidence isn't lost when the same read
     got emitted by two overlapping assembly windows. Key function:
     `mergeCommaTokens` — boundary-aware union, mirrors
     `SvabaOutputWriter::stamp_tag`.
     Both the reader and writer have the htslib BGZF thread pool enabled
     via a new `SeqLib::BamReader::SetThreads(int)` /
     `SeqLib::BamWriter::SetThreads(int)` API that calls
     `hts_set_threads(fp, n)`. `streamDedup` accepts a `threads` parameter
     (wired from the full postprocess budget, not the per-suffix slice —
     see two-phase note below) and applies it on both sides.
     Without this pool, BGZF decompress + compress is single-threaded
     and dominates wall time (40 GB BAM → ~2 hours). With `-t 4..8`
     this typically drops to 25–40 min, a 3–5× speedup.

     **Buckets-clear gotcha** (landed alongside the thread-pool fix):
     the per-locus `idx_by_key` is a `std::unordered_map<std::string,
     size_t>`. `unordered_map::clear()` is **O(bucket_count)** — it
     memsets the entire bucket array even when size is 0, and
     `bucket_count` only grows, never shrinks. One pileup locus
     (centromere / simple repeat / HLA) inflates buckets to 100k+
     for the rest of the BAM, and every subsequent locus transition
     (hundreds of millions of them) pays that memset. Pre-fix perf
     showed 95% of main-thread CPU going to
     `__memset_evex_unaligned_erms` called from `unordered_map::clear`.
     `flushLocus` now swaps with a fresh small map when
     `bucket_count() > 256`, paying the inflated-map destructor cost
     ONCE per pileup exit rather than once per locus. Lesson: never
     trust `unordered_map::clear()` in a transient reuse pattern where
     the map briefly inflates.

     **Two-phase driver.** `svaba postprocess` runs in two phases so the
     thread budget lands where it actually helps:

       Phase 1 (PARALLEL): samtools sort across all active suffixes
         concurrently, each worker with `o.threads / n_active` threads.
         Sort is disk+CPU bound and scales linearly across files.
       Phase 2 (SERIAL): dedup + reheader + index, one BAM at a time,
         each with the full `o.threads` as its BGZF pool. Serial here
         is deliberate — running dedup in parallel across suffixes
         would oversubscribe (each BAM needs its own read+write BGZF
         pool), and BGZF parallelism has diminishing returns so
         `4 workers × 2 threads` is worse wall-clock than
         `1 worker × 8 threads` iterated four times.

     **Idempotency.** Every phase has its own auto-skip so rerunning
     the pipeline on an already-finished BAM is essentially instant:

     - Phase 1 sort: `isCoordinateSorted()` inspects `@HD SO:coordinate`
       and bypasses the sort when already done.
     - Phase 2 dedup: `hasSvabaPostprocessPg()` scans the @PG chain for
       any `svaba_postprocess` (or uniquified `.1`, `.2` variants); if
       present, dedup AND the subsequent reheader step are both skipped
       (only the `.bai` is rebuilt, which is cheap and covers the
       missing-index case). The first successful `streamDedup` stamps
       the PG line, so a second `svaba postprocess` run on the same
       outputs no-ops almost entirely.
     - The Phase 0 merge is itself a no-op when no per-thread `.thread*`
       files are present (nothing to merge), so all phases compose naturally.
   - **@PG stamp**: writes an `@PG ID:svaba_postprocess PN:svaba VN:<ver> CL:<argv> PP:<prev chain tail>`
     line into the output header. For dedup-eligible suffixes this is free
     (done in the writer during dedup); for `contigs` (no dedup) it's done
     via `samtools reheader`. ID is auto-uniquified if `svaba postprocess`
     has been run before on the same BAM.
   - **BAI index** via `sam_index_build(fn, 0)` directly from htslib — one
     less subprocess.
   - Intermediate filenames use a `.postprocess.*.tmp.bam` suffix and are
     renamed over on success / unlinked on failure. End state per suffix is
     exactly `${ID}.${suffix}.bam(.bai)`; no `.sorted` / `.deduped` flotsam.
3. **Sort + dedup + PASS/somatic filter of `bps.txt.gz`** -- fully in-process
   (replaces the GNU `sort` + awk pipeline the shell script used) and, since
   2.6.3, memory-bounded (see "Bounded table sort" below). Rows are sorted by
   `chr1(V), pos1, strand1, chr2(V), pos2, strand2,
   maxlod(desc)` (chr key matches GNU `sort -V`: chr1..22 -> 1..22, X -> 23,
   Y -> 24, M -> 25, non-standard -> end). **Dedup is by canonical breakpoint
   pair**: each pair is canonicalized (lesser breakend first) so reciprocal
   `A/B` and `B/A` rows collapse -- the old shell adjacency-sort dedup missed
   that. Per canonical pair the surviving row is chosen **PASS first, then
   highest maxlod, then lowest somlod** (2.5.1). It used to be "lowest somlod
   wins" regardless of confidence, which let a filtered duplicate from a
   neighbouring window (BLACKLIST/LOWMAPQ/…, or an NA somlod parsing to −1e30)
   displace the PASS somatic copy — 54 true events lost on the 10,917-SV sim. Emits FOUR files:
   `.bps.sorted.txt.gz` (all rows, sorted), `.bps.sorted.dedup.txt.gz` (one
   winner per canonical pair), `.bps.sorted.dedup.pass.txt.gz` (winners with
   `confidence == PASS`, minus non-INDEL rows with `maxlod < --sv-maxlod`,
   default 8 — see below), and `.bps.sorted.dedup.pass.somatic.txt.gz` (PASS
   winners with the somatic flag set). `svaba tovcf` consumes
   `.bps.sorted.dedup.txt.gz`.
   - Column indices are hard-coded from `BreakPoint::header()` (0-based in
     the C++): `0 chr1 .. 5 strand2`, `29 cname`, `31 confidence`, `35 somatic
     flag`, `36 somlod`, `37 maxlod` (= 1-based cols 30/32/36/37/38). Change
     `toFileString`/`header` and these break.
3b. **`discordant.txt.gz` → one row per cluster id, sorted, in place**
   (`sortDedupDiscordant`; see the `discordant.txt.gz` schema note). Needed for
   determinism: `svaba run` writes duplicate ids from overlapping windows.
4. **Stamp `pass_cnames` into `${ID}.r2c.db`** -- from the Phase-3 winner sets,
   `R2CDatabase::stamp_pass_cnames` writes a small `pass_cnames(cname,
   somatic)` table: every PASS winner's cname, with `somatic = 1` when the
   bps **somatic flag** (col 36, 1-based) is set -- NOT when `somlod >= 1`.
   Consumers then do `SELECT r.* FROM reads r JOIN pass_cnames p USING(cname)`
   (add `WHERE p.somatic = 1` for tumor-specific). Replaces the v3-era
   `.r2c.pass.txt.gz` / `.r2c.pass.somatic.txt.gz` copies -- same info, one
   lookup table.
5. **Optional split-by-source** (`--split`) -- demuxes the dedup-eligible
   BAMs by the first 4 chars of each QNAME into `${ID}.${suffix}.${prefix}.bam`.

**Bounded table sort (2.6.3).** `TableSorter<Key, Less>` in
`SvabaPostprocess.cpp`: rows (key computed once + line bytes in 32 MB blocks)
are held up to a byte budget; past it the held rows are sorted and written as
a run (`${ID}.postprocess.<what>.run<N>.tmp.gz`, gzip level 1, binary
key+len+line records), and `drain()` k-way merges the runs. `Less` must be a
total order (both tables end on the line bytes), so output is byte-identical
at any budget (checked at 2 MB / 20 MB / 2 GB against the 2.6.0 binary).
Budget: `--table-mem` > `SVABA_TABLE_MEM` > 40% of MemAvailable
(`tableMemBudget`). bps: sorter 1 (rows) -> `.bps.sorted.txt.gz` + one
`BpsPairRec` per row into sorter 2 (canonical pair, then PASS / maxlod /
somlod / sorted rank) -> first record of each pair sets a bit in `is_winner`
-> `.bps.sorted.txt.gz` is read back to write dedup / pass / somatic.
Discordant: sorter by (id, reads desc, line) -> first row per id -> sorter by
coordinate. Not bounded: one bit per row, the PASS cname sets. More than 1000
runs is an error (raise `--table-mem`). Exceptions in these steps are caught
in `runPostprocess` (and `sortDedupFilterBpsFiles`, the refilter entry) so
the sorters' destructors remove the temp files. Gotcha found while writing it:
after a spill, keeping the doubled item array made its capacity alone exceed
the budget, so every row became its own run.

CLI: `svaba postprocess -i <ID> [options]`. Flags: `-t/--threads`,
`-m/--mem` (per samtools-sort thread, e.g. `4G`), `--sort-only` (sort + @PG +
index, skip dedup), `--dedup-only` (skip sort, assume already coordinate-
sorted), `--split`, `--sv-maxlod X`, `--table-mem SIZE`, `-v/--verbose`, `-h/--help`.

**`--sv-maxlod` (default 8, `kDefaultSvMaxlod` in `SvabaPostprocess.h`)** is
the SV evidence floor for the final call set, added 2.5.1 because the SV
scoring paths have no LOD gate (see the design-decision note above). It is
deliberately *not* a FILTER flag: low-maxlod SVs stay `PASS` in `bps.txt.gz`
and `.sorted.dedup`, so users can re-titrate; only the `.pass` /
`.pass.somatic` files (and the r2c `pass_cnames` table) drop them. INDEL rows
are exempt (they have `LOWLOD`). Postprocess always prints the cutoff in use,
and says so when it is the default. `svaba refilter --sv-maxlod` passes the
same value through. `svaba tovcf --sv-maxlod` (same default, `VCFFile::sv_maxlod`,
applied in `writeSvsSingleFile`) drops the same SVs from the SV VCF, or writes
them with `FILTER=LOWSVLOD` under `--include-nonpass`; `VCFFile::sv_maxlod`
defaults to -inf so `svaba run`/`refilter` VCF writing is unchanged. Measured on the 2.5.1 build: HG008 F1 0.51 → 0.77
(FP 373 → 51, 2 truth SVs lost); 10,917-SV sim recall 93.1% → 92.9%. With the per-phase
auto-skips, a rerun on already-postprocessed files is effectively instant --
handy for refreshing just the index or the bps subsets.

The legacy `scripts/svaba_postprocess.sh` wrapper still exists and works, but
it predates the subcommand absorbing the merge / bps-sort / r2c steps and is
no longer the recommended path. Its old gotchas -- needing GNU `gsort` on
macOS for the bps step, and `gzip -dc` rather than BSD `zcat` -- don't apply
to `svaba postprocess`, whose bps sort is in-process.

## `svaba tovcf` subcommand

Standalone converter: pre-deduplicated `bps.txt.gz` → two VCFv4.5 files
(`${id}.sv.vcf.gz` + `${id}.indel.vcf.gz`). Lives in `src/svaba/tovcf.cpp`;
dispatch wired into `src/svaba/svaba.cpp`. Runs the VCFFile parser with
`skip_dedup=true` because the postprocess pipeline has already sorted
and deduplicated the bps.txt.gz upstream — the internal interval-tree
dedup would just be wasted work and can spuriously dup things via its
SV-pileup blacklist.

Design calls made (see `docs/vcf-design-decisions.md` if created; for
now this is the reference):

- **VCF spec:** declares `##fileformat=VCFv4.5` (latest formal spec,
  Oct 2024). Backwards-compatible at the record level with anything
  that accepts 4.2+.
- **File structure:** one SV VCF + one indel VCF per sample-set. Every
  record (somatic + germline) goes into both files; somatic rows carry
  the `SOMATIC` flag INFO so `bcftools view -f .,PASS -i 'INFO/SOMATIC'`
  peels them off cleanly. Replaces the older 4-file split
  (sv.somatic / sv.germline / indel.somatic / indel.germline).
- **SV representation:** intrachrom events with unambiguous orientation
  become single-record symbolic alleles — `+/+` or `-/-` → `<DEL>`,
  `-/+` → `<DUP>`, `+/-` → `<INV>`. Inter-chrom and anything else falls
  through to paired BND records with mate-bracket notation. Override
  with `--always-bnd` to force BND for every SV (useful if downstream
  tooling gets confused by symbolic alleles). Classification lives in
  `classify_symbolic_kind()` in `vcf.cpp`.
- **EVENT grouping:** both BND records of a pair get `EVENT=<bp_id>`
  (taken from col 52 of bps.txt.gz, the v3 per-BP identifier). This
  uses the same namespace as `r2c.db`'s `split_bps`/`disc_bps` and
  the BAM `bi:Z` tag, so a user can follow a single variant across all
  svaba outputs with one key.
- **QUAL column:** defaults to `.` (missing). QUAL was historically the
  Phred of `Σ per-sample LO`, which is strongly correlated with
  `INFO/MAXLOD` but can mislead users into filtering on QUAL when they
  should be filtering on SOMLOD / MAXLOD / FILTER. `.` is VCF-spec-valid
  missing and makes downstream tools fall through to the INFO fields
  where the canonical scores live. Override with `--qual maxlod`
  (writes `round(10 * maxlod)` capped at 99) or `--qual sum` (legacy).
- **SVCLAIM:** per VCF 4.5. `J` for pure assembly-only SVs, `DJ` for
  ASDIS (both assembly + discordant evidence), `D` for discordant-only.
  svaba is junction-native so most calls end up `J` or `DJ`.

Flag surface:
```
svaba tovcf -i BPS.txt.gz -b BAM -G REF.fa -a ID [options]
  -G FILE                 faidx'd reference (required): SV REF bases, since
                          records are left-shifted through microhomology
                          (Manta convention, CIPOS/CIEND) and <DUP>/<INV -->
                          POS is a padding base
  --sv-out FILE           override SV path (default ${ID}.sv.vcf.gz)
  --indel-out FILE        override indel path (default ${ID}.indel.vcf.gz)
  --plain                 write plain .vcf (no bgzip)
  --always-bnd            force BND for every SV
  --qual MODE             missing (default) | maxlod | sum
  --include-nonpass       include FILTER != PASS records
  --dedup                 re-run legacy interval-tree dedup
  -v / --verbose
  -h / --help
```

Gotcha: the BAM is required only for the chromosome name/length table
(used by contig `##contig` lines in the VCF header and by the
BreakPoint parser to turn chrom-name strings into chr IDs). No reads are
actually read from it — any BAM that shares the reference is fine.

POS convention (fixed): breakend positions are stored 0-based internally
(htslib), 1-based in bps.txt.gz (`BreakPoint::toFileString` adds +1) and
1-based in the VCF. `VCFEntry::toFileString` / `getAltString` (`vcf.cpp`)
previously emitted the raw 0-based `gr.pos1` for the POS column and the
BND mate locus, so tovcf VCFs were off by one (one *less* than bps.txt) —
even though the symbolic `END` INFO field already added +1, so symbolic
records had a POS/END mismatch too. All three now add +1 and agree. The
*internal* `gr.pos1` uses in `vcf.cpp` (dedup interval tree, id-hash
strings, the entry sort comparator) stay 0-based on purpose — only the
emitted POS / ALT-mate / END are 1-based.

SV breakend coordinate off-by-one (fixed, deeper than the REF-base issue):
distinct from the symbolic-REF bug below — this shifted the *breakend position
itself* by +1 in **both** bps.txt.gz and the VCF, for **SVs only** (indels were
always correct). Root cause in `AlignmentFragment.cpp`: `gbreak1`/`gbreak2`
(the reference breakpoint coords) were computed as `Position()+1` (1-based first
aligned base) and `PositionEnd()` (= `bam_endpos`, the 0-based coord one PAST
the last aligned base = 1-based last aligned base) — i.e. effectively 1-based —
but they're stored into `gr.pos1`, which is meant to be **0-based** (indels
store it 0-based; `BreakPoint::toFileString` and tovcf add +1 on emission). So
the emission +1 double-shifted every SV breakend: a right-clipped breakend
reported `X+1` instead of `X` (the last reference base before the clip).
Confirmed empirically via the `jxn_kmer`: the contig matched the reference up to
`pos-1` and diverged exactly at the emitted `pos`. Fix: make `gbreak` 0-based —
`gbreak1 = Position()`, `gbreak2 = PositionEnd() - 1` (and the swapped pair in
the ReverseFlag branch). Self-consistent: `bp->ref`/`bp->alt` are queried
straight from `b1.gr.pos1`/`b2.gr.pos1` (`BreakPoint.cpp` ~1793/1797), so REF
follows POS; symbolic END/SVLEN and `getSpan()` are differences of the two
breakends, so they're unchanged (END now correct). Indels untouched (separate
ctor, no `gbreak`). Caller-side fix → needs a **full re-run** (not just tovcf);
every SV breakend coordinate moves by −1 vs prior output. The right-clip was
proven; the left-clip (`gbreak1`) is corrected by the identical/symmetric code
path — spot-check one of each against the reference after re-running.

Symbolic-SV REF base (fixed, v4 "svaba4fix"): a symbolic `<DEL>/<DUP>/<INV>`
record is emitted at `POS = min(b1,b2)` (`toFileString`), but
`VCFEntry::getRefString()` returned `bp->ref` unconditionally — and `bp->ref`
is the reference base at **b1**, `bp->alt` the base at **b2** (= bps.txt cols
7/8). So on every symbolic record where **b2 is the lower coordinate** (POS=b2),
the REF column carried b1's base (the END base) instead of `reference[POS]`.
This was *internally* invisible (bps and VCF "agreed" on POS/END; only the REF
*letter* was wrong) and only showed up when checking REF against the reference
genome — symbolic `<INV>` often looked right (b1 happened to be the min) while
`<DUP>` consistently looked off. Fix: in `getRefString()`, for `symbolic_rep`
pick the base at the min breakend — `(b1.pos1 <= b2.pos1) ? bp->ref : bp->alt`.
Verified vs `Homo_sapiens_assembly38.fasta`: symbolic 239/239, BND 72/72,
indels 200/200 now match `reference[POS]`. **bps.txt.gz was always correct**
(it stores pos1+ref@b1 and pos2+alt@b2 separately); the bug was tovcf-only and
affects only the symbolic SV REF column — re-run `svaba tovcf` to regenerate.

**Streaming + memory (2.6.1 / 2.6.2).** Until 2.6.0 tovcf built a heap
`BreakPoint` + `VCFEntryPair` (~5.5 kB) for every row, filtered at write time
and re-sorted: the osteo7 7-BAM genome-wide table (5.14M rows, 1.17M PASS)
needed ~28 GB and thrashed a 15 GB no-swap VM until reboot (no OOM kill).
Now (default, no `--dedup`) `VCFFile::convertStreaming` / `streamPass`
(`vcf.cpp`, end of file) does one pass: non-PASS rows are dropped from the raw
line unless `--include-nonpass` (cols 0-based 31 conf, 29 cname, 59 me_event;
rows with an me_event are kept, a dropped row still counts toward
`VCF_SECONDARY_CAP`, whose counter is keyed by a 64-bit hash of the cname);
indels are formatted and written at once (`VcfLineSink` streaming mode checks
position order within a chromosome and that no chromosome comes back; on a
violation the whole pass is redone with indel lines held and sorted); SV
records are held as text lines and sorted by (chr id, POS, arrival) at the
end; rows with `me_side` + `me_event` are held as parsed rows and turned into
`<INS:ME>` records at the end. osteo7: 0.5 GB, 2m16s; what remains is the
41,986 MEI rows and the cap counter. Same records as 2.6.0 except: record ids
(32-bit hash, salted on collision via `g_hash_avoid`, so they depend on which
rows were loaded), tie order, and MEI records where `build_mei_record` used to
depend on row order (it now sorts the group best-first). `--dedup` still uses
the ctor + `writeSvsSingleFile`/`writeIndelsSingleFile` path (all rows in
memory); `run_svaba`/`refilter` VCF writing is unchanged. Guards:
`svabaUtils::requireMemHeadroom` (`SvabaUtils.cpp`) is called every 16k rows
here and every 65k lines in the postprocess bps slab loader and exits when
MemAvailable < max(1 GB, 5% RAM) (`SVABA_MEM_FLOOR_MB`, 0 = off);
`svaba_cloud.sh --merge-mem-gb` caps the merge steps. The postprocess bps and
discordant sorts are memory-bounded since 2.6.3 ("Bounded table sort").

Not-yet-done on this subcommand: bgzip-proper (current `--plain=false`
output is plain gzip, which bcftools accepts but tabix doesn't index
correctly). For now, pipe through `bcftools sort -Oz` + `tabix -p vcf`
after. If this becomes painful, revisit with htslib's `hts_open` +
`vcf_write` path instead of ogzstream.

## `svaba extract-pairs` subcommand

BAM-native pair extractor. Pulls every read pair from a BAM where either
mate's SEQ contains any of the given query sequences (or, by default,
their reverse complements). Queries come from `-s`, a **multi-record
FASTA**, a plain one-per-line seq list, or a `bps.txt[.gz]` — `-f`
auto-detects which by sniffing the first non-empty line (`>` = FASTA,
`#chr1` + TAB = bps, else plain), plain or gzip in every case.
Lives in `src/svaba/SvabaExtractPairs.cpp`;
dispatch wired in `src/svaba/svaba.cpp`. The old
`scripts/extract_pairs_by_seq.sh` is gone — this subcommand fully
subsumes it (BAM-native pipeline, no SAM-text round-trip).

**Region targeting (v5, default for bps-file input).** A 20-mer is short
enough that some breakpoint kmers occur at unrelated, non-variant sites
elsewhere in the reference, so a whole-BAM scan over-matches badly (esp.
low-complexity kmers in deep RNA-seq). When `-f` is a bps.txt[.gz], the
default now restricts **pass 1** to reads within `±--pad` bp (default
1000) of any breakend. Both breakends of every kmer-bearing row are
collected (`readJxnKmersFromBps` reads cols chr1/pos1/chr2/pos2 by NAME
via `findBpsCol`, so it's robust to column-count drift across schema
versions), turned into windows, and merged
(`buildBreakpointRegions` → `GRC::MergeOverlappingIntervals`). ALL kmers
are searched within that merged window set (not just the kmer owned by
each window's breakpoint), so cross-breakpoint connections are still
found — only distant unrelated reference hits are dropped.
`BamReader::SetRegions` drives the index-based fetch; if the BAM has no
`.bai`, pass 1 logs a warning and falls back to a whole-BAM scan.
`--whole-bam` forces the old behavior; it's also the only option for `-s`
/ plain-seq-list queries (no coordinates available). **Pass 2 is
deliberately left whole-BAM** — it still streams the entire file to pull
in mates/supplementaries anywhere, so the speedup is in pass 1 only.
Because `SetRegions` queries each merged window sequentially (no
cross-region htslib dedup), a read straddling the sub-read-length gap
between two adjacent windows can be returned twice; matched reads are
deduped by `(tid, pos, qname, flag)` so counts/output aren't doubled.

Two-pass design, both passes BAM-native:

- **Pass 1 — QNAME collection.** Stream input via `SeqLib::BamReader`
  with a BGZF decompression thread pool (`SetThreads`). For each
  record we walk `bam_get_seq(rec.raw())` directly through an
  Aho-Corasick automaton (5-letter alphabet `{A,C,G,T,N}`) using a
  16-entry nibble→alphabet lookup table — no `std::string` allocation
  per record, no SAM text, no regex engine. Patterns containing
  non-ACGTN bases are silently rejected at insertion (they would never
  match an htslib-stored sequence anyway). On any pattern hit the
  read's QNAME goes into a hash set. In `--counts` mode (see below) the
  AC search is `searchNibblesCollect` instead of the early-exit
  `searchNibbles`, so every pattern hit in the SEQ gets attributed back
  to the bp_id(s) that emitted that kmer.
  Aho-Corasick automaton (5-letter alphabet `{A,C,G,T,N}`) using a
  16-entry nibble→alphabet lookup table — no `std::string` allocation
  per record, no SAM text, no regex engine. Patterns containing
  non-ACGTN bases are silently rejected at insertion (they would never
  match an htslib-stored sequence anyway). On any pattern hit the
  read's QNAME goes into a hash set. In `--counts` mode (see below) the
  AC search is `searchNibblesCollect` instead of the early-exit
  `searchNibbles`, so every pattern hit in the SEQ gets attributed back
  to the bp_id(s) that emitted that kmer.
- **Pass 2 — pair extraction.** Re-stream input. Every record whose
  QNAME is in the set gets written to the output BAM. Both mates plus
  any supplementary/secondary alignments survive together because they
  share the QNAME. BGZF write pool on the writer.
- **Sort.** Skipped iff input declares `@HD SO:coordinate` (the common
  case). Output preserves input record order, so coord-sorted in →
  coord-sorted out. For unsorted input we shell out to `samtools sort`
  — same fallback as `svaba postprocess`. The legacy shell script
  unconditionally sorted, which on a large already-sorted BAM is a
  wasted full read+write of the output.
- **Index.** `sam_index_build(out, 0)` directly — no `samtools index`
  fork.
- **@PG stamp.** A bare `@PG ID:svaba_extract_pairs PN:svaba VN:<ver>
  CL:<argv>` line is appended to the output header. Unlike
  `svaba postprocess`, we do NOT uniquify the ID — extract-pairs
  produces a fresh output BAM, so a duplicate ID only appears if the
  user piped extract output through extract again, where a duplicate
  trace is informative rather than wrong.

CLI:
```
svaba extract-pairs -i IN.bam -o OUT.bam (-s SEQ ... | -f FILE) [options]
  -s, --seq SEQ           Query sequence; repeatable.
  -f, --seq-file FILE     File of query sequences. Three formats accepted,
                          auto-detected by content: a multi-record FASTA
                          (record name = first token of the `>` header;
                          wrapped lines concatenated; duplicate names
                          uniquified `name`,`name.2`,...; empty records
                          skipped with a warning), a plain one-seq-per-line
                          list (# / blank lines ignored), or a svaba
                          bps.txt[.gz] dump (the `jxn_kmer` column,
                          col 53, is used as the query; rows with kmer
                          == "." are skipped).
  -t, --threads N         BGZF reader+writer threads. [4]
      --whole-bam         Scan the entire BAM in pass 1 instead of just the
                          breakpoint windows (the pre-region-targeting
                          behavior). Required when queries come from -s or a
                          plain seq-list (no breakend coordinates exist).
      --pad N             Half-width (bp) of the window placed around each
                          breakend in region-targeted mode. [1000]
      --no-rc             Skip reverse-complement augmentation.
      --no-pairs          Single-pass mode: emit only records whose own
                          SEQ matched. Skips the mate / supplementary
                          pickup that the default two-pass mode does;
                          ~2x faster (one BAM pass instead of two, no
                          QNAME hash set). Use when you just want to
                          inspect which reads contain a motif.
      --counts FILE       Emit a per-query table of reads carrying each
                          query sequence. Header (5 cols):
                          `seq_name<D>sequence<D>n_total_hits<D>n_unique_reads<D>n_unique_qnames`
                          (first two cols are `bp_id`/`jxn_kmer` when `-f`
                          is a bps file), sorted by `n_total_hits` DESC
                          (tiebreak id ASC) so the worst over-matchers are
                          at the top. `<D>` is a **comma when FILE ends in
                          `.csv`** (RFC-4180 quoted), a TAB otherwise. The
                          sequence column makes low-complexity queries
                          (poly-A/T, simple repeats) obvious as the
                          over-match culprits. `n_total_hits` = every
                          matching alignment (incl. flag 256 secondary,
                          2048 supplementary, 1024 duplicate);
                          `n_unique_reads` = primary non-dup reads dedup'd
                          by (id, qname, mate); `n_unique_qnames` = the
                          same dedup'd by (id, qname) — i.e. how many
                          distinct read **pairs/fragments** carry the
                          sequence (a pair with both mates matching counts
                          once here, twice in n_unique_reads). Works for
                          every query source: id = bp_id (bps) / record
                          name (FASTA) / the sequence itself (-s, plain
                          list). FASTA / plain / -s queries get a row each
                          **including zero-match ones**; bps input lists
                          only bp_ids with >= 1 match (the file can carry
                          millions of rows). Incompatible with --no-pairs.
                          The counts file is written even when zero reads
                          matched — you get a header-only file in that case.
      --cluster ID        Discordant-cluster mode: match by the `DC:Z` read
                          aux tag (the discordant-cluster id) instead of by
                          sequence. Repeatable. Run on the `discordant.bam`
                          from `--dump-reads`; pulls every read pair whose
                          `DC:Z` contains ID (substring match, two-pass so
                          both mates come along), sorted + indexed for IGV.
                          Whole-BAM scan; `-s`/`-f` are ignored when set.
                          Entry: `collectQnamesByCluster` + the cluster
                          branch at the top of `runExtractPairs`.
  -v, --verbose 0-3
  -h, --help
```

Why this is faster than the old shell script (now deleted):
- No `samtools view → awk → samtools view -b` SAM-text round-trip.
  The legacy script was bottlenecked on a single-threaded awk consumer
  of decompressed SAM text; `samtools view -@ N`'s decompression
  threads couldn't help past the pipe.
- No regex alternation per read. Aho-Corasick gives O(read_len) per
  read regardless of pattern count.
- No third pass for `samtools sort` when input is already coord-sorted
  (skipped via `@HD SO:coordinate` header check).
- BGZF thread pools on both reader and writer.

Useful jump points:
- Entry point: `src/svaba/SvabaExtractPairs.cpp::runExtractPairs`
- Aho-Corasick (5-letter alphabet, nibble-direct search; carries
  `pattern_id` + `output_link` per node so `searchNibblesCollect` can
  enumerate every hit for the per-bp_id counting path):
  `class AhoCorasick` in same file.
- FASTA reader (record name + concatenated sequence → the same
  `LoadedSeqs` shape the bps reader returns, with the record name playing
  the bp_id role): `readFasta` in same file; format dispatch in
  `readSeqsFromFile` (`looksLikeBpsFile` / `looksLikeFastaFile`).
- Counts tally struct (`total` / `reads` / `qnames` maps, keyed by query
  id): `struct CountsTally`, filled in `collectQnames`, written out of
  `runExtractPairs` (delimiter picked by `endsWithNoCase(file, ".csv")`,
  fields escaped by `csvField`).
- bps reader (kmer + bp_id + breakend-coord extraction):
  `readJxnKmersFromBps` in same file. Returns a `LoadedSeqs` with the
  kmer list, the `bp_ids_by_kmer` map, and `breakends` (both ends of
  every kmer-bearing row, for region targeting).
- Breakpoint-window builder: `buildBreakpointRegions` in same file
  (breakends + header + pad → merged `SeqLib::GRC`). Region fetch is
  armed in `collectQnames` / `extractMatchedOnly` via
  `BamReader::SetRegions`; `--whole-bam` / empty-breakends skip it.
- Per-query tally: lives inside `collectQnames` when the
  `pattern_to_ids` / `tally` args are non-null. `tally.total` counts
  every matching alignment (raw magnitude); `tally.reads` and
  `tally.qnames` are the unique-primary tallies with dedup keys
  `id + qname + mate` and `id + qname`. The 5-col table, sorted by
  n_total_hits desc, is written out of `runExtractPairs` after pass 1 —
  `id→sequence` is recovered there by inverting `pattern_to_ids`
  against `seqs`.
- Coord-sort detection helper: `isCoordinateSorted()` in same file
  (kept local rather than pulling in `SvabaPostprocess.h`).

## Homology / insertion strand convention (v4)

For SVs (ASSMB / ASDIS), `BreakPoint::set_homologies_insertions` reads
the homology and inserted-sequence bytes out of `seq` (= the contig
`m_seq` in assembly-native orientation) by slicing between `b1.cpos`
and `b2.cpos`. m_seq has no inherent strand — it's whatever bytes the
assembler emitted — so when BWA reports the left fragment with
`ReverseFlag=true`, those bytes are the reverse-complement of side 1's
forward-strand reference.

Convention: **homology and insertion are always stored on side 1's
forward strand.** When `b1.gr.strand == '-'` (which the
`isleft=true` branch of `BreakEnd::transferContigAlignmentData` sets to
match `ReverseFlag` directly), the slice is reverse-complemented before
being assigned to `homology` / `insertion`. The fix kicks in only when
the contig happens to come off the assembler in the reverse-of-side-1
orientation — for the common cases (deletions, tandem dups, contigs
that align forward to side 1) it's a no-op.

Implications:
- `bps.txt.gz` cols 27 (homol) and 28 (insert) are unambiguous
  forward-strand spellings. Users can grep the reference + strand for
  the value directly and find the insert.
- `extract-pairs -f bps.txt.gz` (which already searches both forward
  and reverse-complement of every query by default) is unaffected —
  the canonicalization just changes which orientation gets searched
  first; the result set is identical.
- `tovcf`'s INFO/HOMSEQ and INFO/INSSEQ inherit the canonical form
  through `BreakPoint`'s fields.
- Indels (the indel BreakPoint ctor at line ~931) read insertion bytes
  from `m_align->Sequence()`, which is BAM SEQ — already
  reference-forward by SAM convention. So the indel path needs no fix
  and gets none.

## disc_cluster column (v5 schema)

Col 54 of `bps.txt.gz` (1-based; 0-based 53) is `disc_cluster` — the
discordant-cluster id (`DiscordantCluster::ID()`, e.g.
`FR_chr1_12345___chr5_67890`) associated with this BreakPoint, or `"."`
when none. It's the 54th and last core column, right after `jxn_kmer`,
before the per-sample blocks. Purpose: ASDIS events (assembly **and**
discordant) now expose their cluster id as a first-class column instead
of losing it (the contig column holds the contig name for ASDIS; for
DSCRD-only events the contig column still holds the id too). Joins to
`discordant.txt.gz`'s `id` column and the `discordant.bam` `DC:Z` tag.

Plumbing (mirrors `jxn_kmer` exactly — it's a parsed-cache field so it
round-trips through refilter/tovcf when the live `dc` is gone):
- `BreakPoint::disc_cluster` field + `header()` (`+\tdisc_cluster`) +
  `toFileString()` (prefers live `dc.ID()`, then the cached field, else
  `"."`) + the parser's colon-test (col 54, nested after the col-53
  jxn_kmer parse). All in `BreakPoint.{h,cpp}`.
- **postprocess needs NO change** — its bps sort/dedup reads only fixed
  columns (≤ col 38) and preserves whole lines, so a trailing core column
  passes through untouched (verified: 56-col v5 in → 56-col out, id
  preserved through dedup).
- **tovcf** emits it as `INFO/DSCRD_CLUSTER` (registered via
  `addInfoField`; only when non-empty, so `.` rows omit it).
- **HTML**: `docs/bps_explorer.html` gained a `V5=["disc_cluster"]`
  constant + a `V5_N` branch in the `cc`-snap (without it, the extra core
  column was mis-snapped to V4 and disc_cluster got read as a sample).
  `docs/comparison.html` needed no change — it detects sample-start by
  `t`/`n` prefix (skips `disc_cluster`) and reads core fields by name; the
  detail panel zips header↔cols so the column shows up automatically.

Readers that DON'T need updating, for reference: the postprocess
sort/dedup keys, `svaba_bps_cols`, and any name-driven consumer.

**ASDIS labeling bugfix (same change set).** `BreakPoint::Combine
WithDiscordantClusterMap` (`BreakPoint.cpp` ~line 1220) used to set
`svtype = ASDIS` *unconditionally* for any non-small-span breakpoint —
even when the loop above associated **no** discordant cluster — so every
assembly breakpoint was mislabeled ASDIS despite `DR=0` in the genotype
and nothing discordant in IGV. Now it's
`svtype = (has_disc && !small_fwd_del) ? ASDIS : ASSMB`, where
`has_disc = (dc.tcount + dc.ncount) > 0`. So ASDIS now means "really has
discordant read support"; pure-assembly contigs stay ASSMB. (The small
forward-deletion `+/-` < ~2·insertsize case stays ASSMB regardless, as
before.) This also makes the new `disc_cluster` column meaningful: it's
populated exactly for the events that are now correctly ASDIS or DSCRD.

## Junction kmer (v4 schema)

Col 53 of `bps.txt.gz` is `jxn_kmer` — a 20-bp slice of the contig
sequence that spans the breakend junction. Lives in
`BreakPoint::junctionKmer()` (BreakPoint.cpp). Window definition: 10 bp
ending at `cpos_on_m_seq().first` + 10 bp starting at `+1`. So for SVs
without inserted novel sequence (the common case where `c2 == c1+1`),
the kmer is exactly the contig spelling that split-supporting reads
carry verbatim. For indels with an insertion, the right half lands
inside the inserted bases — a deliberate compromise to keep the kmer
contig-contiguous (matches reads that cross the upstream junction).

Same forward-strand canonicalization as homology / insertion: when
`b1.gr.strand == '-'` (frag_left reverse-aligned), the kmer is
reverse-complemented before storage so cols 27, 28, and 53 are all
in side 1's forward-strand spelling. For `extract-pairs` queries this
is functionally a no-op (the AC matcher already runs both
orientations), but it keeps the on-disk strings consistent and
greppable against the reference + strand.

Emitted as "." when no clean kmer is definable: imprecise BPs,
DSCRD-only clusters, missing/unset cpos, empty contig, or contig too
short to fit the window.

The kmer round-trips through refilter via a parsed-cache field
(`BreakPoint::jxn_kmer`) so re-emission preserves the original value
even when `seq` is empty post-parse.

Primary downstream consumer: `svaba extract-pairs -f bps.txt.gz`.
That command auto-detects bps input by sniffing the `#chr1\t` header
prefix and pulls the kmer column out of each row, skipping "." rows.
Both forward and reverse-complement searches are run by default
(`--no-rc` to disable).

Readers updated for the v4 schema:
- `BreakPoint::header()` and the bps parser (`BreakPoint.cpp`,
  same colon-test heuristic used for col 52 → col 53).
- `docs/bps_explorer.html` (new `V4` constant + version-detection
  branch in `ingest()`).
- `scripts/svaba_local_function.sh::svaba_bps_cols` reference text.
- `scripts/svaba_postprocess.sh` and `SvabaPostprocess.cpp` need
  no changes — sort/dedup keys (cols 30/32/37/38/52) are unaffected
  and the dedup logic preserves whole lines via byte slabs.

## BreakPoint IDs (v3 schema)

Every BP gets a unique stable identifier of the form `bp` + **16 lowercase
hex digits** (e.g. `bpa050150e76a38bbe`) — a **content hash** (FNV-1a 64-bit),
**deterministic** across runs/threads/`-p`. **(v2.3.2 — was `bpTTTNNNNNNNN`,
3-digit thread ID + 8-digit per-thread counter, until 2.3.1.)** The old
thread+counter scheme made the *same variant* get a *different* id depending
on which worker thread (and in what order) processed its region — so the id,
and every join keyed on it (`bi:Z`, `r2c.db` `split_bps`/`disc_bps`, VCF
`EVENT`), varied run-to-run even when the calls were byte-identical. The hash
is computed by `deterministicBpId()` (file-static in
`src/svaba/SvabaRegionProcessor.cpp`) from the BP's stable content:
`cname + b1(chr,pos,strand,cpos) + b2(chr,pos,strand,cpos) + svtype`. That
tuple uniquely identifies a BP (two distinct BPs on one contig must differ in
a breakend coord or contig position), so the hash can't merge distinct
variants. Assignment happens exactly once per BP in
`SvabaRegionProcessor::process()` right before the pointer is pushed into
`unit.m_bps`. Because `AlignedContig` holds BPs via `shared_ptr`, the id
mutation is immediately visible through every reference (global, multi-map,
indel breaks). (`svabaThreadUnit::next_bp_id()` / `bp_id_counter` in
`SvabaThreadUnit.h` are now **dead** — superseded but left in place.)

**Determinism (v2.3.1 + v2.3.2).** svaba is now **fully deterministic** — a
plain `diff` of `.bps.sorted.txt.gz` (and the `.dedup`/`.pass`/`.pass.somatic`
subsets) is `0` across reruns at any `-p`. Two bugs were fixed: (1) the BFC
error-corrector's auto-learned k-mer size was cached in the reused per-thread
BFC object and frozen from whichever region a thread processed first
(`BFC::Train()` now re-learns k per region — see SeqLib `src/BFC.cpp`); (2)
this content-hash bp_id + a final total-order tie-break (on the raw line
bytes) in the `svaba postprocess` bps sort (`BpsSortCmp` in
`SvabaPostprocess.cpp`), so equal-key rows can't reorder by thread-emission
order. To compare older (pre-2.3.2) outputs that still carry thread-derived
bp_ids, drop col 52: `cut -f1-51,53-`.

The id lands as the 52nd core column of `bps.txt.gz` (right after
`flipped`, before per-sample blocks — this is the v3 schema; v2 had
51 cols, LEGACY had 41). It's also carried into `r2c.db` (see
next section) so a read's support attribution is unambiguously
linked to the exact BP row in bps.txt, eliminating the old "which BP
on this contig did this read actually support?" puzzle.

`svaba_bps_cols` (from `scripts/svaba_local_function.sh`) documents
the full layout; column 52 is the bp_id field.

**BAM aux tags `bi:Z` / `bz:Z` (v3).** The two aux tags svaba stamps
on weird/discordant/corrected BAM outputs now live in *different*
identifier namespaces — choose the right one for the join you want:

- `bi:Z` — comma-joined list of **bp_ids** this read supports as
  ALT. Matches the per-BP resolution of `r2c.db`'s `split_bps`
  / `disc_bps` columns and `bps.txt.gz`'s col 52. Pre-v3 this
  carried cnames (contig-level), which couldn't disambiguate a
  contig that hosted multiple BPs (global + multi + indel). To pull
  every ALT-supporting read for a specific variant row:
  `samtools view corrected.bam | grep bi:Z:bp00100000042`. The tag
  is populated in `SvabaRegionProcessor::process` at the BP
  finalization loop (`tag_with_bp_id` lambda), mirrored into
  `svabaThreadUnit::alt_bp_ids_by_name` for the corrected-BAM
  restamp path in `SvabaOutputWriter::writeUnit`.
- `bz:Z` — comma-joined list of **cnames** this read r2c-aligned
  to. Stays cname-keyed because "which contigs did this read align
  to" is a contig-level concept. Populated inside the r2c loop in
  `SvabaRegionProcessor` alongside `svabaRead::AddR2C(...)`,
  mirrored into `svabaThreadUnit::all_cnames_by_name`. Superset of
  `bi:Z` in the sense that every ALT-supporter r2c-aligned to its
  contig, but uses a different key namespace, so join back to
  bps.txt by col 30 (cname) here vs col 52 (bp_id) for `bi:Z`.

`scripts/r2c_for_contig.sh` defaults to `bz:Z` to pull all r2c'd
reads for a contig; set `TAG=bi` and pass a bp_id instead of a
cname if you want the ALT-supporter subset for a specific variant.

- `DC:Z` — `d`-joined list of **discordant-cluster ids** this read
  belongs to (e.g. `FR_chr1_12345___chr5_67890`). Stamped by
  `DiscordantCluster::labelReads()` only when `--dump-reads` is on,
  on the reads written to `${ID}.discordant.bam`. The cluster id is
  now **unified** across three places — the `bps.txt.gz` contig column
  for a DSCRD row (set from `dc.ID()` in `BreakPoint.cpp`, was the
  different `toRegionString()+region` spelling), the `id` column of
  `discordant.txt.gz`, and this `DC:Z` tag — so a discordant cluster
  can be traced across all three by one string. Substring-match it (a
  cluster id can contain `d` from a `*_decoy` contig, so don't tokenize
  on the `d` separator). Pull a cluster's reads for IGV with
  `svaba extract-pairs -i discordant.bam -o out.bam --cluster <id>`
  (DC-tag mode; whole-BAM scan, two-pass so both mates come along) or
  `scripts/discordant_for_cluster.sh <id> discordant.bam [discordant.txt.gz]`
  (samtools-only; also prints the cluster's discordant.txt.gz row so you
  see the tcount/ncount tumor/normal split).

**`discordant.txt.gz` schema note.** Header is
`chr1 pos1 strand1 chr2 pos2 strand2 tcount ncount mapq1 mapq2 nm1 nm2
cname id valid` (15 cols; a stray empty header column after `ncount` was
removed and a trailing `valid` flag added). **Every** cluster in
`unit.m_disc` is now emitted (the old `if (dc.valid())` write gate in
`SvabaOutputWriter` is gone) so any id that lands in the bps contig
column is always findable here; `valid=0` marks the geometric-invalidity
case (overlapping intrachrom regions) that used to be silently dropped.
`DiscordantCluster::header()`/`toFileString()` must stay in lockstep. **Determinism fix (Nov 2026):** `unit.m_disc` is now a
`std::vector<DiscordantCluster>` (every window's clusters, appended in
`SvabaRegionProcessor` right after clustering). It used to be a map keyed by
cluster id, accumulated across all windows a thread handled between memory
flushes; the same cluster is often formed by several windows, so a duplicate
was written once or once-per-thread depending on scheduling (and the
surviving copy's counts depended on order) -- the file varied between
identical runs while calls stayed identical. `svaba postprocess` Phase 3b
(`sortDedupDiscordant`) now rewrites `${ID}.discordant.txt.gz` in place:
one row per id (max tcount+ncount, ties by line bytes), coordinate-sorted
(chrSortKey, pos, strand x2, then line), idempotent. Test check G7.
Raw `svaba run` output (before postprocess) has duplicate ids by design.

## r2c SQLite database (v4)

`${ID}.r2c.db` is the queryable r2c alignment dump. It replaces the v3
TSV (`${ID}.r2c.txt.gz`), which itself replaced the v2 ASCII output —
same information content, written directly into SQLite instead of going
through a TSV intermediate. No build-string-then-gzip round trip on the
hot path; arbitrary SQL on the back end via `sqlite3` CLI / `sql.js` /
`DuckDB.attach`.

The legacy `r2c_explorer.html` still loads old `.r2c.txt.gz` files for
historical outputs; the new viewer is `docs/r2c_db_explorer.html`
(sql.js, runs queries client-side).

**Size gate — `--r2c-min-somlod N`.** The r2c.db can get huge on deep
samples because every variant-bearing contig's reads are written. `--r2c-min-
somlod N` (`SvabaOptions::r2cMinSomlod`, default `-1e9` = write all) gates the
`writeToR2cDb` call in `SvabaOutputWriter::writeUnit`: a contig is written only
if `alc.maxSomlod() > N` (max `BreakPoint::LO_s` across its BPs). Use
`--r2c-min-somlod 0` to keep only somlod>0 (~somatic) events — note the gate is
**strict `>`** because `LO_s` defaults to 0 for unscored/germline BPs, so `>= 0`
wouldn't drop them. Only consulted when `dump_alignments` is on. (Option code
1802; `AlignedContig::maxSomlod()` is the helper.)

**Per-thread emission + postprocess merge.** Each svaba worker writes
its own `${ID}.thread${N}.r2c.db` during the run via
`svabaThreadUnit::r2c_db_` (a `std::unique_ptr<R2CDatabase>`; opened in
the ctor, closed in the dtor, gated on `opts.dump_alignments`).
`SvabaOutputWriter::writeUnit` calls `alc.writeToR2cDb(...)`
**before** `writeMutex_` is acquired — each thread has its own SQLite
handle, so inserts run in parallel across all workers with no cross-
thread locking. It must also run before the dump-BAM blocks of `writeUnit`:
those rename each read with `SetQname(UniqueName())`, and `writeToR2cDb`
builds `UniqueName()` again (a doubled prefix, which also broke the
`support` / `disc_bps` lookup, until Dec 2026). Postprocess merges the
per-thread `.db` files via
`R2CDatabase::merge_from()` (ATTACH the source as `src`, then
`INSERT OR IGNORE INTO main.contigs SELECT * FROM src.contigs;
INSERT INTO main.reads SELECT * FROM src.reads;`, then DETACH). The
first input is renamed in-place to the target so most of the data is
reused without copy.

**Restartable merge (Dec 2026, `mergeThreadR2cDbs`).** With more than one
input, a `merge_sources(name)` table is created in the first input before it
is renamed to the target; each further source's file name is inserted there
in the same transaction as its rows, and the source is unlinked as soon as
that commits. The table is dropped when the last source is in. So: target
with `merge_sources` = unfinished merge (postprocess resumes with the thread
files left; a listed source that still exists is deleted, not merged twice);
target without it = finished database (replaced when new thread files
exist, as before). `R2CDatabase::merge_in_progress(path)` is the test.
`svaba run` startup (`removeStaleThreadFiles` in `run_svaba.cpp`) deletes
`ID.thread<N>.{r2c.db*,discordant.bam,corrected.bam,weird.bam}` of an earlier
run with the same id, and a half-merged `ID.r2c.db`; never a finished one.

Schema (built by `R2CDatabase::R2CDatabase()` in
`src/svaba/R2CDatabase.cpp`):

```
contigs(cname TEXT PK, contig_len INT, seq TEXT, frags TEXT, bps TEXT, n_reads INT)
reads  (cname TEXT FK, read_id TEXT, chrom TEXT, pos INT, flag INT,
        r2c_cigar TEXT, r2c_start INT, r2c_rc INT, r2c_nm INT,
        support TEXT, split_bps TEXT, disc_bps TEXT,
        r2c_score REAL, native_score REAL, seq TEXT)
        -- index: idx_reads_cname ON reads(cname)
pass_cnames(cname TEXT PK, somatic INT)   -- stamped by postprocess Phase 4
```

`pass_cnames` is the SQL-friendly equivalent of the v3 TSV-era
`.r2c.pass.txt.gz` / `.r2c.pass.somatic.txt.gz` filtered subsets:
`SELECT r.* FROM reads r JOIN pass_cnames p USING(cname);` for the
PASS subset, add `WHERE p.somatic = 1` for tumor-specific. One small
lookup table replaces gigabytes of duplicated rows.

`split_bps` / `disc_bps` are comma-joined `bp_id` lists — the
unambiguous per-BP attribution of each read. The categorical `support`
field (`split` / `disc` / `both` / `none`) is derived from these and
kept for query-friendliness. The `bps` column on the contig row also
carries each BP's id as the 2nd subfield, so viewers can join back
without a second table.

`frags` and `bps` retain their nested-string encoding from the TSV:
- `frags`: `|`-separated per fragment; within a frag, `:`-separated
  `chr:pos:strand:cigar:mapq:cpos_break1:cpos_break2:gpos_break1:gpos_break2:flipped`.
- `bps`: `|`-separated; within a row, `:`-separated 10 fields:
  `kind:bp_id:chr1:pos1:strand1:chr2:pos2:strand2:span:insertion`.
  `kind ∈ {global, multi, indel}`. Insertion is `.` when absent.

These could be promoted to proper relational tables (`contig_frags`,
`contig_bps`) in a follow-up — viewers parse them client-side today
because the TSV used the same encoding and there's value in keeping
the parser portable.

**Sentinels.** Empty `r2c_cigar` / `seq` (rather than NULL) when no
r2c alignment is available; score columns are `0.0` in that case.
SQL queries can filter via `WHERE r2c_cigar != ''` or
`WHERE r2c_score > 0`.

Performance: per-thread inserts run in one transaction per `writeUnit`
batch (`commit_and_begin()` at the end of the r2c block; until Dec 2026 it
was one transaction for the whole run: 85 GB WAL per thread on osteo7, a
2.5 h commit + checkpoint tail, nothing durable on a crash) with
`journal_mode=WAL` and `synchronous=OFF`. This is faster than gzip-text emission was — the
TSV had to format a string for every row; SQLite binds primitives
directly. On WGS data we measured ~1.7× speedup on the dump path
end-to-end (build + write).

## Exit status and worker failures (Dec 2026)

`runsvaba` returns an int (`svaba.cpp` returns it): 1 after an option error,
a failed startup check, a worker failure, or an output file that could not
be written; 0 for `--help`, `--learn-only` and a complete run.
- Startup order in `runSvabaImpl`: parse options,
  `checkBamsIndexed` (every `-t`/`-n` BAM must have an index), BWA index,
  header check, learning, (`--learn-only` returns here),
  `removeStaleThreadFiles`, then `writer.init` -- output files are opened
  only after everything that can fail at startup.
- Workers (`threadpool.h`): the job loop is inside try/catch.
  `workerFailed` -> `sc.fail(msg)` (first message kept, `sc.run_failed`
  set); every worker then drains the queue without processing and skips its
  final flush. `SvabaBatchWorkItem` prefixes the region to the message.
  `svabaThreadUnit`'s destructor never throws (close errors go to `sc.fail`).
- `SvabaOutputWriter`: a failed `WriteRecord` or a bad table stream throws;
  `close(failed)` returns false and names the files (gzstream sets badbit
  when `gzclose` fails, which is how a full disk shows on small outputs).
- Shared state touched by workers: `sc.warned` under `sc.warned_mtx`
  (`getIsizeCutoff`; every worker inserts at once when reads carry a read
  group learning did not sample -- the leading candidate for the Dec 2026
  `3d4a421` segfault), `sc.total_regions_done` atomic, read filter copied
  per walker (`svabaBamWalker::mr_`; `ReadFilterCollection::isValid`
  increments counters). TSan on a two-read-group test BAM: 12 races before,
  0 after.

## Blacklist-aware region pruning

`run_svaba.cpp` drops any queued region that is 100% covered by the
blacklist BEFORE the region is sent to a worker thread. Lives right after
`loader.countJobs(regionsToRun)`, before `sc.total_regions_to_process` is
set. Rule: for each `r` in `regionsToRun`, if
`sc.blacklist.FindOverlapWidth(r, true) >= r.Width()`, drop it.

This was a measured win. Previously each fully-blacklisted chunk (e.g. a
25 kb window on a decoy/alt/random contig) paid the full pipeline cost:
`QueryRegion` on the ref, `walker->SetRegion` + `readBam` (which
decompresses every BGZF block overlapping the region, parses each
bam1_t, allocates an `svabaRead`) — only to have `sc.blacklist.CountOverlaps`
drop every read at `SvabaBamWalker.cpp:218`. Now those regions never
hit a thread.

Safe because `sc.blacklist` has had `MergeOverlappingIntervals()` +
`CreateTreeMap()` called, so `FindOverlapWidth` can't double-count and
wrongly drop a partially-callable region.

The per-read blacklist check (`SvabaBamWalker.cpp`, in `readBam`) and the
per-BP check (`SvabaRegionProcessor.cpp`, `checkBlacklist`) still run for
regions that **partially** overlap — this prune only short-circuits the
100%-covered case.

Pruned regions don't get a `runtime.txt` row. That's intentional and
actually makes the runtime file cleaner (only regions that did work).

**Depth fix — blacklist reads still count toward DP (correctness).** The
per-read blacklist clause used to ride in `readBam`'s hard-drop branch
(`dup || qcfail || hardclip || blacklist → continue`), which `continue`d
*before* `cov.addRead`. So a read whose own alignment overlapped the
blacklist was dropped from the **coverage track too**, deflating DP for any
breakend in/near a blacklist (e.g. a simple-repeat at one breakend). Now the
blacklist test is split out: dup/qcfail/hardclip still hard-drop, but a
blacklist-overlapping read is added to `cov` (counts for depth) and then
`continue`d — kept out of assembly / weird_cov / cigar / training, but no
longer invisible to DP. The per-read filter uses the read's *full span*
(`AsGenomicRegion()`), so reads within ~one read-length of a blacklist edge
were affected too. (Duplicates are still excluded from DP, which is
conventional — so svaba DP reads a bit below IGV's dup-counting coverage.)

**Depth fix — `BreakPoint::addCovs` averages only populated ends.** `addCovs`
samples `cov` over a ±`COVERAGE_AVG_BUFF` window around *both* breakends and
used to divide by 2 unconditionally. If one end had no coverage data (an SV
mate region walked with `get_coverage=false`, or an interchromosomal
partner) it contributed 0 and silently **halved** DP. Now it divides by the
number of ends with `>0` coverage (`(c1+c2)/ends/W`), so a one-sided-tracked
junction reports the real depth at the tracked end. Both-ends-covered
behavior is unchanged.

## Options surface

`src/svaba/SvabaOptions.h`:

- `dump_weird_reads` is **compile-time-only** (`static constexpr bool`).
  Flip the literal in the header and rebuild to enable; there is
  deliberately no CLI path. Because it's `static constexpr false` by
  default, the compiler dead-code-eliminates every
  `if (sc.opts.dump_weird_reads) { ... }` branch at -O2+.
- `dump_discordant_reads`, `dump_corrected_reads`, and `dump_alignments`
  default **false** and are all enabled together by the single
  `--dump-reads` runtime flag (switch-case 1800 in `SvabaOptions.cpp`).
  They control, respectively:
    - `${ID}.discordant.bam`
    - `${ID}.corrected.bam`
    - per-thread `${ID}.thread${N}.r2c.db` (merged into `${ID}.r2c.db` by
      the postprocess step; see "r2c SQLite database")
  The fields are kept separate so individual callsites can key off
  their own concern (e.g. `svabaThreadUnit` gates `r2c_db_` opening
  on `dump_alignments` only), but there's no runtime path to toggle
  them individually — all three flip as a unit under `--dump-reads`.
  (Heads-up: the `--help` text and a comment in `SvabaOptions.{h,cpp}`
  still say `r2c.txt.gz` — stale strings; the actual emission is the
  SQLite `.r2c.db`.)
- Without `--dump-reads`, svaba produces the lean output set only:
  `bps.txt.gz`, VCFs, `contigs.bam`, `runtime.txt`, `discordant.txt.gz`
  (cluster-level, tiny). No per-thread `r2c.db`, no `corrected.bam`,
  no `discordant.bam`. This is the production default because the gated
  outputs can run to tens of gigabytes on deep samples.
- **`alignments.txt.gz` is gone.** The pre-rendered ASCII viewer output
  was replaced by the structured r2c dump (first `r2c.txt.gz`, now the
  SQLite `r2c.db` — same information, not pre-formatted).
  `AlignedContig::printToAlignmentsFile` and
  `BreakPoint::printDeletionMarksForAlignmentsFile` were removed; the
  surviving `AlignmentFragment::printToAlignmentsFile` is kept only
  because one `std::cerr` debug print in `BreakPoint.cpp` still calls
  it. `docs/alignments_viewer.html` still exists and still works on
  old `.alignments.txt.gz` files from previous runs, but new runs don't
  produce that file — use `docs/r2c_db_explorer.html` instead.

## Viewer suite (`docs/`)

Entry point is `docs/index.html`, a card grid pointing at the
sub-viewers (the suite moved from `viewer/` to `docs/`). All
client-side, no server required.

**Ground-truth labeling (`docs/truth_store.js`).** Shared module included by
`bps_explorer.html` and `comparison.html` for building a reusable truth set
while reviewing one fixed test BAM over time. Per-variant buttons
**Valid / Artifact / Germline / Ambiguous** in the detail panel save silently
+ immediately to `localStorage` (key `svaba_truth_v1`); a toolbar shows the
running label tally with **Export/Import JSON** for durability/sharing/version
control. bps_explorer also tints labeled rows with a colored left bar.
**Auto-save to repo file:** the toolbar's "auto-save to file" button links a
real `ground_truth.json` via the File System Access API (Chrome/Edge) and
writes it on every label change — point it at the committed
`docs/ground_truth.json` so the truth set lives in the repo with the project.
The file handle persists in IndexedDB (one permission re-grant click per
session via "reconnect"); merges are newest-`ts`-wins. Firefox/Safari lack the
API and fall back to Export/Import. The seed `docs/ground_truth.json` is tracked
(not gitignored).
Variants are keyed by **breakend coordinates + coarse type only** — NOT
bp_id/cname/svaba-version (per design: one BAM, "real or not real") — so labels
are run-independent; keys are orientation- and strand-agnostic (A/B breakend
order canonicalized) with a ±10 bp fuzzy fallback so small cross-version coord
shifts still resolve. All viewer uses are guarded by `if(window.SvabaTruth)` so
the HTML still works if the `.js` is absent. Logic verified via JavaScriptCore
(`jsc`); the exported `*.json` is NOT gitignored (commit it as your truth set).

- **`bps_explorer.html`** — primary viewer. Sortable table of bps rows,
  numeric filters (somlod/maxlod/qual/span/etc.), chip filters (counts
  are live — they reflect the current filter, not the full dataset),
  per-sample detail panel, small histograms for somlod/maxlod/span,
  IGV-navigation links in the IGV1/IGV2 columns (fires
  `fetch('http://localhost:60151/goto?locus=…', {mode:'no-cors'})`;
  requires IGV running with port 60151 enabled). r2c re-plot sub-panel
  was removed — that capability now lives in the standalone
  `r2c_explorer.html` below.
- **`r2c_db_explorer.html`** — current r2c viewer. Loads a `${ID}.r2c.db`
  (sql.js, runs SQL client-side) and renders the alignment plots for
  v4 SQLite-path runs. Reach for this one first.
- **`r2c_explorer.html`** — legacy re-plotter for the structured
  r2c TSV (`.r2c.txt.gz` from older runs, or filtered to
  PASS / PASS-somatic by `svaba postprocess`). Upload an
  `.r2c.txt.gz` / `.r2c.pass.txt.gz` / `.r2c.pass.somatic.txt.gz`,
  type or pick a contig name in the search box (browser `<datalist>`
  autocomplete, capped at 5000 entries), and get the alignment plot
  rendered in-browser: 10bp ruler, contig sequence, per-BWA-fragment
  summaries with `>/<` orientation rendering, per-breakpoint summary
  rows, and per-read gap-expanded CIGAR rendering with lowercase
  leading/trailing soft-clip bases placed at `start - lead_clip_len`
  (exact mirror of the old `AlignedContig::printToAlignmentsFile`).
  Prev/Next/Random navigation, imperfect-only and per-support-kind
  toggles, click-to-hide source-prefix legend. Load-once, explore
  many contigs — no need to load a bps.txt.gz first.
- **`alignments_viewer.html`** — legacy ASCII-plot viewer for
  `alignments.txt.gz` outputs produced by svaba runs *before* the r2c
  migration. New runs no longer produce `alignments.txt.gz`;
  `r2c_explorer.html` is the replacement. Kept in the tree so historical
  outputs still render.
- **`runtime_explorer.html`** — explorer for `runtime.txt` (the per-region
  timing TSV produced by `svabaTimer::logRuntime`, schema in
  `SvabaUtils.cpp`). Sortable table, region-range filter,
  runtime/contigs/discordant filters, IGV-click on the region column,
  prominent runtime histogram (defaults to log10 because runtime
  distributions are always long-tailed — see "Perf notes"). 17-column
  schema hardcoded from `SvabaUtils.cpp::svabaTimer::header`.
- **`comparison.html`** — side-by-side diff of two call sets (A vs B). Each
  upload box **auto-detects and accepts multiple files**, mixing formats:
  a NEW `bps.txt[.gz]` (any schema incl. v5 — robust to the `disc_cluster`
  column) **or** an OLD svaba VCF. OLD svaba uses *two* VCFs (sv + indel), so
  drop both into one box and they merge; BND mate-pairs are de-mated and
  decoded to chr/pos/strand (mirrors `vcf.cpp` `getAltString`, inverted),
  indels parse from plain REF/ALT. Matching is orientation-invariant, both
  breakends within the Tolerance (default 10 bp). Score thresholds are typed
  number boxes (blank = no limit), shown per-side by format: VCF → a single
  **LOD** box (= max sample `LO`); bps → **SOMLOD** + **MAXLOD**. Plus a
  global **span min/max** filter (interchrom span `-1` is treated as the
  LARGEST, since it spans chromosomes). Charts: agreement pie, by-type,
  by-span-size (with an `interchr` bin), by-confidence, and **SOMLOD/MAXLOD
  distribution histograms split A-only / B-only / Agree** (so you can see
  where the signal lives). Per-sample (genotype) column headers carry a
  hover tooltip glossing the FORMAT fields. Detail panel aligns A vs B by
  field *name* (works across VCF↔bps). Needs internet (pako + Chart.js CDN).
- **`learn_explorer.html`** — explorer for svaba's insert-size learning
  output (per-read-group insert-size / read-length distributions, learned
  inside `svaba run`; pairs with `scripts/plot_learn.sh`).
- **`sim_benchmark.html`** — scores svaba vs the `sim/` simulator truth.
  Loads `truth.bedpe` + a `bps.txt[.gz]` (streaming gunzip, auto-restricted to
  the truth's chromosomes so a genome-wide bps isn't drowned in off-target
  germline). Breakend-pair match (orientation-agnostic, ±tol). **Dual somlod +
  maxlod sliders** form a 2D gate (how svaba is really tuned); a sweep-axis
  selector picks which score the curves sweep while the other is the held floor.
  Charts: **call-level ROC** (TPR vs FPR + AUC + chance diagonal) and
  **Precision-Recall** (truth-level recall). Clicking the TP/FP/FN counts
  enumerates those variants in a table with **IGV links** (port 60151 goto).
  Optional **blacklist BED** masks regions: any truth (and, by default, any
  call) with a breakend inside a blacklist interval is excluded from scoring
  (excluding calls too keeps precision honest — a call matching a removed truth
  would otherwise become a phantom FP; toggle `also exclude calls in blacklist`
  to do truth-only). BED half-open semantics, binary-search overlap.
  Matching logic mirrors `sim/benchmark.py` (validated against it).
- **`sim_commit_compare.html`** — cross-commit tracker. Point it at a sim panel
  (or all of `/Volumes/wala24T/sim`) via a directory picker; it reads every
  `svaba_runs_<hash>/{run_meta.json,benchmark_summary.tsv}` (written by
  `sim/run_svaba_on_panel.sh`) and plots recall/precision/F1 and wall/CPU vs
  coverage, **one series per git commit**, filterable by panel & purity, plus a
  per-commit total-CPU bar and an accuracy-vs-compute trade-off scatter. Loads
  via `<input webkitdirectory>` (Chrome/FF/Safari; no server) — also accepts
  dropped loose files for a single commit. The folder hashing + `run_meta.json`
  schema are produced by `run_svaba_on_panel.sh`. Also has a **per-event matrix**
  (event × commit → TP ✓ / FN ✗ / FP ●, IGV links) so you can see which commits
  got each truth event right/wrong; it reads the per-BAM `<tag>.events.tsv` that
  `benchmark.py --events-out` writes. Matrix views: FN (missed by ≥1 commit),
  disagreements (some TP some FN), TP (all), FP (clustered by locus within 500 bp;
  FP rows carry no size so the bin is derived from coords via `binOf`).
  **Score-threshold explorer:** per-commit somlod + maxlod **sliders** re-score
  recall/precision/F1 **live** from the events (no re-run), so you can find the
  best 2D cutoff per svaba version and compare. This needs `events.tsv` to be a
  **per-CALL** table: `benchmark.py --events-out` emits one `TP` row per matching
  call (carrying the matched truth's stable id/coords/type + the CALL's
  somlod/maxlod), one `FP` row per unmatched call, and one `FN` row per unmatched
  truth. At cutoff `(sc,mc)`: recall = |distinct truth ids over passing TP rows| /
  |truth|, precision = |passing TP| / (|passing TP| + |passing FP|) — re-scores
  EXACTLY to the fixed-cutoff summary at the slider minimums (`scoreAt` in the
  HTML). The charts/table are events-driven (fall back to the static summary for a
  commit lacking events); the compute chart/bar stay summary-driven (cutoff-
  independent). Slider drag updates charts/table live (rAF-throttled) and refreshes
  the event matrix on release. **Null-LOD calls always pass the slider** — svaba1
  VCFs carry no SOMLOD/MAXLOD (`benchmark.py` leaves them empty → null), so the
  calls are taken at face value and that commit's sliders are auto-disabled
  ("no LOD in calls — taken as-is"). **Evidence-type checkboxes** (DSCRD / ASSMB /
  ASDIS / INDEL / …) filter which calls count, for both bps and VCF: `events.tsv`
  has a trailing `evtype` column from the bps `type` col / VCF `INFO/EVDNC`
  (`benchmark.py`); the viewer (`callPasses`) gates each call on LOD **and** type.
  A **third per-commit slider, `contig_conf`** (the alignment-confidence /
  `WEAKCONTIG` score, bps cols 40/41), is also re-scorable live: `benchmark.py
  --events-out` records the per-call min-over-breakends `contig_conf` as a
  trailing column; null (svaba1 VCF, no such field) → always passes + slider
  disabled. `callPasses` gates on somlod/maxlod/contig_conf (each null-tolerant)
  + type. Pairs with the 2.1.2 Rule E (XS-uniqueness penalty) — raising
  contig_conf preferentially drops ambiguous/multi-mapping contigs.
- **`bps_viewer.html`** — legacy light-theme viewer, uses external
  `app.js` + `styles.css`.

## tracks/ and blacklists

`tracks/hg38.combined_blacklist.bed` is the one to feed `svaba run
--blacklist`. It's a **regeneratable artifact** — produced by
`scripts/combine_blacklists.sh` from the component files in the same dir. Don't
hand-edit it; edit a component file and re-run the script.

**Annotation tracks (for `--annotation`, NOT `--blacklist`).** Labeled BEDs
consumed by the v6 `repeat_anno` column (see "Sequence annotation" section).
Both are **regeneratable artifacts** from UCSC hg38 database dumps, gzipped
(the `--annotation` loader reads `.gz` natively). col4 label uses `/` as the
hierarchy separator (survives the loader's `:`/`|`/tab sanitization):
- `hg38.rmsk.bed.gz` — full RepeatMasker (~5.68M intervals), label
  `repClass/repFamily/repName` (e.g. `SINE/Alu/AluY`, `LINE/L1/L1HS`):
  ```bash
  curl -sL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz \
   | gunzip -c | awk -F'\t' 'BEGIN{OFS="\t"}{print $6,$7,$8,$12"/"$13"/"$11}' \
   | gzip -c > tracks/hg38.rmsk.bed.gz
  ```
- `hg38.segdups.bed.gz` — segmental dups / `genomicSuperDups` (~70k intervals),
  label `SegDup/<partnerChrom>` (e.g. `SegDup/chr15`):
  ```bash
  curl -sL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz \
   | gunzip -c | awk -F'\t' 'BEGIN{OFS="\t"}{print $2,$3,$4,"SegDup/"$8}' \
   | gzip -c > tracks/hg38.segdups.bed.gz
  ```
Usage: `svaba run ... --annotation tracks/hg38.rmsk.bed.gz --annotation
tracks/hg38.segdups.bed.gz`. Then filter the bps `repeat_anno` column (e.g.
`/SegDup/` = mismapping suspect, `SINE/Alu` on both ends = Alu–Alu NAHR).
Verified: the chr22:17674550/17674665 Alu-mediated deletion self-annotates
`SINE/Alu/AluSx3|SINE/Alu/FAM`.

Components (as of last pass):
- `hg38.blacklist.sorted.bed` — ENCODE-style high-signal regions. (NB: fully
  contained in `hg38.manual.blacklist.bed` — 0 bp outside it — so including it
  is a no-op after `--merge`.)
- `hg38.high_runtime.bed` — regions empirically slow to assemble.
- `hg38.manual.blacklist.bed` — ad-hoc bad-list, curated.
- `hg38.nonstd_chr.blacklist.bed` — full-contig entries for every
  chrUn/*_decoy/*_alt/*_random/chrEBV/HLA-* contig in the reference,
  generated from `tracks/chr` (a GRCh38 fasta-header dump).
- `hg38.rmsk.simple_repeat.bed` — UCSC RepeatMasker simple-repeat
  regions (~704k; **median width 36 bp**).
- `hg38.rmsk.simple_repeat.min100.bed` — the simple-repeat track filtered to
  **≥100 bp** (48,245 regions). This is the component now fed to the combine
  step (see below).

**`<100 bp` simple-repeat removal.** ~93% of the *old* combined blacklist
(655,436 / 707,578 regions) was `<100 bp` microsatellites, all from
`hg38.rmsk.simple_repeat.bed` — yet only 6% of covered bp. As a *hard*
blacklist these tiny entries do real damage (a 36 bp `(CA)n` at a breakend
auto-flags the BP `BLACKLIST`, drops its reads from assembly, and — until the
depth fix above — from coverage), while svaba already handles short repeats
dynamically (`local_blacklist` via `find_repeats`, `REPSEQ`, homology
filters). So the combined blacklist is now built from the **≥100 bp** filtered
track: `awk -F'\t' '($3-$2)>=100' …simple_repeat.bed > …min100.bed`. Result:
707,578 → **47,787 merged intervals** (14.8× fewer), losing only ~6% of
covered bp; all high-signal/decoy/runtime regions retained. The drop is
almost entirely the removal (merging the full set alone only gets to ~631k).

`scripts/combine_blacklists.sh` has three modes: plain concat (default),
`--merge` (sort + `bedtools merge` with distinct-label aggregation), and
`--clip GENOME` (clip interval ends to real contig length). `--clip` accepts
a `.fai`, a 2-col `chrom<TAB>length` TSV, or svaba's `tracks/chr` dump — the
reference `.fai` is the most reliable source if `tracks/chr` is missing.

**`combine_blacklists.sh` bugfix:** the clip-step awk was missing `-F'\t'`,
so it re-tokenized multi-word labels (`High Signal Region`,
`…Family=Simple_repeat +`) on whitespace and emitted ragged column counts
that broke the downstream `bedtools merge`. `--merge --clip` on any labeled
BED was broken before this; fixed by adding `-F'\t'` to the clip awk.

Preferred invocation for refreshing the combined blacklist (note the
`min100` component and the `.fai` clip genome):

```bash
awk -F'\t' '($3-$2)>=100' tracks/hg38.rmsk.simple_repeat.bed \
  > tracks/hg38.rmsk.simple_repeat.min100.bed
./scripts/combine_blacklists.sh --merge --clip /path/to/genome.fasta.fai \
  -o tracks/hg38.combined_blacklist.bed \
  tracks/hg38.blacklist.sorted.bed \
  tracks/hg38.high_runtime.bed \
  tracks/hg38.manual.blacklist.bed \
  tracks/hg38.nonstd_chr.blacklist.bed \
  tracks/hg38.rmsk.simple_repeat.min100.bed
```

## Perf notes (empirical, from profiling the HLA region on M3 Ultra)

From a `sample`-based CPU profile with `-p 16`:

- **96% of worker time is inside `SvabaRegionProcessor::process`**.
  Four buckets soak it up:
  - BWA alignment: **~38%** (`mem_align1_core`, `mem_chain`, seed lookups
    `bwt_sa`/`bwt_occ*`, `ksw_extend2`)
  - Fermi-lite assembly: **~27%** (`fml_assemble`, `fml_fmi2mag*`,
    `rld_rank2a`, `unitig_unidir`)
  - BFC error correction: **~17%** (`SeqLib::BFC::ErrorCorrect/Train`,
    `kmer_correct`, `bfc_*`). User-controllable via the ec flags.
  - BAM walking: **~9%** (`svabaBamWalker::readBam`)
- **IPC ≈ 3.0** on Apple Silicon P-cores (theoretical max ~8, typical
  real workloads 1.2–2.5). The code is already running near the silicon's
  sustained envelope; algorithmic rewrites have diminishing returns.
- **Voluntary context switches ≈ 42 across a 56s run** — i.e. essentially
  zero. Which means **there is no allocator contention, no mutex
  contention, no I/O blocking** to fix. jemalloc/mimalloc on macOS **lost
  to libmalloc by 5-10×** in an A/B test (DYLD interposition overhead +
  Apple's nanomalloc fast path for small allocs). Save the allocator swap
  for the Linux production box — on Linux it's often a 10–20% win; on
  macOS don't bother.
- **BWA and fermi-lite default to `n_threads = 1` internally**
  (`mem_opt_init` at `bwamem.c:100`, `fml_opt_init` at `bfc.c:21`) and
  svaba never mutates them. `kt_for` samples in the profile are the same
  worker thread running inline, not spawned threads. So svaba's `-p N`
  is 1:1 with worker threads; there's no multiplicative thread fan-out.

Thread-count guidance on this 20 P-core + 8 E-core box:
- `-p 20` is the default sweet spot. One worker per P-core; E-cores absorb
  macOS background work, jemalloc bg thread, etc.
- `-p 26` or `-p 28` is possible but the extra threads land on E-cores
  and become tail latency (E-core is ~50% the speed of a P-core). Usually
  a wash or slight loss vs `-p 20`.
- Load imbalance is the main remaining utilization gap. On a 3 Mb test
  region, utilization was ~63%; on a 10 Mb region it climbed to ~78%; on
  full chromosome / WGS expect 85–90%. Tail regions (HLA, centromere,
  high-coverage weird spots) dominate wall clock.

Thread-scaling on a 2-socket Linux Xeon (2×8 cores + HT, 32 vCPU), chr17
tumor/normal WGS — full data + plots in `opt/thread_scaling/` (harness:
`opt/thread_scaling.sh` + `opt/thread_scaling_plot.R`):
- Sweet spot = physical core count (`-p 16`): 83% efficiency vs `-p 4`, CPU
  only +12%. Beyond that hyperthreads add CPU ~6× faster per thread
  (`-p 32`: −22% wall, +41% CPU-h).
- No sharp knee at the socket boundary; NUMA is second-order at this scale.
- Memory ≈ 5.5 GiB fixed + ~0.55 GiB/thread.
  (Measured with `THREAD_CONTIG_LIMIT = 5'000`, which made RSS climb through
  a run; back at 250 since 2.5.1, chr1 `-p 24` stays flat at ~9.7 GiB.)

Build flag recommendation for production runs (see "Build system"):
`-O3 -mcpu=native` on bwa + fermi-lite + (via `CMAKE_CXX_FLAGS_RELWITHDEBINFO`)
the svaba C++. Measured 5–15% wall-time gain expected on top of the default
RelWithDebInfo build.

## Cloud scatter-gather (`scripts/svaba_cloud.sh`)

`svaba_cloud.sh` parallelizes a WGS run across multiple GCP VMs — one
per chromosome partition — sharing a single read-only persistent disk.
Each VM runs `svaba run -k <partition>` independently; outputs go to a
GCS bucket; an optional `--merge` step concatenates the per-partition
`bps.txt.gz` files and runs `svaba postprocess`.

**Per-shard startup tax (measured) + the `--bam-params` fix.** Every `svaba
run` re-derives insert size via `LearnBamParams::learnParams()`, which samples
~1M reads/window at each chromosome midpoint (≈ many millions of reads, ×2 for
tumor+normal) **regardless of `-k`**, plus loads the ~5.4 GB BWA index. Measured
on a 1 Mb shard (`-p 8`, SG.WGS.UCLA tumor / 21-RG blood normal): **~5.4 CPU-min
of pure fixed overhead** (the 21-RG normal alone forced an 11.8M-read sweep
because its RGs span the genome), Max RSS 7.2 GB. Across a 322-shard fixed-chunk
scatter that's **~27 CPU-h of redundant overhead** (~¼ of the cost) + billions
of random reads against the shared BAM disk. Two mitigations: (1) **chromosome-
group sharding** (this script's default, ~6 shards → pay it 6× not 322×); (2)
**`svaba run --learn-only --bam-params FILE`** to learn once, then every shard
runs `--bam-params FILE` to load+skip the sweep (v2.2.0; `loadBamParams`/
`writeBamParams` in `LearnBamParams.cpp`, matched to the run's BAMs by path; a
missing/partial file silently falls back to full learning). The HTML
`docs/svaba_cloud_launcher.html` generates all of this (form → commands + cost +
monitor), incl. a Step -1 that emits the `build_svaba_image.sh` command and a
worker-image dropdown populated by pasting `gcloud compute images list`. The
script supports `--spot`, `--max-concurrent N` (bounded-concurrency waves),
`--chunk-mb M` (fixed-size shards, e.g. 10 Mb → 322 shards), and
`--bam-params-gcs` (workers fetch the insert-size cache and `--bam-params` it).
The launcher is static (file://) by default; running `python3
scripts/svaba_cloud_serve.py` turns it live — it serves the page + JSON
endpoints (`/api/images|progress|vms|serial|run|joblog`) that shell to your
gcloud, giving an auto-populated image dropdown, an auto-polling progress +
worker-VM dashboard, ▶ run buttons, and a per-worker svaba-log viewer
(`/api/serial` SSH-tails the worker's `/var/log/svaba_startup.log` — set by the
`exec >` redirect in svaba_cloud.sh's worker startup — and falls back to the
serial console; the serial console alone does NOT carry the worker output on the
newer guest-agent image). The page detects the backend via an injected
`window.SVABA_BACKEND`/token; localhost-bind + token + same-origin guard the
`/api/run` exec path. NB: also right-size memory — the hg38 index needs ~6–7 GB, so
`n2-highcpu-2` (2 GB) OOMs; use ≥8 GB (`n2-standard-*`). And CPU-hours aren't
portable: an n1/n2 vCPU is ~2–4× slower than an Apple M-series P-core, so cloud
CPU-h ≫ local CPU-h for the same work — not a bug.

**Worker safety + gather rework (2026-11-26, tested only with local gsutil/gcloud
stand-ins, not yet on real VMs).** `--max-hours H` (default 12) passes
`--max-run-duration` + `--instance-termination-action=DELETE`, so GCP deletes a
worker whatever its state. The worker startup script has an EXIT trap: on any
failure it uploads `${ID}_part<i>.worker.log`, writes a failed marker and
self-deletes (before, a failed svaba left the VM up and billing). Markers moved
to `${BUCKET}/.status/${ID}/part<i>.{done,failed}` and are kept; `--resume`
launches only shards without a done marker (and is a merge-only call when none
are left). The poller treats "failed marker" or "VM gone with no marker" (spot
preemption / time cap) as terminal and refuses to merge an incomplete set.
Workers upload every `${ID}_part<i>.*` file (adds `discordant.txt.gz`,
`bamqc.tsv`, learn tables, per-thread `--dump-reads` files). `--merge` now:
strips the repeated header lines from the concatenated `bps.txt.gz` and
`discordant.txt.gz` (postprocess only recognises a header on line 1 of each),
`samtools cat`s the unsorted contigs BAMs, renumbers per-thread dump files to
`${ID}.thread<i*1000+N>.*`, runs `svaba postprocess` (binary via `--svaba` /
`$SVABA`) and `svaba tovcf` when the `-G` / first `-t` paths exist locally.
Check: a run split into two fake shards merges to byte-identical bps subsets,
discordant table and VCFs.

**Merge memory cap (2026-11-26).** The local postprocess + tovcf steps run
through `run_capped` under `systemd-run --user --scope -p MemoryMax=<N>G`
(`--merge-mem-gb N`, default 85% of RAM, 0 = off; `ulimit -v` when no systemd
user scope). A capped step is killed (exit 137) and the script stops with a
message. Added after the osteo7 gather thrashed the VM in tovcf (see the tovcf
"Streaming + memory" note). Sizing for the merge machine: bps sort =
postprocess table sorts use 40% of available memory (temp runs beyond it;
needs disk ~ the gzip-1 size of the table); tovcf < 1 GB.

Architecture rationale: svaba's bottleneck is BWA FM-index random
lookups, which are latency-bound and NUMA-hostile. Multi-socket servers
waste half their threads on cross-socket access. Small single-socket VMs
(e.g. `c3d-highcpu-30`, AMD Genoa, ~128 MB L3, no NUMA) give each
worker full-speed local memory. Horizontal scaling across VMs beats
vertical scaling to more threads on a big box.

On dual-socket Xeon servers (measured on 2×20-core Xeon @ 2.8 GHz),
jemalloc is the single biggest optimization — 37% wall-time reduction at
38 threads by eliminating glibc arena lock contention. NUMA pinning
(`numactl --cpunodebind --membind`) is second-order at ≤40 threads on
a 2-socket box but matters more on 4-socket or at higher thread counts.

Disk I/O is ~9% of wall time (sequential BAM streaming). NVMe is
unnecessary; standard persistent disk or even gcsfuse over a GCS bucket
is fine.

Interchromosomal SVs: both breakends get assembled independently by
whichever partition contains the discordant read pileup. The merge +
dedup step in `svaba postprocess` pairs them. No calls are lost.

## Coordinate conventions (0-based internal, 1-based output) — audited

The invariant: **everything internal is 0-based** (htslib/bwa/C++); the `+1` to
1-based happens **only at the final emission**. Audited end-to-end:

- **Intake** (0-based): `Position()` / `MatePosition()` / `b->core.pos` (htslib)
  and bwa alignments.
- **Storage** (0-based): `GenomicRegion.pos1/pos2`, `cpos` (contig pos),
  `m_reg` (discordant cluster), indel breakends. No internal 1-based methods.
- **Reference** (0-based): `RefGenome::QueryRegion` → `faidx_fetch_seq` is
  0-based-inclusive; `ref = QueryRegion(b1.gr.pos1)` is consistent.
- **bps.txt.gz**: emit `gr.pos1 + 1` (`BreakPoint::toFileString`); parse
  restores `pos1_1idx - 1`. Symmetric round-trip.
- **VCF**: emit `+1` for POS, the BND mate locus, and symbolic END/POS.
- **`discordant.txt.gz`** (now 1-based, was inconsistent): the cluster edge is
  `m_reg.pos2` for a '+' cluster (= `max PositionEnd` = `bam_endpos`, already the
  1-based last aligned base) and `m_reg.pos1 + 1` for a '-' cluster (0-based
  start → 1-based). Previously the '-' branch emitted the raw 0-based start, so
  '+' and '-' rows used different conventions.
- **`r2c.db`**: deliberately **0-based** (read `Position()`, fragment
  `Position()`, `gbreak`, and the `bps`-subfield `gr.pos1`). It's an
  internal-like, BAM-adjacent dump — the read positions mirror the BAM (0-based)
  on purpose; not converted.
- **Cluster id (`m_id`) / `toRegionString`**: encode 0-based coords and are left
  as-is — they're identifiers (shared by the bps contig column, `discordant.txt`
  `id`, and the `DC:Z` tag) where only mutual consistency matters, and `m_id`'s
  '+' edge uses `PositionEnd()` (0-based-exclusive). Don't read them as
  coordinates.

Gotcha that bit us twice: `PositionEnd()` = `bam_endpos` = the 0-based coord
**one past** the last aligned base. So `PositionEnd()` numerically equals the
**1-based** last aligned base. Storing it as a 0-based value (the old
`gbreak2 = PositionEnd()`) and then `+1`-ing at emission double-shifts. The
0-based last aligned base is `PositionEnd() - 1`.

## Conventions

- **File naming**: `src/svaba/Svaba*.{cpp,h}` for the svaba-specific files
  (PascalCase, first letter capitalized). Intentional lowercase / snake_case
  exceptions live at the top of `src/svaba/` (`refilter`, `run_svaba`,
  `svaba`, `threadpool`, `tovcf`, `vcf`). Don't introduce new lowercase-first
  names; if you rename something on a case-insensitive filesystem (macOS),
  do it via `git rm --cached <lower> && git add <Upper>` or git's `core.ignorecase`
  will hide the rename from the index.
- **C++ style**: snake_case methods inside ClassName, 2-space indent,
  header/impl split. Don't introduce new formatting unless asked.
- **Statistical code lives in `SvabaModels.*`**; breakpoint glue lives in
  `BreakPoint.*`. Keep statistical primitives in the models file, not
  inlined into BreakPoint.
- **LL/LOD values in this codebase are always log10**, not natural log.
- **`aN, dN, aT, dT`** = alt count / depth in normal and tumor; **`f`** =
  allele fraction; **`e_fwd`/`e_rev`** = forward/reverse error rates from
  the artifact model. These names are used consistently throughout this
  file.
- **Option codes** in `SvabaOptions.cpp::longOpts`: 1001-1099 = mode,
  1100s = assembly (unused since the SGA options went), 1200s = EC, 1300s = discordant, 1400s = filter,
  1500 = chunking, 1600s = bwa-mem tuning, 1700s = output/DBs, 1800 =
  dump-reads. Keep the ranges coherent when adding new options.

## Distant-read recovery (v5, assembly-driven)

The mate-region lookup below is **discordant-driven** — it only fires when
there are discordant reads pointing at the other breakend. A large SV
detected purely by **assembly** (the contig itself spans the junction, zero
discordant pairs) therefore never collects the reads sitting at its distant
breakend, so split support there — often the normal/blood — is invisible and
the call looks falsely **somatic off one end only**. (You'd see it in IGV:
clear normal read support at the distant breakend that svaba never counted.)

Fix lives in `SvabaRegionProcessor::process`, between contig alignment and
the r2c loop: `computeDistantRegions()` scans each **multi-fragment** contig
(≥2 aligned fragments = SV candidate) for fragment loci that are distant from
region A (padded ~2 insert sizes) AND not already covered by the discordant
mate-lookup (`mate_regions_for_native`), honoring the blacklist and the
`maxMateChrID` gate, capped at 6 windows. Those windows are then fetched for
**every** sample (`SetRegions`+`readBam`, `get_coverage=true`) and appended
to `walker->reads`. The existing r2c loop, the deferred native realignment
(keyed on `HasR2C()`; its local index now also includes the distant regions),
and `splitCoverage` then count the distant-end reads automatically — so the
normal's support is seen and the somatic/germline call is corrected. Fetching
with coverage on also populates `cov` at the distant breakend, so DP there is
right too (feeds `BreakPoint::addCovs`, which already averages only populated
ends).

This is **r2c-only** — it does NOT feed the distant reads back into the fermi
assembly (a harder rewire, deferred); it fixes the *support counting and the
somatic decision*, not the assembled contig. Key accessor:
`AlignedContig::getFragmentGenomicRegions()` (each fragment's `m_align`
contig→reference locus). Not behind a CLI flag (gated by construction).

## Adapter filter 3′-clip fix + somatic-safety kmer net (KC) — June 2026

Two coupled false-somatic fixes, both rooted in the same principle the user
(svaba author) insists on for a *somatic* caller: **a normal/blood read that
spans a candidate-somatic junction must NEVER be invisible to scoring, no
matter how it was filtered (adapter, blacklist, …)** — a missed normal read is
a false somatic call. Traced on the `chr22:17674550/17674665` ~115 bp
Alu-mediated deletion (the same locus as the `LOWICSUPPORT` note above).

**1. `hasAdapter` 3′-clip fix (`SvabaBamWalker.cpp`).** `hasAdapter()` decides
whether a read is adapter read-through (fragment shorter than the read) and, if
so, `continue`s it BEFORE assembly/r2c — so the read is never assembled and
never r2c-aligned. The old geometric rule used **total** soft-clip:
`exp_ins_size = len − NumClip(); if |exp_ins_size − |isize|| ≤ 6 → adapter`.
That signature is *also* exactly a split read across a **small** SV: a forward
`64S86M` read at the deletion right-anchor has aligned 86 ≈ isize 87, so it was
tossed as adapter even though its 64 bp 5′ clip realigns to the left anchor
(genomic Alu, 17,674,480–17,674,544), i.e. it is a genuine split read. Root
cause: adapter read-through can **only** land on the read's **3′ end** (you
sequence the insert 5′→3′ and read through into the 3′ adapter), so a 5′-end
soft-clip is always split-read signal, never adapter. Fix: new
`threePrimeSoftClip(r)` helper (trailing clip for fwd, leading for rev), and
(a) early-return `false` when the **5′** clip ≥ `MIN_SPLIT_ANCHOR_CLIP` (10 bp),
and (b) judge the read-through geometry on the **3′** clip alone. Verified: the
`64S86M` fwd read now reaches r2c (`R2C HIT … 150M`) and is `SPLIT_COV
CREDITED` for the normal, flipping the call from somatic to germline. (Its
reverse mate `63S87M` is still adapter — its clip is genuinely 3′ — which is
fine: same QNAME already credited via the fwd mate; we don't double-count the
pair.) Caller-side → needs a fresh run.

**2. Somatic-safety junction-kmer net (the `KC` FORMAT field).** A backstop so
the safety principle holds even when a read is *legitimately* excluded
(blacklist-self, 3′-adapter mate, etc.). Reads dropped by the blacklist-self
and adapter `continue`s are now stashed `(qname, raw seq)` into
`svabaBamWalker::excluded_reads` (a per-region shadow pool, cleared in
`clear()`, capped at `MAX_EXCLUDED_POOL=100000`). In
`SvabaRegionProcessor::process`, **before** the `scoreBreakpoint()` loop, each
BP's `junctionKmer(20)` (bps col 53) is scanned against every sample's shadow
pool: a unique read (by qname) carrying the kmer at **≥19/20 bp, either
strand** counts. Match is alignment-free and pigeonhole-accelerated
(`seqHasKmerFuzzy`: a ≤1-mismatch hit leaves one exact 10-mer half →
`find()` the half, verify ≤1 mismatch). BPs with `jxn_kmer == "."` (imprecise /
DSCRD-only / repeat / short contig) are skipped, which auto-excludes
microsatellite over-match. **Double-counting is avoided** by deduping the kmer
hits against `allele[pref].supporting_reads` (reads already credited via
r2c/split/disc) — critical because an excluded mate shares its qname with the
recovered r2c read.

The per-sample count lands on `SampleInfo::kmer_alt` (summed in `operator+`,
so `n.kmer_alt`/`t.kmer_alt` aggregate from the per-`allele` entries) and is
**folded into the normal alt count** in `BreakPoint::score_somatic`:
`n.alt += n.kmer_alt;` right before `scaled_alt_n` is computed and fed to
`SvabaModels::SomaticLOD`. n.alt there is a post-aggregation local (the emitted
core `a.alt`/per-sample `AD` are already fixed before `score_somatic`), so this
does NOT corrupt AD — it only makes the somatic test see normal evidence it
would otherwise miss. Over-counting the normal only ever makes a call *less*
somatic (the safe direction).

**Indel kmer frame bug (fixed 2.5.1).** An indel BreakPoint's `seq` is the
contig in **BAM/genome-forward** orientation (`r->Sequence()` in the indel
ctor), the same frame as its `b1.cpos`. `junctionKmer()` used to run every BP
through `cpos_on_m_seq()` (BAM-forward → assembly-native), which on a
*flipped* contig mirrored the indel's position, so the indel `jxn_kmer` was
plain reference sequence ~tens of bp away. The KC net then credited ordinary
reference reads in the normal as alt (KC 1–3) and flipped true somatic indels
to germline. Now indels use `b1.cpos` directly; SVs (whose `seq` is m_seq)
still convert. Lesson: check which frame `seq` is in before converting cpos.

**`KC` FORMAT field (genotype schema bump; core columns unchanged at 54/v5).**
`kmer_alt` is emitted as the **10th, trailing** subfield of each per-sample
genotype block: `GT:AD:DP:SR:DR(/CR):GQ:PL:LO:LO_n:KC`. Appending it last keeps
`SampleInfo::FillFromString`'s positional parse of fields 1–9 intact (new
`case 10` reads KC; older pre-KC bps rows simply lack it and default to 0).
Readers updated: `SampleInfo::toFileString`/`FillFromString` (BreakPoint.cpp),
`vcf.cpp` (`kSvFormat`/`kIndelFormat` + `##FORMAT=<ID=KC>` lines; per-sample
values already flow through `al.toFileString`), `docs/bps_explorer.html`
(positional parser `p[9]`, detail panel, legend), `docs/comparison.html`
(`SV_FORMAT`/`INDEL_FORMAT`/`FORMAT_KEY`). **postprocess needs NO change** —
KC lives inside the genotype column, so the tab-column count is unchanged
(verified: 56 tab-cols in/out, every genotype has exactly 10 colon-fields).

Verified end-to-end on chr22: deletion normal `SR` went 0→1 (hasAdapter fix);
the kmer net shows nonzero `KC` on nearby indels where excluded reads carried
the kmer (`_47C`: N KC=1, T KC=7) and `KC=0` on the deletion where r2c already
counted the read (dedup working); `tovcf` emits `…:LO_n:KC` + the `##FORMAT`
line; `postprocess` round-trips.

## Sequence annotation: `--annotation` BED + `repeat_anno` / `poly_a` (v6) — June 2026

Non-filtering annotation of each breakend, so users can *tune* what to trust
(Alu–Alu NAHR vs SegDup mismapping vs L1 MEI) instead of doing it post-hoc.
**Deliberately NOT a filter and NOT a svaba-internal repeat classifier** —
sequence-level repeat *classification* is RepeatMasker/Dfam's job (divergent
copies, many families); svaba just *overlaps* whatever labeled track you bring.
Two new trailing core columns bump the bps schema **v5 (54 cols) → v6 (56
cols)**.

- **`--annotation <BED>`** (`SvabaOptions.cpp` code **1703**, `annotationFile`,
  repeatable). Loaded in `run_svaba.cpp` right after the blacklist via **zlib
  `gzopen`/`gzgets`** (plain + .gz transparently), col-4 label preserved,
  `:`/`|`/tab sanitized out of the label (protects the bps colon-test and the
  `b1|b2` separator). **NOT merged** (merging would fuse distinct families).
  Stored in `sc.annotation`, a `GenomicRegionCollection<AnnoRegion>` where
  `AnnoRegion : GenomicRegion { std::string label; }` carries the label INLINE
  — required because `CreateTreeMap` CoordinateSorts `m_grv`, so a parallel
  label vector would desync from `FindOverlappedIntervals` indices.
- **`repeat_anno` (col 55)** = `"b1labels|b2labels"`, comma-joined unique labels
  per breakend (either side may be empty; whole field `"."` when no track /
  overlap). Computed in `BreakPoint::setSequenceAnnotations()` (called at the end
  of `scoreBreakpoint()`): `sc->annotation.FindOverlappedIntervals(b.gr, true)`
  → `sc->annotation[idx].label`. Only recomputed when a track is loaded;
  otherwise the parsed-from-file value is kept so refilter/tovcf round-trip
  **without** `--annotation`.
- **`poly_a` (col 56)** = longest poly-A or poly-T homopolymer run (bp) in the
  `insertion` field — the retrotransposition / processed-pseudogene (MEI)
  signal. Deterministic from `insertion`, so it recomputes identically on every
  path. 0 when no insertion.

Both are `:`-free, so the parser's nested colon-test for trailing core columns
(`BreakPoint.cpp`, after the `disc_cluster` parse) extends cleanly:
`bp_id → jxn_kmer → disc_cluster → repeat_anno → poly_a`. `header()` and
`toFileString()` emit them after `disc_cluster`; `tovcf` emits
`INFO/REPEAT_ANNO` + `INFO/POLYA` (registered on both SV and indel header
builders). **postprocess needs NO change** (sort/dedup keys are cols ≤37 and it
slabs whole lines — verified 58 tab-cols in/out, genotype still 10 fields).
Viewers: `docs/bps_explorer.html` gained `V6=["repeat_anno","poly_a"]` + a
`V6_N` snap branch (sample-start detection already skips named core cols);
`docs/comparison.html` needs no change (reads core by name, detects samples by
`t`/`n` prefix). The user (svaba author) maintains RepeatMasker/SegDup tracks
under `tracks/` — feed those, or any labeled BED.

Verified on chr22 with a synthetic `anno.bed`: the 17674550/17674665 deletion
got `repeat_anno=AluY|L1HS` (reciprocal row `L1HS|AluY`, per-breakend ordered);
a poly-A-bearing insertion got `poly_a=7`; `tovcf` emitted `REPEAT_ANNO=AluY|L1HS`
and the `##INFO` lines; postprocess preserved both columns.

## Mobile-element insertions (v8 schema) — November 2026

Approved by the author as an exception to the "no internal repeat classifier"
stance above: MEIs need it because the call itself is wrong without it. An
L1/Alu/SVA insertion's junction contig = unique site flank + element sequence;
BWA puts the element part on an arbitrary reference copy at MAPQ ~0, so the
row was a translocation to a random copy, vetoed LOWMAPQ/BLACKLIST/COMPETEDISC
(HG008: 0/14 truth INS:ME; only 3' transductions passed, as BNDs).

- **Index** — `MobileElement.{h,cpp}`: 13-mer index over the consensus set,
  best colinear chain per (element, strand, 16-bp diagonal bin ±1);
  low-complexity k-mers (period <= 6: poly-A, SVA hexamer VNTR) never indexed.
  Built-in set = `MobileElementConsensus.h`, GENERATED from
  `tracks/mobile_elements.fa` by `scripts/gen_me_consensus.py` (L1HS: samtools
  consensus of the 306 full-length hg38 L1HS copies; AluY, SVA_F: Dfam CC0;
  terminal poly-A stripped). `--me-fasta` (code 1704) replaces it, `--no-mei`
  (1705) disables; `sc.me_index` (null when off), built in `run_svaba.cpp`.
- **Annotation** — `AlignedContig::annotateMobileElements()` (end of the ctor,
  before blacklist/scoring). Fragments: ME (element hit + poly-A covering >= half
  the segment AND MAPQ < 20), ANCHOR (MAPQ >= 20, >= 40 bp), else JUNK; runs of
  ME/JUNK between anchors are one element block. A confidently placed (MAPQ >=
  20) element fragment < 150 bp is `placed_me` → the row is `me_tentative`
  (kept only if a firm element junction shares its site — catches Alu 3' end +
  poly-A scraps BWA happened to place). An element block within 1 Mb (`kMeLocalDist`) of its
  anchor on the same chromosome is NOT an MEI (real partner of a local SV). A
  poly-A tail >= 10 enables a relaxed query (3 k-mers / 16 bp) on the bases
  before it. Side 3 (element inserted between two anchors, local or global
  break) needs both anchors at one site (same chr, <= 100 bp apart). `BreakPoint::setMobileElement()` writes `me_side`/`me_info`.
- **Events / transductions / pooling** — `SvabaRegionProcessor` right after
  `setLocal`: tentative rows resolved; element rows clustered by anchor
  (`kMeiSiteSlop` 60 bp) → `me_event = mei_<chr>_<pos>`; transduction rows
  (`setTransduction`, family `TD`) attached (a) partnered: distant-partner row,
  both ends MAPQ >= 30, sharing a site with an element row; (b) orphan: two
  distant-partner rows sharing a site (opposite strands, P+ - P- in [-10,60])
  and a source (within 5 kb, opposite strands), one with a poly-A insert >= 8,
  site ends MAPQ >= 30 and >= 1 source end MAPQ >= 30. Before scoring, per
  sample, `supporting_reads` are unioned across an event's rows
  (`poolSupportInto` / `setPooledSupport`) — an insertion is one allele.
  Discordant clusters are combined BEFORE this block (moved up from after the
  blacklist) because three "SV through a repeat copy" vetoes run here: (1)
  local-reference test (>= 80% of the element segment's 25-mers within +-3 kb
  of the anchor); (2) element-side discordant mates mean MAPQ >= 30
  (`kMeDiscMapq`; HG008 real <= 16, MEI-sim SVA 25, sim SVs-into-L1 7/23/37 --
  thin margin, only the clearest case is caught); (3) partnered TD needs the
  source end within 15 kb downstream of a reference L1 3' end
  (`l1_3prime_upstream`, same scan as tovcf's `partnered_td_length`); a
  confidently placed distant row at an element site that FAILS it marks the
  event as an ordinary SV and dissolves it, unless a row has poly-A >= 10
  (HG008 chr4:134389657 has a junk MAPQ>=30 distant row + an 81 bp poly-A).
  Found via the 10.9k-SV sim (no MEIs): 25 somatic "MEI" events, 29 on truth
  SVs; most are one junction + a short young-L1 fragment, no poly-A --
  inherently ambiguous (a 3'-junction-without-poly-A rule would kill
  twin-primed real MEIs: 3/8 HG008 truth). Benchmark scorers must collapse
  rows by `me_event` (~/scripts/svaba_history/score_history.py `mei_call`).
- **Single-breakend rows** — a single-alignment contig (anchor MAPQ >= 20, >= 40
  bp) whose soft clip (>= 20 bp) passes `element_hit` gets a BreakPoint from
  the new ctor `BreakPoint(sc, anchor, element_on_right, clip_len, alc)`: the
  element side is virtual (copy of the anchor's position, opposite strand,
  MAPQ 0), so the bps row has pos1 == pos2; `me_single`; scored like any
  element junction. MEI sim: 1 (recovers a DSCRD-only SVA); main suite: 0.
- **Scoring** — `score_mei()` for me_side 1/2 (non-DSCRD/INDEL): every
  alignment gate on the anchor (`meAnchor()`) only; DUPREADS / TOOSHORT /
  WEAKCONTIG kept. `checkBlacklist` and the walker local blacklist skip the
  element side.
- **bps v8** — cols 59-60 `me_info` (`FAMILY/NAME/CSTART-CEND/STRAND/POLYA/SIDE`,
  '/'-delimited so the parser's colon test still works) and `me_event`; parse
  recovers `me_side` from the last field so refilter re-scores identically.
- **VCF** — `build_mei_record` in `vcf.cpp` (symbolic mode only; `--always-bnd`
  keeps BNDs): one `<INS:ME:LINE1|ALU|SVA>` (`<INS:ME>` for TD-only) per
  me_event; best row (PASS, maxlod) supplies FILTER/QUAL/LODs/genotypes;
  POS = the `+` anchor (insert follows it; TSD = ref[P-..P+]) else P- - 1;
  polarity from the poly-A (3') junction (5' ends can be inverted);
  SVLEN = consensus length - 5'-most consensus base + 1 + transduced + poly-A
  (a lower bound when the 5' junction is missing, except Alu -> full length;
  a partnered transduction's length is measured from the source L1's 3' end
  found by scanning +-15 kb of reference with the index,
  `partnered_td_length`). MEI sim: SVLEN within truvari's 70% for 59/64; the
  rest are one-sided L1/SVA or 5'-inverted L1s (true 5' end not observable).
- **DUPREADS fix (general)** — `splitCoverage` counts distinct *unclipped 5'*
  starts; with `Position()` every left-clipped read at a one-sided junction
  shared one start.
- **Test** — `test/run_mei_test.sh` (separate from run_tests: needs the full
  hg38 BWA index): `simulate_mei.py` (eleven 2 Mb windows, 67 insertions incl.
  twin-primed L1s, transductions from the chr22 hot L1 and from a germline
  non-reference L1; reads aligned to the FULL genome so element reads
  multimap), svaba `-k`, `check_mei.py` (bps + `--vcf`; exit 1 below 85%
  recall / 80% classified, or on any germline-called-somatic / FP).
  Baseline 12/56 somatic → 52/56; 0 FP; VCF family 64/64, polarity 55/55.
  Known misses: two one-junction L1s with 4 reads (maxlod ~7, under
  --sv-maxlod 8; the other junction never assembled), a WEAKCONTIG orphan TD.

## Library-artifact QC + chimera-aware SV scoring (2.6.0, Nov 2026, uncommitted)

Damaged / fragmented input DNA (FFPE-like) gives a library where several % of
reads are random chimeras (unrelated fragments joined at 1-9 bp of homology,
partners genome-wide, nearby partners mostly foldback). Every base is then
covered by chimeric reads and svaba assembled + called ~27,000 false somatic
SVs in the osteo 7-BAM run (two T0 tumor BAMs at 2.5% / 3.2%; clean BAMs
0.04-0.12%).

- **Detect** (`LearnBamParams.cpp`): `BamReadGroup::addQC` tallies up to
  `QC_READS_PER_RG` (50k) primary MAPQ>=30 reads per RG, at most
  `QC_READS_PER_WINDOW` (5k) per sampling window (`consumeReads`; the RG is
  "satisfied" only when both the isize sample and the QC tally are full).
  Counters `qc_*` on `BamReadGroup`; per-BAM `chimeric_frac` /
  `high_chimeric` (>= `HIGH_CHIMERIC_FRAC` 0.02) via `LearnBamParams::summarizeQC`.
- **Report**: per-RG `QC` log lines + WARNING, `${ID}.bamqc.tsv`
  (`writeBamQC`, called from `run_svaba.cpp`), 8 extra `--bam-params` columns
  (old caches load as unflagged).
- **Act** (`BreakPoint::scoreBreakpoint`): for non-INDEL BPs, a flagged
  sample's `modelSelection` error rate is `max(repeat-context rate,
  chimeric_frac)`. Only per-sample LO / maxlod change; `somlod`, indels and
  unflagged BAMs are untouched. `--no-artifact-adjust` (code 1412) turns the
  scoring part off. `refilter` has no `bamStats`, so no floor there.
- **Measured** on 5.8 Mb of osteo7 test regions: PASS SVs (maxlod>=8) 465 ->
  159, somatic 128 -> 27; the lost non-somatic rows were all T0-tumor-only
  (or +1 stray read); the known-real T1/T2 event is unchanged. Off == before.
  `test/run_tests.sh` passes (88 PASS, 1 WARN).
- **Residual (open)**: the 26 surviving false calls have 26-54 credited
  Natera reads vs 1-23 raw clipped pairs at the junction; their junction
  k-mers are Alu / poly-A, i.e. repeat reads from elsewhere are credited
  (r2c beats native by a small margin). The floor does not address that.
  Also open: 98% of the false intrachromosomal calls span <= 25 kb (assembly
  window) although the raw chimeras' partners are genome-wide.

**Second lever (2026-11-25): strict crediting per read by source BAM.**
`splitCoverage` builds `strict_samples` (flagged tumors; flagged normals only
if no tumor in the run) and, for SV contigs only, never credits a
supplementary record from those samples. Ablation in
`/mnt/wgs/svaba_history/_exp/somatic_excess/runs/abl_<mask>` (bits 1=primary
only, 2=90% aligned, 4=15 bp anchor, 8=20-pt margin; compare with
`strict_cmp.py`): every mask gives somatic 27 -> 1; primary-only alone keeps
germline 47/48 and flagged-tumor germline ALT x0.78 (median t001 14 -> 11,
t002 49 -> 40); all four together x0.45-0.5 (medians 1 and 6); the margin is
the costly one. So only bit 1 shipped.

**Whole-genome results (2026-11-26/27, 2.6.0 worker image, cloud scatter).**
- osteo7 (7 BAMs): somatic SVs 31,852 -> 554; SVs with >=2 alt reads in >=2
  normals 14,686 -> 13,351 (most of the lost ones are PASS but under maxlod 8).
- On/off experiment, `/mnt/wgs/svaba_history/2026-11_263/scatter_simchim`
  (sim tumor + Personalis tumor + Natera tumor, three normals; `simchim_on` vs
  `simchim_off` = `--no-artifact-adjust`; scores in `../runs/simchim_{on,off}`):
  somatic SVs supported only by the two flagged tumors 33,618 -> 306; sim-only
  somatic SVs 5,475 -> 5,500; sim recall 90.5% both ways.
- Open: sim recall is 92.9% when the sim pair is run alone and 90.5% in this
  6-BAM run (351 truth events lost, 90 gained; same on and off). Lost ones
  include true somatic indels with 0 alt in all normals but one stray alt/KC
  read across three normals, and at least one PASS indel with somlod 3.25 and
  somatic=0 (chr8:114047422). Not yet investigated.
- Clean data unchanged: HG008 (F1 0.776) and simwgs (92.9% / 98.9%) scatter
  scores equal 2026-11_mei3 exactly (`2026-11_263/runs/{hg008,simwgs}`).
- 2 of 128 shards aborted with `Fatal glibc error: malloc assertion failure in
  __malloc_arena_thread_freeres` (jemalloc LD_PRELOAD on the worker image);
  rerun with `--resume` succeeded.
- Truth-set work in progress: Manta 1.6 + Strelka 2.9.10 per tumor/normal pair
  on VMs `truth-{pers,natera,ucla-t1,ucla-t2}` (self-deleting), output
  `gs://osteosarc-genomics/svaba/osteo7_truth_20261126/`; gnomAD-SV v4.1 in
  `/mnt/wgs/svaba_history/_exp/truth/db`.
- **Truth set, first version (2026-11-27):** `~/scripts/svaba_history/osteo7_truth.py`
  -> `/mnt/wgs/svaba_history/_exp/truth/set/osteo7_truth.tsv` (355,201 candidate
  SVs, tier column; tier rules in the script docstring; Manta/Strelka VCFs in
  `_exp/truth/calls/<pair>/`). Counts in the pass file, 2.5.0 baseline -> 2.6.0 QC:
  GERM_HIGH 7,179 -> 6,757 (the 422 lost are all gnomAD sites with median 2 normal
  alt reads), GERM_MED 11,412 -> 10,222, SOM_HIGH 249 -> 219, SOM_MED 262 -> 113,
  SOM_LOW 1,836 -> 30, flagged-libraries-only 59,931 -> 712. Manta itself calls
  356k PASS somatic BNDs on the Personalis pair, and the Personalis + Natera
  tumors share ~50k junctions seen nowhere else, so the two flagged libraries
  are not independent evidence. 5,188 GERM_HIGH sites are Manta + gnomAD only
  (2,651 DEL, 1,738 INS; svaba has no PASS row) -- not examined. Strelka indels
  not used yet.
- **Manta 1.6 on the two truth benchmarks (2026-11-27)**, same scorers
  (`~/scripts/svaba_history/score_manta_bench.sh`, output
  `/mnt/wgs/svaba_history/_exp/manta_bench/`, VCFs also in
  `gs://osteosarc-genomics/svaba/manta_bench_20261127/`; launcher
  `~/scripts/osteo7_truth/launch_manta_bench.sh`, ~10 min on n2-standard-48).
  simwgs, events >= 50 bp (4,917): Manta recall 94.0% / precision 99.9% (4 FP),
  svaba 2.6.3 93.2% / 99.7% (15 FP); found by both 4,514, svaba only 71, Manta
  only 107, neither 225. Manta reports nothing < 50 bp (6,000 truth events,
  svaba 92.7%). HG008 truvari: Manta TP 157 / FP 79 / FN 53, F1 0.745; svaba
  TP 156 / FP 56 / FN 54, F1 0.776. On osteo7 germline SVs Manta looks better
  (76% of its calls at gnomAD sites vs 28% for svaba; the GERM_MED tier is
  therefore doubtful).
- **Autopsy of the 107 simwgs events Manta finds and svaba misses (2026-11-28;
  `_exp/manta_bench/mo/{autopsy.tsv,rows.tsv}`), none fixed yet:**
  (1) 34 tandem DUPs of 316-771 bp (17 PASS somatic with 3-4 reads, maxlod < 8;
  17 no row). DUP recall 300-700 bp: svaba 61-74%, Manta 85-90%. Cause: the
  "RF overlap" filter in `readBam` (`|isize| < max(200, 2*readlen)`) drops the
  everted pairs of a small tandem dup; at 4 sites checked, all 6-20 everted
  tumor reads had |isize| < 300 (0 in the normal). (2) 60 assembled, somatic,
  then vetoed: WEAKCONTIG 26, LOWMAPQ 15, BLACKLIST 9, LOWMATCHLEN 3,
  LOWMAPQDISC 3, COMPETEDISC 2, LOWSPANDSCRD 1, LOWAS 1. (3) 7 DELs of
  146-462 bp, PASS, somlod 1.0-5.4 but somatic=0: one or two normal discordant
  reads (DR, no split) and `ratio = t.alt/n.alt < MIN_SOMATIC_RATIO (15)` in
  `score_somatic` -> FAILED. (4) 3 insertional translocations: two labelled as
  MEI events (`TD/...`, `L1/L1HS/...`; the scorer collapses an me_event to one
  INS so the junction no longer matches), one where dedup kept the reciprocal
  row with one normal read (somatic=0, maxlod 27.3) over the somatic row (26.2).
- **2.6.5 tandem-dup fix + 2.7.0 (2026-11-28, uncommitted; images
  `svaba-2-6-5`, `svaba-2-7-0-r2`; runs in `/mnt/wgs/svaba_history/2026-11_265`
  and `2026-11_270`).** RF-overlap filter now tests read overlap
  (`rfPairGap`, `RF_OVERLAP_MIN_GAP` 10) instead of |isize| < 300. simwgs:
  recall >= 50 bp 93.2 -> 93.9%, DUP 300-500 bp 73.6 -> 90.1%, 500-700 bp
  61.0 -> 91.5%, +35 / -1 truth events, 0 new FP; HG008 unchanged (156/56/54);
  6-BAM simchim run: somatic SVs seen only in the two damaged tumors 302 -> 306
  (`~/scripts/svaba_history/simchim_cmp.py`). 2.7.0: r2c index only from kept
  contigs (pass.somatic byte-identical to 2.6.5 on simwgs; 418 of 638,732 pass
  rows change counts), `--contigs-from` replay (final tables byte-identical,
  26.7 -> 21.0 CPU-h), and no `malloc_trim` under preloaded jemalloc (the
  `__malloc_arena_thread_freeres` abort; chrY shard failed 3/3 before, passed
  2/2 after). `test/golden.json` updated to the 2.7.0 output (suite: 88 PASS, 1 WARN).
  Do not edit `svaba_cloud.sh` while a scatter is running from it, and do not
  `pgrep -f`/`pkill -f` a pattern that also appears in the calling command line.
- **2.7.1 WEAKCONTIG / Rule E (2026-11-30, uncommitted; image `svaba-2-7-1`,
  runs in `/mnt/wgs/svaba_history/2026-11_271`, `chain.sh <dataset>`).** On the
  sim, 60 of 61 WEAKCONTIG vetoes of true events were Rule E alone (XS/AS;
  typical AS 318 / XS 296, MAPQ 20-30, 0 mismatches) and 59 of those had a
  discordant cluster. `score_assembly_dscrd` now passes a row whose confidence
  is >= 0.5 with the Rule E penalty added back (`contigConfWithoutXs`, from the
  bps columns; exact only when contig_conf > 0). New `local_competitor` rule in
  `SvabaRegionProcessor` (`fragmentsWithLocalCompetitor`, before secondaries
  are stripped) zeroes the confidence of a far-placed fragment that has a
  near-equal secondary within 1 Mb of another fragment. Refilter-only estimate
  (no local-competitor part; `_exp/rule_e`): sim +49 truth events, 0 new FP;
  HG008 +1 false call (chrX 4.6 Mb junction). Full scatter runs
  agree: sim +49 / -0 truth events, FP 129 -> 129, recall >= 50 bp 93.9 ->
  94.9%; HG008 156 TP / 58 FP / 54 FN (FP +2 records = that one junction);
  6-BAM simchim: damaged-tumour-only somatic SVs 306 -> 306, sim-only 5,118 ->
  5,194. `test/golden.json` updated to 2.7.1. `svaba refilter` on HG008 does
  not reproduce the run (FP 84 vs 56 with the same binary) -- compare
  refilter-old with refilter-new only. Scripts: `weakcontig_why.py`,
  `weak_interchrom.py`, `weak_frag_fasta.py` in `~/scripts/svaba_history`.
- **2.8.0 indel maxlod floor (2026-12-03, uncommitted; `/mnt/wgs/svaba_history/2026-12_280`,
  postprocess-only rerun of the 2.7.1 raw tables).** 94 of the 129 false sim
  call rows in 2.7.1 were indels, 84 of them carried only by the real blood
  reads mixed into the sim tumour (1-bp homopolymer deletions, maxlod 1-3).
  The repeat-aware error rate works; the `--lod` 1 cutoff was too low.
  `--indel-maxlod` (default 3, `kDefaultIndelMaxlod`) in postprocess / refilter
  / tovcf: sim false rows 129 -> 56, 3 true events lost; HG008 155/54/55. It
  holds ~63k passing indels (germline included) out of the sim pass file. Still
  open: six false indel rows with maxlod >= 8 within 63 bp of a true SV breakend
  (the junction is also written as an indel). `svaba postprocess` exits with
  "No BAMs found for ID" when no BAM with the id is present: to re-run it on a
  bps table alone, put a copy of the contigs BAM beside it.
- **Sim purity bug (fixed in the script 2026-12-03, BAMs not rebuilt).**
  `sim/mix_tumor_normal.sh` used one seed for both subsamples of the blood
  reads, so `tumor.30x.p0.8.bam` is ~24x simulated + ~11.5x real (35.5x, purity
  0.68). Keep using the existing BAMs for comparisons with earlier runs.
- **Strelka on the sim (2026-12-04):** `/mnt/wgs/svaba_history/_exp/strelka_bench`
  (run locally in docker, `score_strelka_bench.sh`).
- **BWA options + junction refinement (2026-12-15, uncommitted, under
  CHANGELOG [Unreleased]; no version bump).** The `--bw-*` setters were dropped
  in `ebfa450` (June 2025, by the author), so all 2.x aligned contigs with bwa
  defaults. Now wired in `SvabaThreadUnit.cpp`; defaults = bwa's (no output
  change, checked byte-identical on the homology sim); AS/XS divided by
  `--bw-ms` (`normContigScore`). Homology sim: `test/simulate_hom.py` (912
  planted DEL/DUP junctions in the 60 Mb test reference: exact homology,
  one-mismatch extension, 80-90% blocks, SNP near junction), scorer
  `test/score_hom.py`, sweep `test/run_hom_sweep.sh`, results
  `/mnt/wgs/svaba_history/_exp/homsim/sweep.tsv`. Mismatch penalty b is a pure
  threshold: imperfect homology is absorbed when the extension is longer than
  b, a SNP within ~b bp of the junction gets clipped into a false insertion;
  no setting fixes both. Gap open > 6 loses 31-150 bp insertions; bandwidth
  > 100 gives WEAKCONTIG on 31-300 bp indels. `BreakPoint::refineJunction`
  (min-mismatch junction placement; `homol` exact, new col 61 `homol_ne` /
  `INFO/HOMSEQNE` = old alignment overlap): planted junctions fully right
  47% -> 88%, over-extension 82% -> 0%. Left: SNP <= 4 bp from the junction
  stays an insertion (needs >= 6 matched bases to close a gap); ~25% of block
  junctions 40-100 bp off (not examined). 1.x scoring looked better on recall
  only while the score-per-base filters were off (match score 2); normalized,
  it is 95.4% vs 96.2% default. Not yet run on HG008 / the hg38 sim. bps is
  now 61 core columns: fixed-index sample columns in `~/scripts/svaba_history`
  (f[60], f[61]) shift by one for new runs.
- **Germline interchromosomal calls (open, 2026-11-30;
  `/mnt/wgs/svaba_history/_exp/germ_ic`, `germ_interchrom.py`).** osteo7 passes
  6,358 germline interchromosomal SV rows: 5,261 are MEI rows (2,504 events),
  1,097 are not. Of the 1,097 only 5% match a Manta germline call; 63% have no
  discordant read at all and 88% have >= 10 split reads with discordant < 20%
  of split. True long-range junctions on the sim (1,185 interchromosomal or
  > 100 kb): 0.4% fail that test (DR/SR median 0.88). The contigs are short
  (median 293 bp) and reach a median 117 bp into the "partner". Raw reads at
  150 sampled sites (blood): 19% have pairs bridging the two loci, 48% have
  reads clipped on both sides of one site (an insertion), 32% clipped on one
  side with no bridging pairs. So most are short foreign segments inserted at
  one site, not translocations. Candidate gate, not implemented: long-range
  junction with split >= 10 and discordant < 0.2 x split is not a
  translocation (relabel as insertion or veto). The sim normal is the osteo
  patient's blood and the sim tumor is 20% that blood, so the sim run cannot
  be used as an unrelated genome.
- Never `kill` the parent pid of a background job from a Claude shell: it is
  the session (this killed a session on 2026-11-26).


## Insert-size learning (robust SD) — false-somatic bug

`BamReadGroup::computeStats()` (`LearnBamParams.cpp`) learns the per-read-group
insert-size `isize_median` and `sd_isize`; the discordant cutoff is
`isize_median + sd_isize * sdDiscCutoff` (tumor `3.92`, normal
`sdDiscCutoffNormal 3.60`), computed per-sample in
`svabaBamWalker::getIsizeCutoff`. A read pair is tagged discordant
(`TagDiscordant`, and the FR-large-isize salvage in `readBam`) iff weird
orientation, interchromosomal, or `|isize| >= cutoff`.

**The bug (major, systematic).** `sd_isize` used to be a plain population SD
over the 98%-trimmed isize sample. A 2% top-trim does NOT tame a heavy tail —
when the midpoint sampling windows pick up discordant / SV-spanning /
mismapped pairs, the SD inflates. On a real normal we measured
`sd_isize ≈ 149,000` → discordant cutoff **≈ 535,000 bp**. That silently
blinded the normal to essentially **all** discordant reads (even a 172 kb
deletion pair fell under the cutoff): `rule_pass=0` → never tagged → never
clustered → `ncount=0` → the cluster looked **somatic** despite obvious
germline discordant reads in IGV / the normal BAM. Because it's a learning-time
property of the *normal*, **every discordant-supported SV in an affected run
was at risk of a false-somatic call**, and the normal's discordant reads were
also absent from `discordant.bam`.

**The fix.** `sd_isize` is now a robust scale estimate via **MAD** (median
absolute deviation × 1.4826), which ignores the tail entirely — the median
absolute deviation reflects the concordant spread regardless of outliers. On
the same data the cutoff dropped from ~535,000 → **531 bp**, the normal reads
tag `dd=1`, and the call goes germline. There is also a learn-time **WARNING**
(in `LearnBamParams::learnParams`'s per-RG log) if any RG's cutoff still
exceeds 50 kb, so a corrupted distribution surfaces loudly instead of silently
blinding the sample. **Learning-time fix → requires a fresh run** to take
effect (re-run affected cohorts).

Traced end-to-end with `SVABA_TRACE_READ` on QNAME
`LH00306:129:227V5CLT4:6:2114:32786:3689` (chr1:207.69M, 172 kb FR pair):
`RULE_CHECK … FRsalv_cutoff=531 rule_pass=1` →
`TAGDISCORDANT prefix=n001 … dd=1` → `DISC_COLLECT … INTO clustering`.

**Sibling discordant-intake bug — interchromosomal RF reads dropped.** The
"RF overlap" filter in `readBam` (just below the FR salvage) rejects RF-oriented
pairs with `|isize| < max(200, 2*readlen)` — meant to drop concordant pairs
whose reads overlap (a short fragment makes FR look RF with tiny isize). But an
**interchromosomal** pair reports `isize=0` by SAM convention (TLEN is 0 across
references), not because the reads overlap, so the filter silently dropped every
interchromosomal RF discordant read (translocation support) — `rule_pass=1` →
`REJECT RF overlap isize=0` → `SKIP not weird`. Fixed by adding a
`!s->Interchromosomal()` guard, so the overlap rule applies only within a
chromosome. (Orientation enum: `FR=0, FF=1, RF=2, RR=3, UD=4`.)

## Mate-region lookup pipeline

When svaba encounters discordant reads (insert size too large or wrong
orientation), it collects their mate loci and considers doing a secondary
"mate-region" assembly to catch the other breakend of an SV.

**Six gates** a mate candidate must pass (in order):

1. **Primary MAPQ** (`minMateMAPQ`, default -1 = no gate): the discordant
   read itself must have MAPQ ≥ this. Set to e.g. 10 to skip
   multi-mapped primaries.
2. **Chromosome ID** (`maxMateChrID`, default 23): mate must land on
   chr ≤ this ID (0-indexed: 0=chr1 .. 22=chrX, 23=chrY). Skips
   chrM/alt/decoy in human. Set to -1 (via `--non-human`) to disable
   entirely for non-human genomes.
3. **Blacklist**: mate locus checked against `sc.blacklist`.
4. **Min count** (`mateRegionMinCount`, default 2): merged region must
   have ≥ N supporting reads to survive the BamWalker filter.
5. **Somatic mateLookupMin** (default 3, `MATE_LOOKUP_MIN`): in
   `SvabaRegionProcessor`, only look up regions with ≥ this many
   somatic-only reads.
6. **Max regions** (6): cap at 6 mate regions per assembly window.

All constants live in `SvabaOptions.h` as `inline constexpr` with
runtime overrides in the `SvabaOptions` class:

```
--min-mate-mapq N     (default -1, no gate)
--max-mate-chr  N     (default 23, through chrY; set -1 for no limit)
--mate-min-count N    (default 2)
--non-human           (sets maxMateChrID = -1, removes human assumptions)
```

Code: `SvabaBamWalker.cpp::calculateMateRegions()`.

## Recurrent 5′ soft-clip tag detection + auto-trim (v2.4.0)

**Problem.** An untrimmed 5′ molecular tag (UMI / inline barcode / adapter /
library "diversity spacer") mismatches the reference at the read's 5′ end on
~every read. In IGV it shows as a short (~4–5 bp) soft-clip on the **left for
forward reads, right for reverse** (= the read's 5′ end; reverse reads are
RC-stored). It's mostly benign for split-read scoring (a <10 bp 5′ clip is below
`MIN_SPLIT_ANCHOR_CLIP`), but it **wrecks overlap assembly**: the tag sits at the
leading edge of each read's overlap with its neighbour, so every overlap carries
a mismatch at its boundary → the string graph fragments **genome-wide**. A fixed
tag is the worst case — at WGS depth the `[tag|genomic@locus]` k-mer recurs
across the covering reads, so BFC sees it as *solid* and won't trim it. Measured:
133→94 calls on a 2 Mb region with a synthetic 5 bp `ACGTA` tag.

**Detect (free, during insert-size learning).** `BamReadGroup::addRead`
(`LearnBamParams.cpp`) accumulates a strand-aware 5′-soft-clip-length histogram
(`clip5_hist`; leading clip for fwd, trailing for rev) plus the forward-read
clipped bases (`clip5_seq`). `BamReadGroup::detectTag()` takes the modal length
`L`, computes `frac` over reads at `L±1`, and flags a tag when `frac ≥ 0.20`
(min 200 reads). It classifies *fixed* (one clipped seq dominates → adapter/
spacer; reports it) vs *variable* (→ likely UMI). Sets `tag_trim_5p` / `tag_frac`
/ `tag_seq`. A clean BAM's 5′ clips are sparse + length-spread → no spike → never
flags (regression-verified: byte-identical output).

**Warn + record + propagate.** `learnParams` prints a per-RG `WARNING` (length,
%, fixed-seq-or-UMI, "trim upstream" hint). `tag_trim_5p` is written to the
`.learn.tsv.gz` (extra cols) and the `--bam-params` cache (extra col; old caches
without it parse fine), so scatter-gather shards reuse it with no re-detection.
`run_svaba.cpp` sets the effective `SvabaSharedConfig::tag_trim_5p` =
`max over all RGs` unless overridden.

**Act (auto, assembly-only).** `readBam` calls `svabaRead::TrimTag5p(sc.tag_trim_5p)`
right after `QualityTrimRead`. It trims `min(5′-softclip, L)` bases off the read's
5′ end of the **corrected sequence** (leading for fwd, trailing for rev). Self-
targeting (only clipped/non-genomic bases up to `L`; a long split-read clip keeps
everything past `L`, since the tag is always the first `L`) and **assembly-only**:
the original BAM record/CIGAR is untouched, so r2c / native-realign / scoring /
coordinates / output are unaffected — only the corrected seq fed to BFC+fermi is
trimmed. Verified: auto-trim recovers the broken assembly exactly (94→133).

**Flags.** Default AUTO (`opts.tagTrimOverride = -1` → use detected). `--tag-trim N`
forces N bp; `--no-tag-trim` sets 0 (detection + warning still run, action off).
Option codes 1410/1411.

**Jump points.** `LearnBamParams.cpp::BamReadGroup::{addRead,detectTag}` (detect)
+ the warning loop in `learnParams`; `dumpLearnData`/`writeBamParams`/
`loadBamParams` (persist); `run_svaba.cpp` (effective `sc.tag_trim_5p`);
`svabaRead::TrimTag5p` + the `readBam` call (act). `SVABA_DEBUG_SUBSAMPLE=1`
is a *different* probe (max-cov demotion), not this.

## Compile-time read & contig tracing

Two zero-cost compile-time trace systems for debugging why a specific
read was or wasn't credited / a contig was or wasn't called:

**`SVABA_TRACE_READ`** — traces a single read (by QNAME) through the
entire pipeline: BamWalker intake → BFC correction → r2c alignment →
native realignment → splitCoverage scoring → output tagging.

```bash
cmake .. -DCMAKE_CXX_FLAGS='-DSVABA_TRACE_READ="\"LH00306:129:227V5CLT4:6:1204:38807:7191\""'
```

Trace points span 4 files now (the discordant path was added while chasing
the false-somatic insert-size bug above):
- `SvabaBamWalker.cpp`: initial read filter decisions; `RULE_CHECK` (with the
  FR-isize-salvage diagnostics — `orient`, `PairMapped`, `FRsalv_fullisize`,
  `FRsalv_cutoff` — this is what exposed the 535 kb cutoff); `TAGDISCORDANT`
  (the `dd` decision with RG / cutoff / isize / orient / blacklist-self /
  blacklist-mate); `DROPPED by region read-limit bail` (when `read_buffer` is
  cleared on hitting `weird_read_limit`).
- `SvabaRegionProcessor.cpp`: BFC correction result, r2c alignment per-contig,
  native realignment reuse/done/miss, bi:Z tagging; `DISC_COLLECT` (whether a
  read with `dd>0` enters clustering).
- `DiscordantCluster.cpp`: `CLUSTER_ADD` (read added to a cluster, counted as
  tumor/normal, running tcount/ncount). (`#include "SvabaDebug.h"` added here.)
- `BreakPoint.cpp`: splitCoverage entry, TP8 r2c-vs-native comparison, TP9
  del/ins near break, TP10 span check, TP11 del covers, CREDITED/NOT CREDITED;
  `TP-DISC combine` (a cluster's final `dc.tcount`/`dc.ncount`/`svtype` on the
  BP — contig-keyed, so use `SVABA_TRACE_CONTIG`).

The discordant chain reads: `SEEN → RULE_CHECK → TAGDISCORDANT (dd=?) →
DISC_COLLECT → CLUSTER_ADD`, with `SKIP …` / `BLACKLIST_SELF` / `ADDED via NM
salvage` / `DROPPED by region read-limit bail` marking where a read is lost.

**`SVABA_TRACE_CONTIG`** — traces a single contig through assembly,
alignment, and scoring:

```bash
cmake .. -DCMAKE_CXX_FLAGS='-DSVABA_TRACE_CONTIG="\"c_fermi_chr2_215869501_215894501_13C\""'
```

Both can be combined. Both are `#ifdef`-guarded so they compile to
nothing when not defined. See `src/svaba/SvabaDebug.h` for the macro
definitions and `README.dev.md` for full recipes.

## Useful jump points

- Somatic LOD calc: `src/svaba/SvabaModels.cpp:86`
- Per-sample LO: `src/svaba/BreakPoint.cpp:2002`
- Somatic LOD entry: `src/svaba/BreakPoint.cpp:1341`
- INDEL somatic gate: `src/svaba/BreakPoint.cpp:1434`
- Input-BAM vs reference header check: `src/svaba/SvabaUtils.cpp::`
  `checkHeaderCompatibility` (every `-t`/`-n` BAM: names + lengths in order;
  extra trailing contigs OK only if the BAM index shows 0 reads on them, e.g.
  oncoanalyser's `phix`). Called once in `run_svaba.cpp` after the bwa index loads.
- Region-queue blacklist prune: `src/svaba/run_svaba.cpp` (right after
  `loader.countJobs(regionsToRun)`)
- Per-read blacklist filter (now counts blacklist reads for depth):
  `src/svaba/SvabaBamWalker.cpp::readBam` (the blacklist `continue` after the
  dup/qcfail/hardclip hard-drop)
- Adapter filter (3′-clip fix): `src/svaba/SvabaBamWalker.cpp::hasAdapter` +
  `threePrimeSoftClip` (5′-clip = split signal, never adapter)
- Somatic-safety kmer net: `svabaBamWalker::stashExcluded` / `excluded_reads`
  (the shadow pool) → the kmer-scan loop before `scoreBreakpoint()` in
  `SvabaRegionProcessor.cpp` (`seqHasKmerFuzzy`/`revcompStr`) →
  `SampleInfo::kmer_alt` → folded into n.alt in `BreakPoint::score_somatic`.
  Emitted as the trailing `KC` genotype subfield.
- Sequence annotation (`--annotation` BED → `repeat_anno`/`poly_a`):
  load in `run_svaba.cpp` (zlib, after blacklist) into `sc.annotation`
  (`AnnoRegion` in `SvabaSharedConfig.h`); per-BP overlap in
  `BreakPoint::setSequenceAnnotations` (called from `scoreBreakpoint`);
  emitted cols 55/56 + `INFO/REPEAT_ANNO`,`INFO/POLYA` in `vcf.cpp`.
- Insert-size learning / robust SD (MAD): `src/svaba/LearnBamParams.cpp::`
  `BamReadGroup::computeStats` (cutoff = median + sd*sdDiscCutoff)
- Discordant tag decision: `src/svaba/SvabaBamWalker.cpp::TagDiscordant` +
  the FR-large-isize salvage in `readBam`; per-RG cutoff in `getIsizeCutoff`
- Coverage→DP on a BP (populated-ends average): `src/svaba/BreakPoint.cpp::addCovs`
- Distant-read recovery: `SvabaRegionProcessor.cpp::computeDistantRegions` +
  the fetch block between contig-align and the r2c loop
- Discordant cluster id / DC:Z / ASDIS svtype: `DiscordantCluster.cpp` (ID,
  labelReads, valid) + `BreakPoint.cpp::CombineWithDiscordantClusterMap`
- `svaba extract-pairs --cluster` (DC-tag mode): `SvabaExtractPairs.cpp::`
  `collectQnamesByCluster` + the cluster branch in `runExtractPairs`
- r2c SQLite writer: `src/svaba/AlignedContig.cpp::writeToR2cDb` +
  `src/svaba/R2CDatabase.cpp` (old `printToR2CTsv`/`r2cTsvHeader` TSV
  emitter is gone)
- Postprocess driver: `src/svaba/SvabaPostprocess.cpp::runPostprocess`
- Postprocess (legacy shell wrapper): `scripts/svaba_postprocess.sh`
- `svaba tovcf` driver: `src/svaba/tovcf.cpp::runToVCF`
- VCF engine (parse + dedup + emit): `src/svaba/vcf.cpp` + `vcf.h`
- Symbolic SV classifier: `vcf.cpp::classify_symbolic_kind`
- Single-file VCF writers: `vcf.cpp::writeSvsSingleFile` + `writeIndelsSingleFile`
- Blacklist combiner: `scripts/combine_blacklists.sh`
- Runtime-file schema: `src/svaba/SvabaUtils.cpp::svabaTimer::header`
- Options parsing: `src/svaba/SvabaOptions.cpp::SvabaOptions::parse`
- Somlod/maxlod analysis: the "Statistical model" + "somlod / maxlod
  investigation" sections of this file (the standalone HTML writeup is gone)
- Mate-region lookup: `src/svaba/SvabaBamWalker.cpp::calculateMateRegions`
- Mate-region constants: `src/svaba/SvabaOptions.h` (lines 113, 122-143)
- Read trace macro: `src/svaba/SvabaDebug.h`
- Read trace (BFC/r2c/native): `src/svaba/SvabaRegionProcessor.cpp`
- Read trace (splitCoverage): `src/svaba/BreakPoint.cpp`
- Debugging recipes: `README.dev.md` (in svaba_opt root)
