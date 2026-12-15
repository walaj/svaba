#!/bin/bash
# Run svaba on the simulate_hom.py BAMs once per alignment-parameter set and
# score each run.   run_hom_sweep.sh DIR SETS.txt
#   DIR      holds sim/ tumor.bam normal.bam (see simulate_hom.py)
#   SETS.txt lines: NAME <svaba run args...>     (# comments allowed)
# Appends to DIR/sweep.tsv; a NAME already in it is skipped.
set -uo pipefail
D=$1; SETS=$2
SVABA=${SVABA:-$(cd "$(dirname "$0")/.." && pwd)/build-qc/svaba}
THREADS=${THREADS:-14}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$D/runs"
[[ -f $D/sweep.tsv ]] || HDR=--header
grep -v '^\s*#' "$SETS" | grep -v '^\s*$' | while read -r name args; do
  if [[ -f $D/sweep.tsv ]] && cut -f1 "$D/sweep.tsv" | grep -qx "$name"; then continue; fi
  r=$D/runs/$name; rm -rf "$r"; mkdir -p "$r"
  t0=$(date +%s)
  ( cd "$r" && "$SVABA" run -G "$D/sim/ref.fa" -a "$name" -t "$D/tumor.bam" -n "$D/normal.bam" -p "$THREADS" $args > run.log 2>&1 \
      && "$SVABA" postprocess -i "$name" -t 4 -m 1G > postprocess.log 2>&1 ) || { echo "FAILED $name" >&2; continue; }
  python3 "$HERE/score_hom.py" "$D/sim" "$r/$name.bps.sorted.dedup.txt.gz" "$name" --detail "$r/detail.tsv" ${HDR:-} >> "$D/sweep.tsv"
  HDR=
  rm -f "$r"/*.contigs.bam* "$r"/*.bps.sorted.txt.gz "$r"/*.bps.txt.gz
  echo "$name done in $(( $(date +%s) - t0 )) s" >&2
done
