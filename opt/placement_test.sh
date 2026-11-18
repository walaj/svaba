#!/usr/bin/env bash
# placement_test.sh — does thread placement / NUMA policy change svaba speed?
#
# Configs (all chr17 tumor/normal, jemalloc):
#   base16        -p 16, no pinning, kernel NUMA balancing on (default)
#   pin16         taskset -c 0-15 (one hyperthread per physical core)
#   nonuma16      kernel.numa_balancing=0
#   pin_nonuma16  both of the above
#   split16       2 procs x -p 8, one per socket (taskset to that socket's
#                 physical cores), chr17 split at the 50%-of-work point;
#                 memory is local by first-touch (each proc loads its own index)
#   base32        -p 32, no pinning
#   split32       2 procs x -p 16, one per socket incl. its hyperthreads
# Each config runs $REPS times, round-robin so drift doesn't favor any config.
#
# CPU topology assumed (check lscpu): node0 = 0-7,16-23 ; node1 = 8-15,24-31 ;
# cpu i and i+16 are hyperthread siblings.
set -uo pipefail

SVABA_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
SVABA=${SVABA:-$SVABA_DIR/build-jemalloc/svaba}
REF=${REF:-$HOME/ref/Homo_sapiens_assembly38.fasta}
BLACKLIST=$SVABA_DIR/tracks/hg38.combined_blacklist.bed
TUMOR=/mnt/wgs/SG.wgs.UCLA.2025.01.tumor_cleaned.recal.bam
NORMAL=/mnt/wgs/blood.ss.cleaned.bam
REGION=${REGION:-chr17}
HALF1=${HALF1:-chr17:1-43684000}            # split balanced on per-region work (p16 runtime.txt)
HALF2=${HALF2:-chr17:43684001-83257441}
REPS=${REPS:-2}
CONFIGS=${CONFIGS:-"base16 pin16 nonuma16 pin_nonuma16 split16 base32 split32"}
OUT=${OUT:-/mnt/wgs/svaba_placement}

mkdir -p "$OUT"; cd "$OUT"
TSV=$OUT/placement.tsv
[[ -f $TSV ]] || printf "config\trep\twall_s\tcpu_s\tsum_max_rss_kb\tn_bps\tavg_cores_doubled\tlocal_mem_frac\n" > "$TSV"

ORIG_NB=$(cat /proc/sys/kernel/numa_balancing)
restore() { sudo -n sysctl -q kernel.numa_balancing="$ORIG_NB"; }
trap restore EXIT

echo "[$(date)] warming page cache"
for f in "$REF" "$REF.bwt" "$REF.sa" "$REF.pac"; do cat "$f" > /dev/null; done
samtools view -c -@8 "$TUMOR" "$REGION" > /dev/null
samtools view -c -@8 "$NORMAL" "$REGION" > /dev/null

# one svaba process: run_one <id> <threads> <region> [taskset cpus]
run_one() {
  local id=$1 p=$2 reg=$3 cpus=${4:-}
  local pre=(); [[ -n $cpus ]] && pre=(taskset -c "$cpus")
  /usr/bin/time -o "$id.time" -f "%e\t%U\t%S\t%M" \
    "${pre[@]}" env SVABA="$SVABA" \
      MALLOC_CONF="background_thread:true,narenas:$p,dirty_decay_ms:10000" \
    "$SVABA_DIR/svaba_jemalloc" run -t "$TUMOR" -n "$NORMAL" -G "$REF" \
      --blacklist "$BLACKLIST" -k "$reg" -p "$p" -a "$id" > "$id.stdout" 2>&1
}

# Background sampler: every 5 s, count physical cores running >1 svaba thread,
# and (once, at ~120 s) the fraction of each svaba proc's pages on the node its
# threads run on.
sampler() {
  local tag=$1 n=0 sum=0 loc="NA" t=0
  while sleep 5; do
    t=$((t+5))
    local pids; pids=$(pgrep -x svaba | xargs)
    [[ -z $pids ]] && continue
    local d; d=$(for p in $pids; do ps -L -o stat=,psr= -p "$p"; done |
      awk '$1 ~ /^R/ {c[$2%16]++} END {d=0; for (k in c) if (c[k]>1) d++; print d}')
    sum=$((sum+d)); n=$((n+1))
    if [[ $t -eq 120 ]]; then
      loc=$(for p in $pids; do
        node=$(ps -L -o psr= -p "$p" | awk '{n[(($1%16)<8)?0:1]++} END{print (n[0]>=n[1])?0:1}')
        awk -v want="N$node" '{for(i=1;i<=NF;i++) if($i ~ /^N[0-9]+=/){split($i,a,"="); tot+=a[2]; if(a[1]==want) loc+=a[2]}} END{printf "%.3f\n", loc/tot}' /proc/$p/numa_maps
      done | awk '{s+=$1; k++} END{printf "%.2f", s/k}')
    fi
    echo "$(awk -v s=$sum -v n=$n 'BEGIN{printf "%.2f", (n?s/n:0)}') $loc" > "$tag.sample"
  done
}

run_config() {
  local cfg=$1 rep=$2 id="${1}_r${2}"
  rm -f "$id"* 2>/dev/null
  local nb=1; [[ $cfg == *nonuma* ]] && nb=0
  sudo -n sysctl -q kernel.numa_balancing=$nb
  echo "[$(date)] $id (numa_balancing=$nb)"
  sampler "$id" & local sp=$!
  local t0; t0=$(date +%s.%N)
  case $cfg in
    base16)        run_one "$id" 16 "$REGION" ;;
    pin16|pin_nonuma16) run_one "$id" 16 "$REGION" 0-15 ;;
    nonuma16)      run_one "$id" 16 "$REGION" ;;
    base32)        run_one "$id" 32 "$REGION" ;;
    split16)       run_one "${id}_n0" 8  "$HALF1" 0-7 &       local a=$!
                   run_one "${id}_n1" 8  "$HALF2" 8-15 &      local b=$!; wait $a $b ;;
    split32)       run_one "${id}_n0" 16 "$HALF1" 0-7,16-23 & local a=$!
                   run_one "${id}_n1" 16 "$HALF2" 8-15,24-31 & local b=$!; wait $a $b ;;
  esac
  local t1; t1=$(date +%s.%N)
  kill "$sp" 2>/dev/null; wait "$sp" 2>/dev/null
  local wall cpu rss nbps samp
  wall=$(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.2f", b-a}')
  cpu=$(cat "$id"*.time | awk -F'\t' '{s+=$2+$3} END{printf "%.2f", s}')
  rss=$(cat "$id"*.time | awk -F'\t' '{s+=$4} END{print s}')
  nbps=$(for f in "$id"*.bps.txt.gz; do zcat "$f" | grep -vc '^#'; done | awk '{s+=$1} END{print s}')
  samp=$(cat "$id.sample" 2>/dev/null || echo "NA NA")
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$cfg" "$rep" "$wall" "$cpu" "$rss" "$nbps" ${samp} >> "$TSV"
  echo "[$(date)] $id wall=${wall}s cpu=${cpu}s rss=$((rss/1024))MB bps=$nbps doubled/local=$samp"
}

for rep in $(seq 1 "$REPS"); do
  for cfg in $CONFIGS; do run_config "$cfg" "$rep"; done
done
echo "[$(date)] done -> $TSV"
