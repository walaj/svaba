#!/usr/bin/env bash
#
# svaba_cloud.sh — scatter svaba across GCP VMs, one partition per VM.
#
# Takes the svaba run command you'd normally run locally and distributes
# it across N worker VMs, each handling a chromosome partition. The
# script manages -k (regions) and -a (analysis ID) per worker — you
# provide everything else exactly as you would on the command line.
#
# Workers boot from a pre-built image (--image) that has svaba, htslib,
# jemalloc, and the reference genome baked in. A shared read-only data
# disk provides the BAM files.
#
# Usage:
#   svaba_cloud.sh [cloud options] -- <svaba run args without -k and -a>
#
# Cloud options (before the --):
#   --id STR              analysis ID prefix (required)
#   --data-disk NAME      GCP persistent disk name for BAMs (required)
#   --bucket gs://...     GCS bucket for outputs (required)
#   --partitions N        number of VMs / partitions     (default: 6)
#   --machine TYPE        GCP machine type               (default: n2-highcpu-16)
#   --zone ZONE           GCP zone                       (default: us-central1-a)
#   --image NAME          GCP image for workers           (default: svaba-worker-image)
#   --mount-point DIR     where data disk mounts          (default: /mnt/data)
#   --boot-disk-size STR  boot disk size                  (default: 50GB)
#   --regions-file FILE   custom partition file (one comma-sep line per partition)
#   --chunk-mb M          fixed-size M-Mb shards across hg38 (1 shard/window;
#                         recreates a "1Mb-per-shard" scatter). Overrides --partitions.
#   --max-concurrent N    cap simultaneously-running VMs (default 0 = launch all at
#                         once). Rolling pool: the next shard starts as soon as a
#                         running one finishes. Use for big shard counts to respect
#                         vCPU quota and avoid overloading the BAM disk.
#   --spot                use Spot/preemptible VMs (~70% cheaper; can be killed —
#                         re-run with --resume to fill any shard that was preempted)
#   --contigs-from-gcs gs://...  each worker fetches this contigs.bam of an earlier
#                         run and runs --contigs-from on it (assembly skipped).
#                         "{part}" in the URL becomes the shard number, e.g.
#                         gs://b/run/ID_part{part}.contigs.bam for a scatter
#                         with the same shards
#   --bam-params-gcs gs://...  each worker fetches this insert-size cache and runs
#                         --bam-params (precompute once with: svaba run --learn-only
#                         --bam-params p.tsv ... ; gsutil cp p.tsv gs://...)
#   --max-hours H         hard lifetime cap per worker VM (default 12). GCP deletes
#                         the VM after H hours no matter what (hung svaba, failed
#                         upload, lost orchestrator), so nothing bills forever.
#   --resume              skip shards that already have a done-marker in the bucket
#                         (re-run after spot preemptions / failures / a killed
#                         orchestrator). Without it, old markers for this --id are
#                         cleared and every shard is launched.
#   --merge               gather after all workers finish: download every shard's
#                         outputs, concatenate, `svaba postprocess`, and `svaba
#                         tovcf` when the -G reference and first -t BAM exist here.
#                         With --resume and nothing left to run, this is a
#                         merge-only invocation.
#   --merge-mem-gb N      memory cap (GB) for the local postprocess / tovcf steps
#                         (default: 85% of this machine's RAM; 0 = no cap). A
#                         step that exceeds it is killed instead of thrashing
#                         the machine.
#   --svaba PATH          svaba binary for the local merge step (default: $SVABA,
#                         else `svaba` on PATH). Workers always use the image's.
#   --keep-vms            keep worker VMs running after their shard finishes or
#                         fails (default: each worker self-deletes the moment its
#                         done- or failed-marker is written, to stop billing
#                         immediately). --max-hours still applies.
#   --dry-run             print commands without executing
#   -h, --help            this message
#
# Everything after -- is passed verbatim to `svaba run` on each worker,
# with -k and -a injected by the script. Do NOT include -k or -a in
# your svaba args.
#
# Bucket layout: every file a shard writes goes to ${BUCKET}/${ID}_part<i>.*
# (bps, contigs.bam, runtime.txt, discordant.txt.gz, bamqc.tsv, learn tables,
# logs, and the per-thread --dump-reads files when enabled). Shard state lives in
# ${BUCKET}/.status/${ID}/part<i>.done | part<i>.failed; a failed shard also
# uploads ${ID}_part<i>.worker.log (the full VM startup log).
#
# Examples:
#   # 5-way scatter, n2-highcpu-16, merge at the end
#   svaba_cloud.sh \
#     --id my_run --data-disk svaba-data \
#     --bucket gs://my-bucket/svaba-run \
#     --partitions 5 --machine n2-highcpu-16 --merge \
#     -- \
#     svaba run \
#       -t /mnt/data/tumor.bam -n /mnt/data/normal.bam \
#       -G /home/user/ref/hg38.fa -p 14 \
#       --blacklist /home/user/tracks/blacklist.bed
#
#   # Dry run
#   svaba_cloud.sh --id test --data-disk d1 \
#     --bucket gs://b/r --dry-run \
#     -- svaba run -t /mnt/data/t.bam -G /ref/hg38.fa -p 8
#

set -euo pipefail

# ----------------------------------------------------------- defaults ---
MACHINE="n2-highcpu-16"
ZONE="us-central1-a"
PARTITIONS=6
MOUNT="/mnt/data"
BOOT_DISK_SIZE="50GB"
IMAGE="svaba-worker-image"
DO_MERGE=0
KEEP_VMS=0
DRY_RUN=0
REGIONS_FILE=""
SPOT=0              # --spot: use preemptible/Spot VMs (~70% cheaper, can be killed)
MAX_CONCURRENT=0    # --max-concurrent N: cap simultaneously-running workers (0=all at once)
CHUNK_MB=0          # --chunk-mb M: fixed-size M-Mb shards across hg38 (instead of chrom groups)
CONTIGS_FROM_GCS=""  # --contigs-from-gcs gs://...: each worker fetches this contigs.bam and runs --contigs-from
BAM_PARAMS_GCS=""   # --bam-params-gcs gs://...: each worker fetches this and runs --bam-params
MAX_HOURS=12        # --max-hours H: GCP deletes each worker after H hours, whatever its state
RESUME=0            # --resume: skip shards whose done-marker already exists
SVABA_BIN="${SVABA:-svaba}"   # --svaba PATH: binary for the local merge step

# Required
DATA_DISK=""
BUCKET=""
ID=""

# ---------------------------------------------------------------- help ---
print_usage() {
  sed -n '/^# svaba_cloud.sh/,/^$/p' "$0" | sed 's/^# \{0,1\}//'
}

# -------------------------------------------------------------- parse ---
# Everything before -- is cloud options; everything after is svaba args.
SVABA_ARGS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --id)             ID="$2";             shift 2 ;;
    --data-disk)      DATA_DISK="$2";      shift 2 ;;
    --bucket)         BUCKET="$2";         shift 2 ;;
    --partitions)     PARTITIONS="$2";     shift 2 ;;
    --machine)        MACHINE="$2";        shift 2 ;;
    --zone)           ZONE="$2";           shift 2 ;;
    --image)          IMAGE="$2";          shift 2 ;;
    --mount-point)    MOUNT="$2";          shift 2 ;;
    --boot-disk-size) BOOT_DISK_SIZE="$2"; shift 2 ;;
    --regions-file)   REGIONS_FILE="$2";   shift 2 ;;
    --spot)           SPOT=1;              shift ;;
    --max-concurrent) MAX_CONCURRENT="$2"; shift 2 ;;
    --chunk-mb)       CHUNK_MB="$2";       shift 2 ;;
    --bam-params-gcs) BAM_PARAMS_GCS="$2"; shift 2 ;;
    --contigs-from-gcs) CONTIGS_FROM_GCS="$2"; shift 2 ;;
    --max-hours)      MAX_HOURS="$2";      shift 2 ;;
    --merge-mem-gb)   MERGE_MEM_GB="$2";   shift 2 ;;
    --resume)         RESUME=1;            shift ;;
    --svaba)          SVABA_BIN="$2";      shift 2 ;;
    --merge)          DO_MERGE=1;          shift ;;
    --keep-vms)       KEEP_VMS=1;          shift ;;
    --dry-run)        DRY_RUN=1;           shift ;;
    -h|--help)        print_usage;         exit 0 ;;
    --)               shift; SVABA_ARGS=("$@"); break ;;
    -*)
      echo "svaba_cloud.sh: unknown option '$1'" >&2
      echo "run 'svaba_cloud.sh --help' for usage" >&2
      exit 2
      ;;
    *)
      # No -- separator; assume everything from here on is svaba args
      SVABA_ARGS=("$@"); break ;;
  esac
done

# ------------------------------------------------------- validate args ---
missing=()
[[ -z "$ID" ]]        && missing+=("--id")
[[ -z "$DATA_DISK" ]] && missing+=("--data-disk")
[[ -z "$BUCKET" ]]    && missing+=("--bucket")
[[ ${#SVABA_ARGS[@]} -eq 0 ]] && missing+=("svaba run args (after --)")

if [[ ${#missing[@]} -gt 0 ]]; then
  echo "svaba_cloud.sh: missing required: ${missing[*]}" >&2
  exit 2
fi

BUCKET=${BUCKET%/}
STATUS="${BUCKET}/.status/${ID}"     # part<i>.done / part<i>.failed markers
[[ "$MAX_HOURS" =~ ^[0-9]+$ && "$MAX_HOURS" -ge 1 ]] || {
  echo "svaba_cloud.sh: --max-hours must be a whole number of hours >= 1" >&2; exit 2; }

# Sanitize ID for GCP resource names
GCP_ID=$(echo "$ID" | tr '[:upper:]' '[:lower:]' | tr '_' '-' | sed 's/[^a-z0-9-]//g')
if [[ "$GCP_ID" != "$ID" ]]; then
  echo "note: sanitized ID for GCP names: '$ID' -> '$GCP_ID'"
fi

# Strip "svaba run" prefix if present (we add it back ourselves)
if [[ "${SVABA_ARGS[0]:-}" == "svaba" ]]; then
  SVABA_ARGS=("${SVABA_ARGS[@]:1}")
fi
if [[ "${SVABA_ARGS[0]:-}" == "run" ]]; then
  SVABA_ARGS=("${SVABA_ARGS[@]:1}")
fi

# Build the svaba args string for embedding in the startup script
SVABA_ARGS_STR=""
for arg in "${SVABA_ARGS[@]}"; do
  # Quote args that contain spaces
  if [[ "$arg" == *" "* ]]; then
    SVABA_ARGS_STR+="\"${arg}\" "
  else
    SVABA_ARGS_STR+="${arg} "
  fi
done

# Extract -p (threads), -G (reference) and the first -t (tumor BAM) from the
# svaba args for the merge step (postprocess threads; tovcf inputs).
THREADS=8; REF_FA=""; FIRST_BAM=""
for i in "${!SVABA_ARGS[@]}"; do
  case "${SVABA_ARGS[$i]}" in
    -p) THREADS="${SVABA_ARGS[$((i+1))]}" ;;
    -G|--reference-genome) REF_FA="${SVABA_ARGS[$((i+1))]}" ;;
    -t|--tumor-bam) [[ -z "$FIRST_BAM" ]] && FIRST_BAM="${SVABA_ARGS[$((i+1))]}" ;;
  esac
done

# ---------------------------------------- default hg38 6-way partition ---
default_regions() {
  local n=$1
  case $n in
    1) echo "chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX" ;;
    2)
      echo "chr1,chr2,chr3,chr4,chr5,chr6,chr7"
      echo "chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX" ;;
    3)
      echo "chr1,chr2,chr3"
      echo "chr4,chr5,chr6,chr7,chr8"
      echo "chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX" ;;
    4)
      echo "chr1,chr2"
      echo "chr3,chr4,chr5"
      echo "chr6,chr7,chr8,chr9,chr10"
      echo "chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX" ;;
    5)
      echo "chr1,chr2"
      echo "chr3,chr4,chr5"
      echo "chr6,chr7,chr8,chr9"
      echo "chr10,chr11,chr12,chr13,chr14"
      echo "chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX" ;;
    6)
      echo "chr1,chr2"
      echo "chr3,chr4,chr5"
      echo "chr6,chr7,chr8,chr9"
      echo "chr10,chr11,chr12,chr13"
      echo "chr14,chr15,chr16,chr17,chr18"
      echo "chr19,chr20,chr21,chr22,chrX" ;;
    *)
      for c in chr{1..22} chrX; do echo "$c"; done | head -n "$n" ;;
  esac
}

# --chunk-mb M : fixed-size M-Mb shards across the hg38 primary assembly (one
# shard per window). Recreates the "1Mb-per-shard" style scatter. Uses embedded
# GRCh38 chrom lengths so it works without a local .fai. For non-hg38, use
# --regions-file instead.
hg38_windows() {
  local w=$(( $1 * 1000000 ))
  local names=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 \
               chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY)
  local lens=(248956422 242193529 198295559 190214555 181538259 170805979 159345973 \
              145138636 138394717 133797422 135086622 133275309 114364328 107043718 \
              101991189 90338345 83257441 80373285 58617616 64444167 46709983 50818468 \
              156040895 57227415)
  local i s e
  for i in "${!names[@]}"; do
    s=0
    while [[ $s -lt ${lens[$i]} ]]; do
      e=$(( s + w )); [[ $e -gt ${lens[$i]} ]] && e=${lens[$i]}
      echo "${names[$i]}:$(( s + 1 ))-${e}"
      s=$e
    done
  done
}

declare -a REGIONS
if [[ -n "$REGIONS_FILE" ]]; then
  while IFS= read -r line; do REGIONS+=("$line"); done < "$REGIONS_FILE"
  PARTITIONS=${#REGIONS[@]}
elif [[ "$CHUNK_MB" -gt 0 ]]; then
  while IFS= read -r line; do REGIONS+=("$line"); done < <(hg38_windows "$CHUNK_MB")
  PARTITIONS=${#REGIONS[@]}
  echo "svaba_cloud.sh: --chunk-mb ${CHUNK_MB} -> ${PARTITIONS} fixed-size shards"
else
  while IFS= read -r line; do REGIONS+=("$line"); done < <(default_regions "$PARTITIONS")
fi

if [[ ${#REGIONS[@]} -ne $PARTITIONS ]]; then
  echo "svaba_cloud.sh: got ${#REGIONS[@]} region lines but expected $PARTITIONS" >&2
  exit 2
fi

# ----------------------------------------------------------- run/exec ---
run_cmd() {
  if [[ $DRY_RUN -eq 1 ]]; then
    echo "[dry-run] $*"
  else
    "$@"
  fi
}

# ================================================================
# STEP 1: Create worker VMs
# ================================================================
echo "============================================================"
echo "svaba_cloud.sh: $PARTITIONS shards"
echo "  machine=$MACHINE zone=$ZONE image=$IMAGE max_hours=$MAX_HOURS spot=$SPOT"
echo "  data_disk=$DATA_DISK bucket=$BUCKET id=$ID"
echo "  svaba args: ${SVABA_ARGS_STR}"
echo "============================================================"

SCRIPT_TMPDIR=$(mktemp -d)
trap 'rm -rf "$SCRIPT_TMPDIR"' EXIT

# --- lifetime cap + spot + bam-params plumbing ---
# --max-run-duration is enforced by GCP itself, so it holds even if the worker's
# own script hangs or this orchestrator dies. DELETE (not STOP) so no disk lingers.
LIFE_ARGS=(--max-run-duration="${MAX_HOURS}h" --instance-termination-action=DELETE)
[[ $SPOT -eq 1 ]] && LIFE_ARGS+=(--provisioning-model=SPOT --no-restart-on-failure)
BP_FETCH=""; BP_ARG=""
if [[ -n "$BAM_PARAMS_GCS" ]]; then
  BP_FETCH="echo 'fetching bam-params'; gsutil cp ${BAM_PARAMS_GCS} /tmp/bam_params.tsv"
  BP_ARG="--bam-params /tmp/bam_params.tsv"
fi

vm_name() { echo "svaba-${GCP_ID}-worker-${1}"; }

# create one worker VM for partition $1
create_worker() {
  local i=$1
  local vm; vm=$(vm_name "$i")
  local SCRIPT_FILE="${SCRIPT_TMPDIR}/startup_${i}.sh"
  local CF_FETCH="" CF_ARG=""
  if [[ -n "$CONTIGS_FROM_GCS" ]]; then
    CF_FETCH="echo 'fetching contigs'; gsutil cp ${CONTIGS_FROM_GCS//\{part\}/$i} /tmp/contigs_from.bam"
    CF_ARG="--contigs-from /tmp/contigs_from.bam"
  fi
  # by default each worker deletes itself once its shard is done OR has failed,
  # so it stops billing immediately (no waiting for slow siblings, and it works
  # even if this orchestrator isn't running). --keep-vms opts out (for debugging;
  # the --max-hours cap still deletes it eventually).
  local SELF_DELETE="echo 'keep-vms: leaving VM up'"
  if [[ $KEEP_VMS -eq 0 ]]; then
    SELF_DELETE="gcloud compute instances delete \$(hostname) --zone=${ZONE} --quiet || shutdown -h now"
  fi
  cat > "$SCRIPT_FILE" <<STARTUP_EOF
#!/bin/bash
exec > /var/log/svaba_startup.log 2>&1
set -euxo pipefail
PART_ID="${ID}_part${i}"
# Whatever happens (svaba crash, OOM kill of svaba, mount failure, upload
# failure), leave a marker + the full log in the bucket and release the VM.
finish() {
  rc=\$?
  set +e
  if [ \$rc -eq 0 ]; then
    echo "=== worker ${i} complete at \$(date) ==="
  else
    echo "=== worker ${i} FAILED rc=\$rc at \$(date) ==="
    dmesg | grep -iE 'out of memory|oom-kill|killed process' | tail -5
    free -g; df -h /mnt/output
    gsutil -q cp /var/log/svaba_startup.log ${BUCKET}/\${PART_ID}.worker.log
    echo "FAILED rc=\$rc \$(date -u +%FT%TZ)" | gsutil -q cp - ${STATUS}/part${i}.failed
  fi
  ${SELF_DELETE}
}
trap finish EXIT
# Heartbeat for the status page (svaba_cloud_status.py): once a minute write
# "<shard> <windows done> <windows total> <time>" to the status dir.
(
  set +ex
  while sleep 60; do
    tot=\$(grep -m1 -o 'running on [0-9,]* chunks' /mnt/output/\${PART_ID}.startup.log 2>/dev/null | tr -dc 0-9)
    [ -n "\$tot" ] || continue
    n=\$(( \$(wc -l < /mnt/output/\${PART_ID}.runtime.txt 2>/dev/null || echo 1) - 1 ))
    echo "${i} \$n \$tot \$(date -u +%FT%TZ)" | gsutil -q cp - ${STATUS}/part${i}.progress
  done
) >/dev/null 2>&1 &
echo "=== svaba worker ${i} starting at \$(date) ==="
mkdir -p ${MOUNT} /mnt/output
# Mount the data disk by its STABLE device-name (svaba-data, set in --disk), not
# /dev/sdb: the kernel name varies (sdb/sdc/nvme...) and the filesystem may be on
# a partition. GCP exposes /dev/disk/by-id/google-<device-name>[-part1].
echo "waiting for + mounting data disk (device-name svaba-data)..."
DEVBASE=/dev/disk/by-id/google-svaba-data
mok=0
for a in \$(seq 1 60); do
  for d in "\${DEVBASE}-part1" "\$DEVBASE"; do
    [ -b "\$d" ] || continue
    if mount -o ro "\$d" ${MOUNT} 2>/dev/null || mount -o ro,noload "\$d" ${MOUNT} 2>/dev/null; then mok=1; break; fi
  done
  [ \$mok -eq 1 ] && break
  sleep 3
done
[ \$mok -eq 1 ] || { echo "FATAL: data disk (device-name svaba-data) not mountable"; lsblk; ls -l /dev/disk/by-id/ || true; exit 1; }
echo "mounted: \$(mount | grep ${MOUNT})"
ls ${MOUNT}/
${BP_FETCH}
${CF_FETCH}
cd /mnt/output
svaba --version || true
# jemalloc when the image has it (large win over glibc malloc at >= 16 threads)
JEM=/usr/lib/x86_64-linux-gnu/libjemalloc.so.2
PRE=()
[ -f \$JEM ] && PRE=(env LD_PRELOAD=\$JEM MALLOC_CONF=background_thread:true,dirty_decay_ms:10000)
echo "=== starting svaba at \$(date) (allocator: \${PRE[*]:-glibc}) ==="
stdbuf -oL -eL "\${PRE[@]}" svaba run \\
  ${SVABA_ARGS_STR} ${BP_ARG} ${CF_ARG} \\
  -k ${REGIONS[$((i-1))]} \\
  -a \${PART_ID} \\
  2>&1 | tee \${PART_ID}.startup.log
echo "=== svaba finished at \$(date) ==="
ls -lh /mnt/output/
[ -s \${PART_ID}.bps.txt.gz ] || { echo "FATAL: no bps.txt.gz written"; exit 1; }
# Upload EVERYTHING the shard wrote (bps, contigs.bam, runtime.txt,
# discordant.txt.gz, bamqc.tsv, learn tables, logs, per-thread --dump-reads
# BAMs / r2c.db). The done-marker is written only after this succeeds.
gsutil -m cp \${PART_ID}.* ${BUCKET}/
gsutil -q rm ${STATUS}/part${i}.failed 2>/dev/null || true
echo "DONE \$(date -u +%FT%TZ)" | gsutil -q cp - ${STATUS}/part${i}.done
STARTUP_EOF
  echo "  creating $vm  regions=${REGIONS[$((i-1))]}"
  run_cmd gcloud compute instances create "$vm" \
    --zone="$ZONE" --machine-type="$MACHINE" --image="$IMAGE" \
    --disk="name=${DATA_DISK},mode=ro,device-name=svaba-data" \
    --boot-disk-size="$BOOT_DISK_SIZE" --scopes=storage-rw,compute-rw \
    "${LIFE_ARGS[@]}" \
    --metadata-from-file=startup-script="$SCRIPT_FILE"
}

delete_worker() {
  # tolerant: workers self-delete on completion, so this is a fallback that may
  # find the VM already gone (--keep-vms, a failed shard, or a slow self-delete).
  run_cmd gcloud compute instances delete "$(vm_name "$1")" --zone="$ZONE" --quiet 2>/dev/null || true
}

markers() { gsutil ls "${STATUS}/" 2>/dev/null || true; }
has_marker() { grep -q "/part${2}\.${3}\$" <<< "$1"; }   # <listing> <i> <done|failed>

# Classify shard $1 from a marker listing ($2) and a VM listing ($3) into ST:
# done | failed | lost | running. "lost" = its VM no longer exists and it left no
# marker (spot preemption, the --max-hours cap, a manual delete, or the create
# call itself failed). Two consecutive sightings are required so a marker written
# just before self-delete is not misread. (Sets a global, not stdout: it must not
# run in a subshell or GONE_SEEN would be forgotten.)
declare -A GONE_SEEN=()
ST=""
shard_state() {
  local i=$1
  if has_marker "$2" "$i" done; then ST=done
  elif has_marker "$2" "$i" failed; then ST=failed
  elif [[ "$3" != "?" ]] && ! grep -qx "$(vm_name "$i")" <<< "$3"; then
    if [[ -n "${GONE_SEEN[$i]:-}" ]]; then ST=lost; else GONE_SEEN[$i]=1; ST=running; fi
  else
    unset "GONE_SEEN[$i]"; ST=running
  fi
}

# ---- which shards to run ----
TODO=()
if [[ $RESUME -eq 1 && $DRY_RUN -eq 0 ]]; then
  have=$(markers)
  for i in $(seq 1 "$PARTITIONS"); do has_marker "$have" "$i" done || TODO+=("$i"); done
  echo "resume: $(( PARTITIONS - ${#TODO[@]} )) of $PARTITIONS shards already done; ${#TODO[@]} to run"
  # a shard being re-run must not keep its old failed marker
  for i in ${TODO[@]+"${TODO[@]}"}; do gsutil -q rm "${STATUS}/part${i}.failed" 2>/dev/null || true; done
else
  TODO=($(seq 1 "$PARTITIONS"))
  [[ $DRY_RUN -eq 0 ]] && { gsutil -m -q rm "${STATUS}/**" 2>/dev/null || true; }
fi

# ---- rolling pool: keep up to MAX_CONCURRENT workers alive; as soon as one
# shard reaches a terminal state the next queued shard is launched (no waiting
# for the slowest member of a "wave"). MAX_CONCURRENT=0 -> all at once.
FAILED_PARTS=()
if [[ ${#TODO[@]} -gt 0 ]]; then
  POOL=$MAX_CONCURRENT
  [[ "$POOL" -le 0 ]] && POOL=${#TODO[@]}
  echo "launching ${#TODO[@]} shards, <= $POOL VMs running at once"
  if [[ $DRY_RUN -eq 1 ]]; then
    for i in "${TODO[@]}"; do create_worker "$i"; done
  else
    next=0; ndone=0; t0=$SECONDS
    declare -A RUNNING=()
    while :; do
      # top up the pool
      while [[ ${#RUNNING[@]} -lt $POOL && $next -lt ${#TODO[@]} ]]; do
        i=${TODO[$next]}; next=$((next+1))
        create_worker "$i" || echo "  WARNING: could not create worker $i (quota? capacity? disk attach limit?)"
        RUNNING[$i]=$SECONDS
        sleep 2
      done
      [[ ${#RUNNING[@]} -eq 0 ]] && break
      sleep 60
      have=$(markers)
      vms=$(gcloud compute instances list --filter="name~^svaba-${GCP_ID}-worker-" \
              --format='value(name)' 2>/dev/null || echo "?")
      for i in "${!RUNNING[@]}"; do
        shard_state "$i" "$have" "$vms"; st=$ST
        # belt and braces: GCP should have deleted the VM by now
        if [[ $st == running ]] && (( SECONDS - RUNNING[$i] > MAX_HOURS * 3600 + 1800 )); then st=lost; fi
        case $st in
          done)        ndone=$((ndone+1)); echo "  shard $i done after $(( (SECONDS - RUNNING[$i]) / 60 )) min" ;;
          failed|lost) FAILED_PARTS+=("$i"); echo "  shard $i $st after $(( (SECONDS - RUNNING[$i]) / 60 )) min" ;;
          *) continue ;;
        esac
        unset "RUNNING[$i]"
        # workers self-delete; this only catches stragglers
        [[ $KEEP_VMS -eq 0 ]] && delete_worker "$i" &
      done
      echo "  $(date +%H:%M:%S)  done=$ndone failed/lost=${#FAILED_PARTS[@]} running=${#RUNNING[@]} queued=$(( ${#TODO[@]} - next ))  elapsed=$(( (SECONDS - t0) / 60 )) min"
    done
    wait
  fi
fi

if [[ ${#FAILED_PARTS[@]} -gt 0 ]]; then
  echo "============================================================"
  echo "INCOMPLETE: ${#FAILED_PARTS[@]} of $PARTITIONS shards did not finish: ${FAILED_PARTS[*]}"
  echo "  failed shards upload their log to ${BUCKET}/${ID}_part<i>.worker.log;"
  echo "  shards with no log were preempted (spot) or hit --max-hours ${MAX_HOURS}h."
  echo "  Re-run the SAME command with --resume to launch only the missing shards."
  echo "  No merge was done."
  echo "============================================================"
  exit 1
fi

# ================================================================
# STEP 2: Gather: merge + postprocess (+ tovcf)   (optional, --merge)
# ================================================================
if [[ $DO_MERGE -eq 1 ]]; then
  if [[ $DRY_RUN -eq 1 ]]; then
    echo "[dry-run] would merge ${PARTITIONS} partitions from ${BUCKET}/ with '${SVABA_BIN} postprocess'"
    echo "svaba_cloud.sh: finished"
    exit 0
  fi

  echo "============================================================"
  echo "MERGE: downloading and postprocessing"
  echo "============================================================"
  command -v "$SVABA_BIN" >/dev/null || { echo "svaba binary '$SVABA_BIN' not found (use --svaba PATH)" >&2; exit 2; }
  command -v samtools >/dev/null || { echo "samtools not found (needed for the merge)" >&2; exit 2; }
  "$SVABA_BIN" --version 2>&1 | head -1 || true

  MERGE_DIR="${ID}_cloud_merge"
  mkdir -p "$MERGE_DIR/parts"
  cd "$MERGE_DIR"

  # Lean per-shard outputs (always present). The big --dump-reads files are
  # fetched separately below, only if they exist.
  echo "downloading shard outputs..."
  for suf in bps.txt.gz contigs.bam runtime.txt discordant.txt.gz bamqc.tsv log; do
    gsutil -m -q cp "${BUCKET}/${ID}_part*.${suf}" parts/ 2>/dev/null || true
  done
  for i in $(seq 1 "$PARTITIONS"); do
    [[ -s "parts/${ID}_part${i}.bps.txt.gz" ]] || { echo "MERGE ABORTED: missing bps.txt.gz for shard $i" >&2; exit 1; }
  done

  # bps.txt.gz: ONE header line, then every shard's rows. (Each shard file starts
  # with its own '#chr1...' header; svaba postprocess only recognises a header on
  # the very first line, so later ones must not be left in as data rows.)
  echo "concatenating ${PARTITIONS} bps.txt.gz files..."
  # (one pass, no early-exiting `head`: that would SIGPIPE gzip under pipefail)
  for i in $(seq 1 "$PARTITIONS"); do gzip -dc "parts/${ID}_part${i}.bps.txt.gz"; done \
    | awk 'NR == 1 || !/^#/' | gzip -c > "${ID}.bps.txt.gz"

  # discordant.txt.gz: one header line, then every shard's rows (postprocess
  # Phase 3b also only recognises a header on the first line). Phase 3b then
  # reduces it to one row per cluster id, coordinate-sorted.
  DISC=()
  for i in $(seq 1 "$PARTITIONS"); do
    [[ -f "parts/${ID}_part${i}.discordant.txt.gz" ]] && DISC+=("parts/${ID}_part${i}.discordant.txt.gz")
  done
  if [[ ${#DISC[@]} -gt 0 ]]; then
    gzip -dc "${DISC[@]}" | awk 'NR == 1 || !/^chr1\tpos1\t/' | gzip -c > "${ID}.discordant.txt.gz"
  fi

  # contigs.bam: raw shard BAMs are NOT coordinate-sorted, so concatenate
  # (samtools cat), don't `samtools merge`; postprocess sorts + indexes.
  echo "concatenating contigs BAMs..."
  CONTIG_BAMS=()
  for i in $(seq 1 "$PARTITIONS"); do
    [[ -s "parts/${ID}_part${i}.contigs.bam" ]] && CONTIG_BAMS+=("parts/${ID}_part${i}.contigs.bam")
  done
  [[ ${#CONTIG_BAMS[@]} -gt 0 ]] && samtools cat -o "${ID}.contigs.bam" "${CONTIG_BAMS[@]}"

  # runtime.txt: header from the first shard, rows from all
  echo "merging runtime.txt..."
  head -n 1 "parts/${ID}_part1.runtime.txt" > "${ID}.runtime.txt"
  for i in $(seq 1 "$PARTITIONS"); do
    [[ -f "parts/${ID}_part${i}.runtime.txt" ]] && tail -n +2 "parts/${ID}_part${i}.runtime.txt" >> "${ID}.runtime.txt"
  done

  # bamqc.tsv is a per-BAM table (the same in every shard when --bam-params-gcs
  # is used; otherwise each shard learned its own -- keep shard 1's, and the rest
  # stay in parts/ for inspection)
  [[ -f "parts/${ID}_part1.bamqc.tsv" ]] && cp "parts/${ID}_part1.bamqc.tsv" "${ID}.bamqc.tsv"

  # --dump-reads outputs: shards upload per-thread files
  # (${ID}_part<i>.thread<N>.{discordant,corrected}.bam / .r2c.db). Renumber them
  # to ${ID}.thread<i*1000+N>.* so postprocess Phase 0 merges them like the
  # per-thread files of a single run.
  if gsutil -q ls "${BUCKET}/${ID}_part*.thread*" >/dev/null 2>&1; then
    echo "downloading --dump-reads per-thread files (can be large)..."
    gsutil -m -q cp "${BUCKET}/${ID}_part*.thread*" parts/
    for f in parts/${ID}_part*.thread*; do
      b=${f##*/}; rest=${b#${ID}_part}          # <i>.thread<N>.<suffix>
      i=${rest%%.*}; rest=${rest#*.thread}       # <N>.<suffix>
      n=${rest%%.*}; suf=${rest#*.}
      mv "$f" "${ID}.thread$(( i * 1000 + n )).${suf}"
    done
  fi

  # Memory cap for the two local steps. Both hold the whole bps table in
  # memory; on a machine without swap an oversized table does not fail, it
  # thrashes until the machine is unusable (osteo7, 7 BAMs, 15 GB VM). With the
  # cap the step is killed at once and this script stops with a message.
  # Preferred: a systemd scope (limits real memory). Fallback: ulimit -v
  # (limits address space, so it can trip a little early).
  if [[ -z "${MERGE_MEM_GB:-}" ]]; then
    MERGE_MEM_GB=$(awk '/^MemTotal:/ {printf "%d", $2 * 0.85 / 1048576}' /proc/meminfo 2>/dev/null || echo 0)
  fi
  CAP=()
  CAP_KB=0
  if [[ "${MERGE_MEM_GB:-0}" -gt 0 ]]; then
    if systemd-run --user --scope -q -p MemoryMax=64M true 2>/dev/null; then
      CAP=(systemd-run --user --scope -q -p "MemoryMax=${MERGE_MEM_GB}G" -p MemorySwapMax=0)
      echo "memory cap for postprocess/tovcf: ${MERGE_MEM_GB} GB (systemd scope)"
    else
      CAP_KB=$(( MERGE_MEM_GB * 1048576 ))
      echo "memory cap for postprocess/tovcf: ${MERGE_MEM_GB} GB (ulimit -v; no systemd user scope)"
    fi
  else
    echo "WARNING: no memory cap on postprocess/tovcf (--merge-mem-gb 0 or RAM size unknown)"
  fi
  # run_capped LOG CMD...: run under the cap, tee to LOG, stop the merge on failure.
  run_capped() {
    local log="$1"; shift
    local rc=0
    set +e
    if [[ $CAP_KB -gt 0 ]]; then
      ( ulimit -v "$CAP_KB"; "$@" ) 2>&1 | tee "$log"
    else
      "${CAP[@]}" "$@" 2>&1 | tee "$log"
    fi
    rc=${PIPESTATUS[0]}
    set -e
    if [[ $rc -ne 0 ]]; then
      echo "ERROR: '$1 $2' failed (exit $rc); see $(pwd)/$log" >&2
      if [[ $rc -eq 137 || $rc -eq 134 ]]; then
        echo "  It was probably killed by the ${MERGE_MEM_GB} GB memory cap. Rerun the merge on a" >&2
        echo "  machine with more RAM (--resume does a merge-only call), or raise --merge-mem-gb." >&2
      fi
      exit 1
    fi
  }

  echo "running ${SVABA_BIN} postprocess..."
  run_capped "${ID}.postprocess.log" "$SVABA_BIN" postprocess -i "$ID" -t "$THREADS" -m 2G

  # tovcf needs the reference and one BAM (header only); run it when both are
  # visible from this machine at the paths the workers used.
  TOVCF_CMD=("$SVABA_BIN" tovcf -i "${ID}.bps.sorted.dedup.txt.gz" -b "$FIRST_BAM" -G "$REF_FA" -a "$ID")
  if [[ -n "$REF_FA" && -f "$REF_FA" && -n "$FIRST_BAM" && -f "$FIRST_BAM" ]]; then
    echo "running ${SVABA_BIN} tovcf..."
    run_capped "${ID}.tovcf.log" "${TOVCF_CMD[@]}"
  else
    echo "tovcf skipped (reference / BAM not present at the worker paths on this machine). Run:"
    echo "  ${SVABA_BIN} tovcf -i ${ID}.bps.sorted.dedup.txt.gz -b <any input BAM> -G <ref.fa> -a ${ID}"
  fi

  echo "============================================================"
  echo "DONE. Merged outputs in: $(pwd)"
  echo "  ${ID}.bps.sorted.dedup.txt.gz  (+ .pass / .pass.somatic)"
  echo "  ${ID}.contigs.bam  ${ID}.runtime.txt  ${ID}.discordant.txt.gz"
  echo "  per-shard originals: parts/   (bucket copy: ${BUCKET}/${ID}_part*)"
  echo "============================================================"
fi

echo "svaba_cloud.sh: finished"
