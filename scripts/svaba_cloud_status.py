#!/usr/bin/env python3
"""
svaba_cloud_status.py -- live status of a svaba_cloud.sh scatter-gather run.

Polls the shard markers in the bucket (.status/<id>/part<i>.done|failed|progress)
and the worker VM list, and writes a self-contained status page (index.html, built
from docs/scatter_monitor.html with the data embedded) plus status.json.

Ways to look at it:
  --serve PORT   serve the output dir on 127.0.0.1:PORT (use an SSH tunnel:
                 gcloud compute ssh <this-vm> -- -L PORT:localhost:PORT, then open
                 http://localhost:PORT/). The page refreshes its data in place.
  --upload       also copy index.html to <bucket>/<id>.status.html after each poll;
                 open https://storage.cloud.google.com/<bucket path>/<id>.status.html
                 in a browser logged in to an account that can read the bucket.
                 (Private: nothing is made public.) The page reloads itself.

Usage:
  svaba_cloud_status.py --id ID --bucket gs://... --regions-file FILE \
      [--out DIR] [--interval 30] [--serve 8765] [--upload] [--once]
      [--machine c2d-highcpu-16] [--threads 16] [--price-per-hour X]

Read-only with respect to the run: it never creates, deletes or changes a VM.
Stdlib only.
"""
import argparse, datetime as dt, functools, http.server, json, os, re, subprocess, sys, threading, time

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(HERE, "..", "docs", "scatter_monitor.html")


def run(cmd, timeout=120):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        return p.stdout, p.returncode
    except Exception as e:  # timeout, missing binary
        return "", 1


def now():
    return dt.datetime.now(dt.timezone.utc)


def parse_ts(s):
    if not s:
        return None
    try:
        return dt.datetime.fromisoformat(s.replace("Z", "+00:00")).astimezone(dt.timezone.utc)
    except ValueError:
        return None


def iso(t):
    return t.strftime("%Y-%m-%dT%H:%M:%SZ") if t else None


def gcp_id(i):
    return re.sub(r"[^a-z0-9-]", "", i.lower().replace("_", "-"))


def read_regions(path):
    out = []
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        m = re.match(r"^([^:,]+):(\d+)-(\d+)$", line)
        if m:
            out.append({"region": line, "chr": m.group(1), "start": int(m.group(2)), "end": int(m.group(3))})
        else:  # chromosome list or anything else: no coordinates to draw
            out.append({"region": line, "chr": None, "start": None, "end": None})
    return out


def collect(a, shards, state):
    status_dir = f"{a.bucket}/.status/{a.id}/"
    # ---- markers (with their upload times) ----
    out, rc = run(["gsutil", "ls", "-l", status_dir])
    markers = {}
    for line in out.splitlines():
        m = re.match(r"\s*\d+\s+(\S+)\s+\S+/part(\d+)\.(done|failed|progress)$", line)
        if m:
            markers.setdefault(int(m.group(2)), {})[m.group(3)] = parse_ts(m.group(1))
    # ---- heartbeat contents: "<i> <windows_done> <windows_total> <iso time>" ----
    progress = {}
    if any("progress" in v for v in markers.values()):
        out, rc = run(["gsutil", "-q", "cat", status_dir + "part*.progress"])
        for line in out.splitlines():
            f = line.split()
            if len(f) >= 3 and f[0].isdigit() and f[1].isdigit() and f[2].isdigit():
                progress[int(f[0])] = (int(f[1]), int(f[2]))
    # ---- failure reasons ----
    fail_msg = state.setdefault("fail_msg", {})
    for i, v in markers.items():
        if "failed" in v and str(i) not in fail_msg:
            out, rc = run(["gsutil", "-q", "cat", f"{status_dir}part{i}.failed"])
            fail_msg[str(i)] = out.strip()[:200]
    # ---- worker VMs ----
    prefix = f"svaba-{gcp_id(a.id)}-worker-"
    out, rc = run(["gcloud", "compute", "instances", "list", f"--filter=name~^{prefix}",
                   "--format=json(name,status,creationTimestamp,machineType,scheduling.provisioningModel)"])
    vms_ok = rc == 0
    vms = {}
    if vms_ok:
        try:
            for v in json.loads(out or "[]"):
                m = re.match(re.escape(prefix) + r"(\d+)$", v["name"])
                if m:
                    vms[int(m.group(1))] = v
        except ValueError:
            vms_ok = False
    # remember when each shard's VM was first seen / last seen (VMs delete themselves)
    seen = state.setdefault("seen", {})
    t = now()
    for i, v in vms.items():
        s = seen.setdefault(str(i), {})
        s["start"] = v.get("creationTimestamp") and iso(parse_ts(v["creationTimestamp"])) or s.get("start") or iso(t)
        s["last"] = iso(t)
        s["machine"] = (v.get("machineType") or "").rsplit("/", 1)[-1]
        s["spot"] = (v.get("scheduling") or {}).get("provisioningModel") == "SPOT"

    rows = []
    for idx, sh in enumerate(shards, 1):
        mk = markers.get(idx, {})
        s = seen.get(str(idx), {})
        start = parse_ts(s.get("start"))
        r = dict(sh, i=idx, state="queued", vm=None, t_start=iso(start), t_end=None, minutes=None,
                 done_windows=None, total_windows=None, msg=None,
                 machine=s.get("machine"), spot=s.get("spot"))
        if idx in progress:
            r["done_windows"], r["total_windows"] = progress[idx]
        if "done" in mk:
            r["state"] = "done"; end = mk["done"]
        elif "failed" in mk and idx not in vms:
            r["state"] = "failed"; end = mk["failed"]; r["msg"] = fail_msg.get(str(idx))
        elif idx in vms:
            r["state"] = "running"; r["vm"] = vms[idx].get("status"); end = None
        elif start and vms_ok:
            # had a VM, it is gone, no marker: preempted / time cap / deleted
            r["state"] = "lost"; end = parse_ts(s.get("last"))
        else:
            end = None
        if r["state"] == "running" and start:
            r["minutes"] = round((t - start).total_seconds() / 60, 1)
        elif end and start:
            r["t_end"] = iso(end); r["minutes"] = round(max(0, (end - start).total_seconds()) / 60, 1)
        elif end:
            r["t_end"] = iso(end)
        rows.append(r)

    counts = {k: sum(1 for r in rows if r["state"] == k) for k in ("queued", "running", "done", "failed", "lost")}
    starts = [parse_ts(r["t_start"]) for r in rows if r["t_start"]]
    first = min(starts) if starts else None
    vm_hours = sum((r["minutes"] or 0) for r in rows) / 60
    done_min = sorted(r["minutes"] for r in rows if r["state"] == "done" and r["minutes"] is not None)
    # ETA: remaining shards x median finished-shard time / current pool size
    eta_min = None
    left = counts["queued"] + counts["running"]
    if done_min and left:
        med = done_min[len(done_min) // 2]
        pool = max(1, counts["running"])
        run_left = sum(max(0.0, med - (r["minutes"] or 0)) for r in rows if r["state"] == "running")
        eta_min = round((run_left + counts["queued"] * med) / pool, 0)
    return {
        "id": a.id, "bucket": a.bucket, "updated": iso(t), "interval": a.interval,
        "total": len(rows), "counts": counts, "first_start": iso(first),
        "elapsed_min": round((t - first).total_seconds() / 60, 1) if first else None,
        "vm_hours": round(vm_hours, 2), "threads": a.threads, "machine": a.machine,
        "price_per_hour": a.price_per_hour,
        "eta_min": eta_min, "vms_ok": vms_ok, "reload_url": a.reload_url,
        "has_heartbeat": bool(progress), "shards": rows,
    }


def write_outputs(a, data):
    os.makedirs(a.out, exist_ok=True)
    js = json.dumps(data, separators=(",", ":"))
    tmp = os.path.join(a.out, "status.json.tmp")
    open(tmp, "w").write(js)
    os.replace(tmp, os.path.join(a.out, "status.json"))
    html = open(TEMPLATE).read().replace("/*DATA*/null", js.replace("</", "<\\/"))
    tmp = os.path.join(a.out, "index.html.tmp")
    open(tmp, "w").write(html)
    os.replace(tmp, os.path.join(a.out, "index.html"))
    if a.upload:
        run(["gsutil", "-q", "-h", "Cache-Control:no-store, max-age=0", "-h", "Content-Type:text/html; charset=utf-8",
             "cp", os.path.join(a.out, "index.html"), f"{a.bucket}/{a.id}.status.html"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--id", required=True)
    ap.add_argument("--bucket", required=True)
    ap.add_argument("--regions-file", required=True, help="the same file given to svaba_cloud.sh")
    ap.add_argument("--out", default=None, help="output dir (default: <id>_status)")
    ap.add_argument("--interval", type=int, default=30)
    ap.add_argument("--serve", type=int, default=0, metavar="PORT")
    ap.add_argument("--upload", action="store_true")
    ap.add_argument("--once", action="store_true")
    ap.add_argument("--machine", default="")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--price-per-hour", type=float, default=0.0, help="per VM-hour, for a cost estimate (optional)")
    a = ap.parse_args()
    a.bucket = a.bucket.rstrip("/")
    a.out = a.out or f"{a.id}_status"
    a.reload_url = ("https://storage.cloud.google.com/" + a.bucket[len("gs://"):] + f"/{a.id}.status.html") if a.upload else None
    shards = read_regions(a.regions_file)
    os.makedirs(a.out, exist_ok=True)
    state_path = os.path.join(a.out, "collector_state.json")
    state = json.load(open(state_path)) if os.path.exists(state_path) else {}

    if a.serve:
        handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=a.out)
        handler.log_message = lambda *x, **k: None
        srv = http.server.ThreadingHTTPServer(("127.0.0.1", a.serve), handler)
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        print(f"serving {a.out} on http://127.0.0.1:{a.serve}/ (localhost only)", flush=True)
    if a.reload_url:
        print("bucket copy:", a.reload_url, flush=True)

    while True:
        data = collect(a, shards, state)
        write_outputs(a, data)
        json.dump(state, open(state_path + ".tmp", "w")); os.replace(state_path + ".tmp", state_path)
        c = data["counts"]
        print(f"{data['updated']} done={c['done']} running={c['running']} queued={c['queued']} "
              f"failed={c['failed']} lost={c['lost']}", flush=True)
        if a.once:
            break
        time.sleep(a.interval)


if __name__ == "__main__":
    sys.exit(main())
