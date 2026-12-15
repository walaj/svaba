#!/usr/bin/env python3
"""Score one svaba run on the simulate_hom.py truth.
  score_hom.py SIMDIR BPS.sorted.dedup.txt.gz NAME [--detail OUT.tsv]
Prints one TSV row (with --header, the column names first).
A truth junction is "called" when a row within 150 bp at both ends is PASS,
somatic and over the postprocess floors (SV maxlod 8, indel maxlod 3)."""
import argparse, collections, gzip, json, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("sim"); ap.add_argument("bps"); ap.add_argument("name")
ap.add_argument("--detail"); ap.add_argument("--header", action="store_true")
a = ap.parse_args()
W = 150

junc = json.load(open(os.path.join(a.sim, "truth.junctions.json")))
planted = {}
with open(os.path.join(a.sim, "truth.planted.tsv")) as f:
    hdr = f.readline().split()
    for l in f:
        d = dict(zip(hdr, l.split()))
        planted[d["event"]] = d

rows = collections.defaultdict(list)   # (chr, pos // 1000) -> row index
R = []
with gzip.open(a.bps, "rt") as f:
    f.readline()
    for l in f:
        t = l.rstrip("\n").split("\t")
        try:
            ml = float(t[37])
        except ValueError:
            ml = -1.0
        indel = t[32] == "INDEL"
        called = t[31] == "PASS" and t[35] == "1" and ml >= (3 if indel else 8)
        hom = 0 if t[26] in ("x", ".", "") else len(t[26])
        ins = 0 if t[27] in ("x", ".", "") else len(t[27])
        r = (t[0], int(t[1]), t[3], int(t[4]), t[31], t[32], called, hom, ins, ml, t[35] == "1")
        R.append(r)
        rows[(r[0], r[1] // 1000)].append(len(R) - 1)
        rows[(r[2], r[3] // 1000)].append(len(R) - 1)


def near(c1, p1, c2, p2):
    out = set()
    for b in (-1, 0, 1):
        for i in rows.get((c1, p1 // 1000 + b), ()):
            r = R[i]
            if (r[0] == c1 and abs(r[1] - p1) <= W and r[2] == c2 and abs(r[3] - p2) <= W) or \
               (r[2] == c1 and abs(r[3] - p1) <= W and r[0] == c2 and abs(r[1] - p2) <= W):
                out.add(i)
    return out


used = set()
det = []
for j in junc:
    (c1, p1, _), (c2, p2, _) = j["sv"]
    (_, q1, _), (_, q2, _) = j["indel"]
    cand = near(c1, p1, c2, p2)
    used |= cand

    def dist(i):
        r = R[i]
        t1, t2 = (q1, q2) if r[5] == "INDEL" else (p1, p2)
        return min(abs(r[1] - t1) + abs(r[3] - t2), abs(r[3] - t1) + abs(r[1] - t2))
    best = min(cand, key=lambda i: (not R[i][6], R[i][4] != "PASS", dist(i))) if cand else None
    d = dict(event=j["event"], cls=j["cls"], svtype=j["svtype"], size=j["size"], somatic=j["somatic"],
             exp_hom=j["exp_hom"], exp_ins=len(j["exp_ins"]), status="missing", conf=".", type=".",
             dist=".", hom=".", ins=".", maxlod=".")
    if best is not None:
        r = R[best]
        d.update(status="called" if r[6] else ("pass_not_called" if r[4] == "PASS" else "veto"),
                 conf=r[4], type=r[5], dist=dist(best), hom=r[7], ins=r[8], maxlod=r[9])
    d.update({k: planted.get(j["event"], {}).get(k, ".") for k in ("kind", "h", "e", "blk", "ident", "snp_d", "snp_side")})
    det.append(d)

# false calls: called rows not within W of any truth junction (germline included)
fp = sum(1 for i, r in enumerate(R) if r[6] and i not in used)
germ_called = sum(1 for d in det if not d["somatic"] and d["status"] == "called")

if a.detail:
    cols = list(det[0].keys())
    with open(a.detail, "w") as f:
        f.write("\t".join(cols) + "\n")
        for d in det:
            f.write("\t".join(str(d[c]) for c in cols) + "\n")


def frac(xs):
    xs = list(xs)
    return (sum(xs) / len(xs)) if xs else float("nan")


som = [d for d in det if d["somatic"]]
pl = [d for d in som if d["kind"] != "."]
out = collections.OrderedDict()
out["name"] = a.name
out["rec_all"] = frac(d["status"] == "called" for d in som)
out["fp"] = fp
out["germ_as_som"] = germ_called
out["rec_planted"] = frac(d["status"] == "called" for d in pl)
cp = [d for d in pl if d["status"] == "called" and d["type"] != "INDEL"]
out["bp_exact"] = frac(d["dist"] == 0 for d in cp)
out["hom_exact"] = frac(d["hom"] == d["exp_hom"] and d["ins"] == 0 for d in cp)
# exact junction (positions + homology) per planted truth junction, missed ones count as wrong
out["planted_right"] = frac(d["status"] == "called" and d["type"] != "INDEL" and d["dist"] == 0
                            and d["hom"] == d["exp_hom"] and d["ins"] == 0 for d in pl)
for kind in ("perfect", "ext", "block", "snp"):
    k = [d for d in pl if d["kind"] == kind]
    kc = [d for d in k if d["status"] == "called" and d["type"] != "INDEL"]
    out[f"{kind}_rec"] = frac(d["status"] == "called" for d in k)
    out[f"{kind}_right"] = frac(d["dist"] == 0 and d["hom"] == d["exp_hom"] and d["ins"] == 0 for d in kc)
    out[f"{kind}_over"] = frac(d["hom"] > d["exp_hom"] for d in kc)
    out[f"{kind}_ins"] = frac(d["ins"] > 0 for d in kc)
long_ = [d for d in pl if d["kind"] == "perfect" and int(d["h"]) >= 20]
out["perfect_h20+_rec"] = frac(d["status"] == "called" for d in long_)
for cls in ("small_del", "small_ins", "mid_del", "mid_ins", "sv_del_short", "sv_del_ins", "sv_inv"):
    out[f"rec_{cls}"] = frac(d["status"] == "called" for d in som if d["cls"] == cls)
vet = collections.Counter(d["conf"] for d in som if d["status"] == "veto")
out["vetoes"] = ",".join(f"{k}:{v}" for k, v in vet.most_common(4)) or "."
out["n_missing"] = sum(d["status"] == "missing" for d in som)
if a.header:
    print("\t".join(out.keys()))
print("\t".join(f"{v:.4f}" if isinstance(v, float) else str(v) for v in out.values()))
