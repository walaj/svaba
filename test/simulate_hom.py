#!/usr/bin/env python3
"""Junction-homology simulator (for tuning the contig-to-genome alignment).

Same machinery as simulate.py (hg38 slices, germline SNPs, tumor/normal reads,
junction truth in svaba's convention), with one addition: the mini reference is
edited so that each planted somatic deletion / tandem duplication has a junction
of a chosen homology class. Reads are simulated from, and aligned to, the edited
reference, so the truth is exact.

  simulate_hom.py --ref GRCh38.fa --out DIR [--seed N] [--threads N] [--reps N]

Planted classes (one junction each; all edits are on the side of each
breakpoint that the rearranged haplotype does not carry):
  perfect   h bp of exact homology, ended by a mismatch on both sides
  ext       h bp exact, then one mismatch, then e more matching bases (one side)
  block     h bp exact, then a 60 / 150 bp block at 90% / 80% identity on both
            sides (diverged-repeat-like)
  snp       h bp exact, plus a heterozygous SNP on the event's haplotype d bp
            from the junction (on the flank the contig does carry)
The exact-homology length in the truth is recomputed from the edited reference
(simulate.junction), never assumed from the plan.

Outputs: as simulate.py, plus truth.planted.tsv (one row per planted junction).
"""
import argparse
import hashlib
import json
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import simulate as S  # noqa: E402

CLASSES = []
for h in (0, 1, 2, 3, 4, 6, 8, 10, 15, 20, 30, 50, 80):
    CLASSES.append(dict(kind="perfect", h=h))
for h in (0, 2, 5, 10, 20):
    for e in (3, 5, 8, 12, 20, 40):
        CLASSES.append(dict(kind="ext", h=h, e=e))
for h in (0, 3, 8):
    for blk in (60, 150):
        for ident in (0.9, 0.8):
            CLASSES.append(dict(kind="block", h=h, blk=blk, ident=ident))
for h in (0, 2, 5):
    for d in (2, 4, 6, 8, 10, 15, 25):
        CLASSES.append(dict(kind="snp", h=h, d=d))


def event_spec(reps):
    n = len(CLASSES) * reps
    return [
        # planted
        ("hom_del", "DEL", n, 600, 10_000, 1, "het"),
        ("hom_dup", "DUP", n, 600, 10_000, 1, "het"),
        # not planted: natural junctions, kept as a general recall / false-call guard
        ("small_del", "DEL", 80, 1, 30, 1, "het"),
        ("small_ins", "INS", 80, 1, 30, 1, "het"),
        ("mid_del", "DEL", 120, 31, 300, 1, "het"),
        ("mid_ins", "INS", 60, 31, 150, 1, "het"),
        ("sv_del_short", "DEL", 60, 300, 1000, 1, "het"),
        ("sv_del_ins", "DEL", 30, 1000, 10_000, 1, "het"),
        ("sv_inv", "INV", 40, 1000, 10_000, 1, "het"),
        ("germ_small_del", "DEL", 25, 1, 30, 0, "het"),
        ("germ_small_ins", "INS", 25, 1, 30, 0, "het"),
        ("germ_sv_del", "DEL", 20, 1000, 10_000, 0, "het"),
        ("germ_sv_dup", "DUP", 10, 1000, 10_000, 0, "het"),
    ]


def other(rng, *bases):
    return rng.choice([b for b in "ACGT" if b not in bases])


def plant(seqs, e, cls, rng):
    """Edit seqs (dict of bytearray) for event e. Returns extra SNPs (list)."""
    c, a, b = e["chrom"], e["start"], e["end"]
    s = seqs[c]
    # junction rays (both read forward for DEL and DUP):
    #   L(k) = s[x1 + k]  left ray; k <= 0 is on the contig, k >= 1 is its
    #                     reference continuation (not on the rearranged haplotype)
    #   R(j) = s[x2 + j]  right ray; j >= 0 on the contig, j < 0 its continuation
    x1, x2 = (a - 1, b) if e["svtype"] == "DEL" else (b - 1, a)

    def L(k):
        return chr(s[x1 + k])

    def R(j):
        return chr(s[x2 + j])

    def setL(k, base):
        s[x1 + k] = ord(base)

    def setR(j, base):
        s[x2 + j] = ord(base)

    h = cls["h"]
    for j in range(h):                       # exact homology (right shifts)
        setL(j + 1, R(j))
    if L(h + 1) == R(h):                     # end it on the right ...
        setL(h + 1, other(rng, R(h)))
    if R(-1) == L(0):                        # ... and on the left
        setR(-1, other(rng, L(0)))
    snps = []
    if cls["kind"] == "ext":
        ext = cls["e"]
        for t in range(1, ext + 1):
            setL(h + 1 + t, R(h + t))
        if L(h + 2 + ext) == R(h + 1 + ext):
            setL(h + 2 + ext, other(rng, R(h + 1 + ext)))
    elif cls["kind"] == "block":
        for t in range(1, cls["blk"] + 1):
            r = R(h + t)
            setL(h + 1 + t, r if rng.random() < cls["ident"] else other(rng, r))
            l = L(-t)
            setR(-1 - t, l if rng.random() < cls["ident"] else other(rng, l))
    elif cls["kind"] == "snp":
        d = cls["d"]
        # d matching bases between the SNP and the junction. Left flank for
        # every DUP (its right flank is the inserted copy); alternate for DEL.
        right = e["svtype"] == "DEL" and cls.get("rep", 0) % 2 == 1
        pos = x2 + h + d if right else x1 - d
        ref = chr(s[pos])
        snps.append(dict(chrom=c, pos=pos, ref=ref, alt=other(rng, ref), haps=list(e["haps"])))
        cls = dict(cls, side="R" if right else "L")
    return snps, cls


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=20261215)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--reps", type=int, default=6, help="events per class per type (DEL, DUP)")
    args = ap.parse_args()
    out = args.out
    os.makedirs(out, exist_ok=True)

    S.EVENT_SPEC = event_spec(args.reps)
    S.EVENT_PAD = 5_000
    S.TRA_PAIRS = []

    S.log("building mini reference")
    seqs0 = S.build_reference(args.ref, os.path.join(out, "ref.fa"))
    S.log("planning events")
    events = S.plan_events(seqs0, args.seed)

    S.log("planting junction homology")
    mut = {c: bytearray(s, "ascii") for c, s in seqs0.items()}
    planted, extra_snps = {}, []
    count = {}
    for e in events:
        if e["cls"] not in ("hom_del", "hom_dup"):
            continue
        k = count.get(e["cls"], 0)
        count[e["cls"]] = k + 1
        cls = dict(CLASSES[k % len(CLASSES)], rep=k // len(CLASSES))
        rng = S.seeded(args.seed, f"plant:{e['id']}")
        snps, cls = plant(mut, e, cls, rng)
        extra_snps += snps
        planted[e["id"]] = cls
    seqs = {c: m.decode("ascii") for c, m in mut.items()}
    with open(os.path.join(out, "ref.fa"), "w") as f:
        for name, _ in S.REGIONS:
            f.write(f">{name}\n")
            s = seqs[name]
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + "\n")
    nedit = sum(1 for c in seqs for x, y in zip(seqs[c], seqs0[c]) if x != y)
    S.log(f"{len(planted)} planted junctions, {nedit} reference bases edited")

    snps = S.plan_snps(seqs, events, args.seed) + extra_snps
    junc = S.write_truth(out, seqs, events)
    jby = {j["event"]: j for j in junc}
    bad = 0
    with open(os.path.join(out, "truth.planted.tsv"), "w") as f:
        f.write("event\tsvtype\tkind\th\te\tblk\tident\tsnp_d\tsnp_side\texp_hom\tchr1\tpos1\tchr2\tpos2\n")
        for eid, cls in planted.items():
            j = jby[eid]
            if cls["kind"] != "block" and j["exp_hom"] != cls["h"]:
                bad += 1
            f.write("\t".join(str(x) for x in (
                eid, j["svtype"], cls["kind"], cls["h"], cls.get("e", "."), cls.get("blk", "."),
                cls.get("ident", "."), cls.get("d", "."), cls.get("side", "."), j["exp_hom"],
                j["sv"][0][0], j["sv"][0][1], j["sv"][1][0], j["sv"][1][1])) + "\n")
    if bad:
        sys.exit(f"ERROR: {bad} planted junctions do not have the planned exact homology")
    with open(os.path.join(out, "truth.snps.tsv"), "w") as f:
        f.write("chrom\tpos0\tref\talt\thap\n")
        for v in snps:
            f.write(f"{v['chrom']}\t{v['pos']}\t{v['ref']}\t{v['alt']}\t{v['haps'][0]}\n")
    S.log(f"{len(events)} events, {len(junc)} junctions, {len(snps)} germline SNPs")

    S.log("building haplotypes")
    for sample in ("normal", "tumor"):
        for hap in (1, 2):
            S._HAPS[f"{sample[0]}{hap}"] = S.build_haplotype(seqs, events, snps, sample, hap)
    S._HAPS["s1"] = S.build_haplotype(seqs, events, snps, "subclone", 1)
    snp_events = {eid for eid, c in planted.items() if c["kind"] == "snp"}
    S.validate_junctions(seqs, [j for j in junc if j["event"] not in snp_events])
    S.log("validated: truth junction sequences are present in their haplotypes")

    profs = S.quality_profiles(args.seed)
    plan = {
        "tumor": [("t1", S.TUMOR_COV * S.PURITY / 2), ("t2", S.TUMOR_COV * S.PURITY / 2),
                  ("n1", S.TUMOR_COV * (1 - S.PURITY) / 2), ("n2", S.TUMOR_COV * (1 - S.PURITY) / 2)],
        "normal": [("n1", S.NORMAL_COV / 2), ("n2", S.NORMAL_COV / 2)],
    }
    rdir = os.path.join(out, "reads")
    os.makedirs(rdir, exist_ok=True)
    jobs, order = [], {}
    for sample, srcs in plan.items():
        order[sample] = []
        for src, cov in srcs:
            for hi, (name, seq) in enumerate(S._HAPS[src]):
                n = int(round(cov * len(seq) / (2 * S.READLEN)))
                pre = os.path.join(rdir, f"{sample}.{src}.{hi}")
                jobs.append((args.seed, sample, src, hi, n, pre, profs))
                order[sample].append(pre)
    jobs.sort(key=lambda j: -j[4])
    S.log(f"simulating reads: {sum(j[4] for j in jobs):,} pairs in {len(jobs)} chunks on {args.threads} procs")
    with Pool(args.threads) as pool:
        for _ in pool.imap_unordered(S.sim_chunk, jobs):
            pass
    for sample, pres in order.items():
        for r in (1, 2):
            with open(os.path.join(out, f"{sample}_{r}.list"), "w") as f:
                for pre in pres:
                    f.write(f"reads/{os.path.basename(pre)}_{r}.fq\n")
    with open(os.path.join(out, "manifest.md5"), "w") as f:
        for fn in ("ref.fa", "truth.events.tsv", "truth.junctions.json", "truth.planted.tsv"):
            h = hashlib.md5(open(os.path.join(out, fn), "rb").read()).hexdigest()
            f.write(f"{h}  {fn}\n")
    S.log("done")


if __name__ == "__main__":
    main()
