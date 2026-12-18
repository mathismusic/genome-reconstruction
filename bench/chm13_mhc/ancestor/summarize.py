"""Summarise where the human knot pieces land on each ape chromosome.

Reads bench/chm13_mhc/out/ancestor/vs_<ape>.paf (made by map_knots.sh) and prints, per ape:
  - where the human MHC lands (to confirm the chromosome holds the MHC), and
  - every hit of every knot piece covering >= 20% of the piece, in ape-chromosome order.
Divergence is minimap2's de tag (gap-compressed per-base divergence).
Run:  ~/miniconda3/envs/cs466/bin/python -I bench/chm13_mhc/ancestor/summarize.py
"""
import glob
import os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "out", "ancestor")
MIN_QCOV = 0.2


def read_paf(path):
    hits = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        tags = dict(t.split(":", 2)[::2] for t in f[12:] if not t.startswith("cs:"))
        hits.append(dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4],
                         ts=int(f[7]), te=int(f[8]), tp=tags.get("tp", "?"), de=float(tags.get("de", "nan"))))
    return hits


def merged_length(intervals):
    total, end = 0, -1
    for s, e in sorted(intervals):
        if s > end:
            total += e - s
        elif e > end:
            total += e - end
        end = max(end, e)
    return total


for path in sorted(glob.glob(os.path.join(OUT, "vs_*.paf"))):
    ape = os.path.basename(path)[3:-4]
    hits = read_paf(path)
    mhc = [h for h in hits if h["q"].startswith("chr6_MHC") and h["tp"] == "P"]
    big = [h for h in mhc if h["qe"] - h["qs"] >= 50_000]
    cov = merged_length([(h["qs"], h["qe"]) for h in mhc]) / mhc[0]["qlen"] if mhc else 0
    print(f"=== {ape}")
    if big:
        print(f"  human MHC: {cov:.1%} of 4.92 Mb aligned (primary); hits >= 50 kb span "
              f"{min(h['ts'] for h in big) / 1e6:.3f}-{max(h['te'] for h in big) / 1e6:.3f} Mb")
    else:
        print(f"  human MHC: {cov:.1%} aligned, no hit >= 50 kb")
    for knot in ("drb", "rccx", "abcf1"):
        print(f"  -- {knot}")
        ks = [h for h in hits if h["q"].startswith(knot + "_") and (h["qe"] - h["qs"]) / h["qlen"] >= MIN_QCOV]
        for h in sorted(ks, key=lambda h: h["ts"]):
            print(f"    {h['q']:<11} q {h['qs']:>6}-{h['qe']:<6} of {h['qlen']:<6} ({(h['qe'] - h['qs']) / h['qlen']:4.0%})"
                  f"  ape {h['ts']:>11,}-{h['te']:<11,} {h['strand']}  {h['tp']}  div {h['de']:.2%}")
