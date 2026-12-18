"""Count copies of each knot's repeat unit in each ape, and measure how far apart the copies are.

For each ape chromosome and knot (needs vs_<ape>.paf from map_knots.sh):
  1. The knot's interval in the ape = from the first to the last primary hit of the human flanks (L, R).
  2. Copies = places in that interval hit by a human repeat unit over >= 60% of the unit's length;
     overlapping hits (copy A and copy B land on the same spot) are one copy.
  3. Each copy's divergence to each human copy (minimap2 de tag), and the divergence between the
     ape's own copies (each pair aligned with minimap2 -x asm20 -c).
Writes out/ancestor/copies.tsv and copy sequences to out/ancestor/copies/.  Run on cm001:
  ~/miniconda3/envs/cs466/bin/python -I bench/chm13_mhc/ancestor/copies.py
"""
import glob
import itertools
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
OUT = os.path.join(ROOT, "out", "ancestor")
BIN = os.path.expanduser("~/miniconda3/envs/cs466/bin")
UNITS = {"drb": ("A", "B"), "rccx": ("M1", "M2"), "abcf1": ("body",)}
MIN_QCOV = 0.6


def read_paf(path):
    hits = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        tags = dict(t.split(":", 2)[::2] for t in f[12:] if not t.startswith("cs:"))
        hits.append(dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], t=f[5],
                         ts=int(f[7]), te=int(f[8]), tp=tags["tp"], de=float(tags["de"])))
    return hits


def extract(fa, name, s, e, out):
    """Write ape sequence [s, e) (0-based) of record `name` to `out`."""
    with open(out, "w") as fh:
        subprocess.run([f"{BIN}/seqkit", "subseq", "--chr", name, "-r", f"{s + 1}:{e}", fa],
                       stdout=fh, stderr=subprocess.DEVNULL, check=True)


def divergence(fa1, fa2):
    """Best minimap2 asm20 alignment of fa2 onto fa1: (divergence, fraction of fa2 aligned)."""
    paf = subprocess.run([f"{BIN}/minimap2", "-x", "asm20", "-c", fa1, fa2], capture_output=True, text=True,
                         check=True).stdout.splitlines()
    best = None
    for line in paf:
        f = line.split("\t")
        if "tp:A:P" not in f:
            continue
        de = float([t for t in f if t.startswith("de:f:")][0][5:])
        cov = (int(f[3]) - int(f[2])) / int(f[1])
        if best is None or cov > best[1]:
            best = (de, cov)
    return best if best else (float("nan"), 0.0)


def human_units(knot):
    """Human repeat units from human_pieces.fa as separate files."""
    files = {}
    for u in UNITS[knot]:
        path = os.path.join(OUT, "copies", f"human_{knot}_{u}.fa")
        subprocess.run(f"{BIN}/seqkit grep -r -p '^{knot}_{u}$' {OUT}/human_pieces.fa > {path}",
                       shell=True, check=True, stderr=subprocess.DEVNULL)
        files[u] = path
    return files


os.makedirs(os.path.join(OUT, "copies"), exist_ok=True)
rows = ["ape\tknot\tinterval_start\tinterval_end\tcopy\tstart\tend\tlength\tdiv_to_human\tnote"]

# human copies against each other, for reference
for knot, units in UNITS.items():
    hu = human_units(knot)
    for a, b in itertools.combinations(units, 2):
        de, cov = divergence(hu[a], hu[b])
        rows.append(f"human\t{knot}\t\t\t{a}~{b}\t\t\t\t\tpair divergence {de:.4f} (aligned {cov:.0%})")

for paf in sorted(glob.glob(os.path.join(OUT, "vs_*.paf"))):
    ape = os.path.basename(paf)[3:-4]
    fa = os.path.join(ROOT, "ref", "apes", ape, "chr.fa.gz")
    hits = read_paf(paf)
    for knot, units in UNITS.items():
        flank = [h for h in hits if h["q"] in (f"{knot}_L", f"{knot}_R") and h["tp"] == "P"]
        lo, hi = min(h["ts"] for h in flank), max(h["te"] for h in flank)
        extract(fa, hits[0]["t"], lo, hi, os.path.join(OUT, "copies", f"{ape}_{knot}_interval.fa"))
        unit_hits = [h for h in hits if h["q"] in [f"{knot}_{u}" for u in units]
                     and (h["qe"] - h["qs"]) / h["qlen"] >= MIN_QCOV and lo <= h["ts"] and h["te"] <= hi]
        # group overlapping hits into copies
        copies = []
        for h in sorted(unit_hits, key=lambda h: h["ts"]):
            if copies and h["ts"] < copies[-1]["te"]:
                c = copies[-1]
                c["te"] = max(c["te"], h["te"])
            else:
                c = dict(ts=h["ts"], te=h["te"], div={})
                copies.append(c)
            u = h["q"].split("_", 1)[1]
            c["div"][u] = min(c["div"].get(u, 1.0), h["de"])
        files = []
        for i, c in enumerate(copies, 1):
            path = os.path.join(OUT, "copies", f"{ape}_{knot}_{i}.fa")
            extract(fa, hits[0]["t"], c["ts"], c["te"], path)
            files.append(path)
            div = " ".join(f"{u}:{d:.4f}" for u, d in sorted(c["div"].items()))
            rows.append(f"{ape}\t{knot}\t{lo}\t{hi}\t{i}\t{c['ts']}\t{c['te']}\t{c['te'] - c['ts']}\t{div}\t")
        for (i, a), (j, b) in itertools.combinations(enumerate(files, 1), 2):
            de, cov = divergence(a, b)
            rows.append(f"{ape}\t{knot}\t\t\t{i}~{j}\t\t\t\t\tpair divergence {de:.4f} (aligned {cov:.0%})")

open(os.path.join(OUT, "copies.tsv"), "w").write("\n".join(rows) + "\n")
print("\n".join(rows))
