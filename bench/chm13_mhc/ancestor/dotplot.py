"""Dot plots (shared exact 24-mers) of each knot: human interval vs each ape's interval.
For checking the copy calls by eye.  Needs copies.py to have run.  Run on cm001:
  ~/miniconda3/envs/cs466/bin/python -I bench/chm13_mhc/ancestor/dotplot.py
"""
import glob
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "out", "ancestor")
K = 24
HUMAN = {"drb": (32323732, 32439148), "rccx": (31813737, 31919317), "abcf1": (30378784, 30458896)}


def read_fa(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def kmers(s):
    d = {}
    for i in range(0, len(s) - K + 1):
        d.setdefault(s[i:i + K], []).append(i)
    return d


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


chr6 = None
os.makedirs(os.path.join(OUT, "dotplots"), exist_ok=True)
for knot, (hs, he) in HUMAN.items():
    if chr6 is None:
        chr6 = read_fa(os.path.join(OUT, "..", "..", "ref", "chm13_chr6.fa"))
    human = chr6[hs:he]
    for path in sorted(glob.glob(os.path.join(OUT, "copies", f"*_{knot}_interval.fa"))):
        ape = os.path.basename(path)[: -len(f"_{knot}_interval.fa")]
        seq = read_fa(path)
        idx = kmers(seq)
        fx, fy, rx, ry = [], [], [], []
        for i in range(0, len(human) - K + 1, 2):
            for j in idx.get(human[i:i + K], ()):
                fx.append(i), fy.append(j)
            for j in idx.get(rc(human[i:i + K]), ()):
                rx.append(i), ry.append(j)
        fig, ax = plt.subplots(figsize=(7, 7), dpi=120)
        ax.plot([x / 1e3 for x in fx], [y / 1e3 for y in fy], ",", color="k")
        ax.plot([x / 1e3 for x in rx], [y / 1e3 for y in ry], ",", color="r")
        ax.set_xlabel(f"human chr6:{hs:,}-{he:,} (kb)")
        ax.set_ylabel(f"{ape} interval (kb)")
        ax.set_title(f"{knot}: shared {K}-mers (black forward, red reverse)")
        fig.savefig(os.path.join(OUT, "dotplots", f"{knot}_{ape}.png"))
        plt.close(fig)
        print("wrote", knot, ape, len(fx), len(rx))
