"""List large insertions/deletions (>= 1 kb) in the alignments of the human RCCX modules to each ape.
Used to check whether a size difference between human and ape modules is one block (e.g. the
~6.4 kb HERV insertion that makes a C4 gene 'long').  Reads the cs tags in out/ancestor/vs_<ape>.paf.
  ~/miniconda3/envs/cs466/bin/python -I bench/chm13_mhc/ancestor/big_indels.py
"""
import glob
import os
import re

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "out", "ancestor")

for paf in sorted(glob.glob(os.path.join(OUT, "vs_*.paf"))):
    ape = os.path.basename(paf)[3:-4]
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        if f[0] not in ("rccx_M1", "rccx_M2") or (int(f[3]) - int(f[2])) / int(f[1]) < 0.6:
            continue
        cs = [t for t in f[12:] if t.startswith("cs:Z:")][0][5:]
        qpos, tpos = int(f[2]), int(f[7])
        out = []
        for op, body in re.findall(r"([:*+\-])([0-9a-z]+)", cs):
            if op == ":":
                n = int(body)
                qpos, tpos = qpos + n, tpos + n
            elif op == "*":
                qpos, tpos = qpos + 1, tpos + 1
            elif op == "+":  # bases in the human query, absent from the ape
                if len(body) >= 1000:
                    out.append(f"human-only {len(body)} bp at module pos {qpos}")
                qpos += len(body)
            elif op == "-":  # bases in the ape, absent from human
                if len(body) >= 1000:
                    out.append(f"ape-only {len(body)} bp at ape {tpos:,}")
                tpos += len(body)
        print(f"{ape:<14} {f[0]:<8} ape {int(f[7]):,}-{int(f[8]):,}  {'; '.join(out) or 'no indel >= 1 kb'}")
