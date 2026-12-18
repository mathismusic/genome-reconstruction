"""Guide-to-target closeness, same definition as scripts/proxy.py: fraction of the target covered
by guide alignments >= 1 kb (union), and gap-compressed identity (1 - length-weighted de:f).

usage: closeness.py <guide.fa> <target.fa>
"""
import subprocess, sys

guide, target = sys.argv[1:3]
paf = subprocess.run(['minimap2', '-x', 'asm20', '-c', '-t', '32', guide, target],
                     capture_output=True, text=True, check=True).stdout
iv, wsum, wlen, tlen = [], 0.0, 0, None
for line in paf.splitlines():
    f = line.split('\t')
    tlen = int(f[1])
    if int(f[10]) < 1000: continue
    de = next(float(x[5:]) for x in f[12:] if x.startswith('de:f:'))
    wsum += de * int(f[10]); wlen += int(f[10])
    iv.append((int(f[2]), int(f[3])))
iv.sort(); merged = []
for a, b in iv:
    if merged and a <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], b)
    else: merged.append([a, b])
cov = sum(b - a for a, b in merged) / tlen if tlen else 0.0
print(f'coverage={cov:.4f} identity={1 - wsum / wlen if wlen else float("nan"):.4f}')
