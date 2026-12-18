"""Recover the contig order inside ancestral_scaffold.py's joined sequence, as AGP lines that
score_joins.py reads. Each contig is located in the joined sequence by alignment (>= 90% of the
contig, >= 99% identity, repeats keep every copy). Check the count against the scaffolder's own
"N placements" line before trusting it.

usage: ours_order.py <contigs.fa> <ours.fasta>   (AGP to stdout)
"""
import sys, subprocess

contigs, ours = sys.argv[1:3]
paf = subprocess.run(['minimap2', '-x', 'asm5', '--secondary=yes', '-N', '50', '-p', '0.5', '-t', '8',
                      ours, contigs], capture_output=True, text=True, check=True).stdout
hits = []
for line in paf.splitlines():
    f = line.split('\t')
    if f[5] != 'ancestral_scaffold': continue
    qlen, qs, qe, match, blk = int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
    if qe - qs >= 0.9 * qlen and match >= 0.99 * blk:
        hits.append((int(f[7]), f[0], f[4]))
hits.sort()
for i, (ts, q, st) in enumerate(hits, 1):
    print(f'ancestral_scaffold\t{ts}\t{ts}\t{i}\tW\t{q}\t1\t1\t{st}')
print(f'{len(hits)} placements recovered', file=sys.stderr)
