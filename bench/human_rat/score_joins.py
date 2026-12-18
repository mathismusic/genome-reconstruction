"""Score every join a scaffolder made against the truth.

A join is two contigs placed next to each other in a scaffold (RagTag AGP). Each contig is
mapped to the truth; a join is CORRECT when the second contig lies further along the truth in
the direction the scaffold reads it and both contigs keep a consistent strand. AMBIGUOUS joins
involve a contig without a unique truth placement (a collapsed repeat, mapq < 20). SKIPPED counts
correct joins that jump over at least one other uniquely placed contig (right order, missing
piece in between).

usage: score_joins.py <truth.fa> <contigs.fa> <ragtag.scaffold.agp>
"""
import sys, subprocess, collections

truth, contigs, agp = sys.argv[1:4]
paf = subprocess.run(['minimap2', '-x', 'asm5', '--secondary=no', '-t', '8', truth, contigs],
                     capture_output=True, text=True, check=True).stdout
best = {}
for line in paf.splitlines():
    f = line.split('\t')
    q, blk, mapq = f[0], int(f[10]), int(f[11])
    if q not in best or blk > best[q][2]:
        best[q] = (int(f[7]), f[4], blk, mapq)
uniq = {q: (ts, st) for q, (ts, st, blk, mapq) in best.items() if mapq >= 20}

scaf = collections.defaultdict(list)
for line in open(agp):
    if line.startswith('#'): continue
    f = line.rstrip('\n').split('\t')
    if f[4] == 'W': scaf[f[0]].append((f[5], f[8]))

n = collections.Counter()
for parts in scaf.values():
    for (a, oa), (b, ob) in zip(parts, parts[1:]):
        n['joins'] += 1
        if a not in uniq or b not in uniq:
            n['ambiguous'] += 1; continue
        (ta, sa), (tb, sb) = uniq[a], uniq[b]
        ea = '+' if (sa == '+') == (oa == '+') else '-'
        eb = '+' if (sb == '+') == (ob == '+') else '-'
        if ea != eb or (tb > ta) != (ea == '+'):
            n['wrong'] += 1; continue
        n['correct'] += 1
        lo, hi = min(ta, tb), max(ta, tb)
        if any(lo < t < hi for t, _ in uniq.values()): n['skipped'] += 1
placed = sum(len(p) for p in scaf.values() if len(p) > 1)
print(f"joins={n['joins']} correct={n['correct']} wrong={n['wrong']} ambiguous={n['ambiguous']} "
      f"correct_but_skipping={n['skipped']} contigs_in_multi_contig_scaffolds={placed} "
      f"contigs_unique_in_truth={len(uniq)}/{len(best)}")
