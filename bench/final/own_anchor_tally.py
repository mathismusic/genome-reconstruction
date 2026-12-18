"""Tally bench/final/own_anchor.sh: per case, fallback ends with candidates, ends where the own anchor is a
candidate, is the decided choice (top, score > 0, strictly above the next), or is the runner-up."""
import glob, os

print('case\tfallback_ends\town_candidate\town_decided\town_top_undecided\town_runner_up')
tot = [0] * 5
for f in sorted(glob.glob('bench/final/out/own_anchor/*/graph.fallback_scores.tsv')):
    n = [0] * 5
    for line in open(f):
        a, o, rest = line.rstrip('\n').split('\t')
        sc = [(int(x.split(':', 1)[0]), x.split(':', 1)[1]) for x in rest.split(';') if x]
        if not sc: continue
        n[0] += 1
        own = [i for i, (_, b) in enumerate(sc) if b == a]
        if not own: continue
        n[1] += 1
        decided = sc[0][0] > 0 and (len(sc) == 1 or sc[0][0] > sc[1][0])
        if own[0] == 0: n[2 if decided else 3] += 1
        elif own[0] == 1 and decided: n[4] += 1
    tot = [x + y for x, y in zip(tot, n)]
    print(os.path.basename(os.path.dirname(f)) + '\t' + '\t'.join(map(str, n)))
print('total\t' + '\t'.join(map(str, tot)))
