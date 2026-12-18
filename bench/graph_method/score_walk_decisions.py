"""Per-decision accuracy of graph_walk.py. Every candidate query is re-scored against the truth genome with
the same rule as the walk (best alignment covering SIDE bp on both sides of the fork; matches minus edits).
A decision is right when the chosen way scores strictly highest against the truth, wrong when another way
does, and a truth-tie when the truth cannot separate the chosen way from another either.

usage: score_walk_decisions.py <truth.fa> <graph_walk out-prefix>
"""
import sys, collections
import mappy

SIDE = 100
truth, prefix = sys.argv[1:3]
aligner = mappy.Aligner(truth, preset='asm20', n_threads=8)
guide_tie = {r.split('\t')[0]: r.split('\t')[4] == 'True' for r in open(f'{prefix}.decisions.tsv').read().splitlines()[1:]}
score, name = collections.defaultdict(dict), None
for line in open(f'{prefix}.decisions.fa'):
    if line.startswith('>'):
        name = line[1:].strip(); continue
    q = line.strip()
    d, c, j = name.split('_')
    j, best = int(j[1:]), 0
    for h in aligner.map(q):
        if h.q_st <= j - SIDE and h.q_en >= j + min(SIDE, len(q) - j):
            best = max(best, h.mlen - h.NM)
    score[d[1:]][int(c[1:])] = best
tally = collections.Counter()
for d, s in score.items():
    top = max(s.values())
    winners = [c for c, v in s.items() if v == top]
    kind = ('right' if winners == [0] else 'truth-tie' if 0 in winners else 'wrong')
    tally[(kind, guide_tie[d])] += 1
n = sum(tally.values())
tot = lambda k: tally[(k, False)] + tally[(k, True)]
print(f'decisions {n} | right {tot("right")} wrong {tot("wrong")} truth-tie {tot("truth-tie")} | '
      f'of the guide ties: right {tally[("right", True)]} wrong {tally[("wrong", True)]} truth-tie {tally[("truth-tie", True)]}')
