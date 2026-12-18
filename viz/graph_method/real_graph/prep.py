"""Prepare a rendering of the human-window SPAdes graph: unitig roles, true positions, one real example of a
contig end that links only into the middle of another contig."""
import collections, json, statistics, sys
import mappy

G = 'bench/human_rat/out/spades/'
flip = {'+': '-', '-': '+'}
seq, dp, succ = {}, {}, collections.defaultdict(set)
for l in open(G + 'assembly_graph_with_scaffolds.gfa'):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'S':
        seq[f[1]] = f[2]; dp[f[1]] = float([t for t in f[3:] if t.startswith('DP:f:')][0][5:])
    elif f[0] == 'L':
        succ[(f[1], f[2])].add((f[3], f[4])); succ[(f[3], flip[f[4]])].add((f[1], flip[f[2]]))
paths, cur = {}, None
for l in open(G + 'contigs.paths'):
    l = l.strip()
    if l.startswith('NODE'): cur = None if l.endswith("'") else l
    elif cur: paths[cur] = paths.get(cur, []) + [(u[:-1], u[-1]) for u in l.replace(';', ',').split(',') if u]
longs = [u for u in seq if len(seq[u]) >= 10000]
base = statistics.median(dp[u] for u in longs)
copies = {u: max(1, round(dp[u] / base)) for u in seq}

aln = mappy.Aligner('bench/human_rat/ref/hs6_96_101.fa', preset='asm5', n_threads=8)
true = {}
for u, s in seq.items():
    hits = [h for h in aln.map(s) if h.q_en - h.q_st >= 0.9 * len(s)] if len(s) >= 100 else []
    true[u] = sorted((h.r_st, h.strand) for h in hits)
contig_of = collections.defaultdict(list)
for n, p in paths.items():
    for i, (u, o) in enumerate(p): contig_of[u].append((n, i, len(p)))
starts = {p[0] for p in paths.values()} | {(p[-1][0], flip[p[-1][1]]) for p in paths.values()}
inner = {u for p in paths.values() for u, _ in p[1:-1]}

cands = []
for n, p in paths.items():
    L = sum(len(seq[u]) for u, _ in p)
    if L < 10000: continue
    for end in (p[-1], (p[0][0], flip[p[0][1]])):
        s = succ[end]
        if s and all(x not in starts and x[0] in inner for x in s):
            cands.append((n, end, sorted(s), L))
print('long contigs (>=10 kb) whose end links only into contig middles:', len(cands))
for n, end, s, L in cands[:25]:
    info = [(x, len(seq[x[0]]), copies[x[0]], len(true[x[0]]), [c[0].split('_length')[0] for c in contig_of[x[0]]]) for x in s]
    print(n.split('_cov')[0], 'end', end, 'len', L, '->', info)
json.dump({'copies': copies, 'true': true, 'base': base}, open('viz/graph_method/real_graph/prep.json', 'w'))
