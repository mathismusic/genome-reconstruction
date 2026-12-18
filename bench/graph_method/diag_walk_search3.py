"""Trim each failing true route (GraphAligner path) to the part between the two anchors, then compare it with
the search: first true-route step the search cannot make, and how the offered walk differs."""
import sys, os, statistics, collections, re, heapq
sys.path.insert(0, 'scripts')
from graph_resolve import load, load_ends, load_fasta, flip, MIN_ANCHOR, MAX_INTERIOR
G = 'bench/human_rat/out/spades/'
seq, dp, succ, ovl = load(G + 'assembly_graph_with_scaffolds.gfa')
base = statistics.median(dp[u] for u in seq if len(seq[u]) >= 10000)
single = {u for u in seq if len(seq[u]) >= MIN_ANCHOR and dp[u] < 1.5 * base}
useq = dict(seq)
paths = load_ends(G + 'contigs.paths')
cseq = load_fasta(G + 'contigs.fasta')
cov = {n: float(n.split('_cov_')[1]) for n in paths}
cbase = statistics.median(cov[n] for n in paths if len(cseq[n]) >= 10000)
anchors = {n for n in paths if len(cseq[n]) >= MIN_ANCHOR and cov[n] < 1.5 * cbase}
short = lambda n: 'N' + n.split('_')[1]
byshort = {short(n): n for n in paths}
start_of = {}
for n in anchors:
    first, last = paths[n]
    start_of[first], start_of[(last[0], flip(last[1]))] = (n, '+'), (n, '-')
def out_node(a, o): return paths[a][1] if o == '+' else (paths[a][0][0], flip(paths[a][0][1]))
def in_node(b, o): return paths[b][0] if o == '+' else (paths[b][1][0], flip(paths[b][1][1]))
rc_node = lambda n: (n[0], flip(n[1]))
tally = collections.Counter()
for l in list(open('bench/graph_method/out/diag_walk_search/ends.tsv'))[1:]:
    f = l.rstrip('\n').split('\t')
    if f[3] == 'candidate walk spells the truth': continue
    a, o, b, bo = f[0][:-1], f[0][-1], f[1][:-1], f[1][-1]
    ns = [(x[:-1], x[-1]) for x in f[9].split()]
    s, t = out_node(a, o), in_node(b, bo)
    if s not in ns and rc_node(t) in ns: ns = [rc_node(x) for x in reversed(ns)]
    if s not in ns or t not in ns:
        print(f'{short(a)}{o}->{short(b)}{bo}: anchor end pieces not both on the aligned path (s in {s in ns}, t in {t in ns})'); tally['end pieces off path'] += 1; continue
    i, j = ns.index(s), len(ns) - 1 - ns[::-1].index(t)
    route = ns[i:j + 1]
    inner = route[1:-1]
    linked = all(any((x[0], x[1]) == (b2, o2) for b2, o2, _ in succ[y]) for y, x in zip(route, route[1:]))
    sc = [u for u, _ in inner if u in single]
    stops = [x for x in inner if x in start_of]
    rev = len(inner) - len(set(inner))
    ibp = sum(len(useq[u]) - 77 for u, _ in inner)
    walk = f[10].split()
    wn = [(x[:-1], x[-1]) for x in walk[1:-1]]
    reason = ('true route revisits a piece' if rev else 'true route crosses a one-copy piece' if sc else
              'true route passes another anchor\'s end piece' if stops else 'true route is longer than the walk offered' if wn else 'other')
    tally[(f[3], reason)] += 1
    print(f'{short(a)}{o}->{short(b)}{bo} [{f[3][:14]}] true route: {len(inner)} pieces, {ibp} bp, revisits {rev}, linked {linked}, '
          f'one-copy {sc or "-"}, anchor-end pieces {[(u, short(start_of[(u, oo)][0])) for u, oo in stops] or "-"} | offered walk: {len(wn)} pieces, '
          f'{sum(len(useq[u]) - 77 for u, _ in wn) if wn else "-"} bp, shared pieces {len(set(wn) & set(inner))}')
print(); [print(v, k) for k, v in tally.items()]
