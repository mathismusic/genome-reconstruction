"""Follow-up on diag_walk_search: for each failing end, where the blocking one-copy unitigs live, and whether
the true route passes through another anchor's end piece (where the search stops)."""
import sys, os, statistics, collections, re
sys.path.insert(0, 'scripts')
from graph_resolve import load, load_ends, load_fasta, flip, MIN_ANCHOR
G = 'bench/human_rat/out/spades/'
seq, dp, succ, ovl = load(G + 'assembly_graph_with_scaffolds.gfa')
base = statistics.median(dp[u] for u in seq if len(seq[u]) >= 10000)
single = {u for u in seq if len(seq[u]) >= MIN_ANCHOR and dp[u] < 1.5 * base}
full = collections.defaultdict(list); name = None
for l in open(G + 'contigs.paths'):
    l = l.strip()
    if l.startswith('NODE'): name = None if l.endswith("'") else l
    elif name: full[name] += [(x[:-1], x[-1]) for x in l.rstrip(';').replace(';', ',').split(',') if x]
cseq = load_fasta(G + 'contigs.fasta')
cov = {n: float(n.split('_cov_')[1]) for n in full}
cbase = statistics.median(cov[n] for n in full if len(cseq[n]) >= 10000)
anchors = {n for n in full if len(cseq[n]) >= MIN_ANCHOR and cov[n] < 1.5 * cbase}
short = lambda n: 'N' + n.split('_')[1]
where = collections.defaultdict(list)
for n, p in full.items():
    for i, (u, o) in enumerate(p): where[u].append((n, i, len(p)))
start_nodes = {}
for n in anchors:
    p = full[n]
    start_nodes[p[0]] = short(n) + ' start'; start_nodes[(p[-1][0], flip(p[-1][1]))] = short(n) + ' end'
why = collections.Counter()
for l in list(open('bench/graph_method/out/diag_walk_search/ends.tsv'))[1:]:
    f = l.rstrip('\n').split('\t')
    if f[3] == 'candidate walk spells the truth': continue
    e, t = short(f[0]), short(f[1])
    ns = [(m[1], '+' if m[0] == '>' else '-') for m in re.findall(r'([<>])([^<>]+)', f[9])]
    inner = ns[1:-1]
    blocks = []
    for u in sorted(set(f[6].split(',')) - {''}):
        locs = [(short(n), i, k, 'anchor' if n in anchors else f'not anchor: {len(cseq[n])} bp, cov {cov[n]:.0f} vs {1.5*cbase:.0f}') for n, i, k in where[u]]
        blocks.append(f'{u} ({len(seq[u])} bp, dp {dp[u]:.1f}) in {locs}')
    stops = [f'{u}{o}={start_nodes[(u, o)]}' for u, o in inner if (u, o) in start_nodes]
    print(f'{e:5s}->{t:5s} {f[3][:24]:24s} | blocked by one-copy: {"; ".join(blocks) or "-"} | passes anchor end pieces: {stops or "-"}')
