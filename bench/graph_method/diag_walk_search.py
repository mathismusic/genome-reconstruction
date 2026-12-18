"""Where graph_resolve's candidate search misses the true neighbour, and why.

For every anchor end: the true neighbour (scorer's rule: next anchor along the truth, asm5 primary mapq>=20),
whether the search offers it, and whether the walk it offers spells the truth. Where it doesn't, the true
route is found by aligning the true sequence across the junction to the graph with GraphAligner, and checked
against the search's limits: interior <= MAX_INTERIOR, no one-copy unitig >= 1 kb inside, no piece visited twice.

usage: diag_walk_search.py <graph.gfa> <contigs.paths> <truth.fa> <outdir>
"""
import sys, os, subprocess, statistics, collections
import mappy
sys.path.insert(0, 'scripts')
from graph_resolve import load, load_ends, load_fasta, walks_from, spell, flip, rc, FLANK, MIN_ANCHOR, MAX_INTERIOR

gfa, paths_fn, truth_fn, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
seq, dp, succ, ovl = load(gfa)
unitigs = set(seq)
longs = [u for u in seq if len(seq[u]) >= 10000]
base = statistics.median(dp[u] for u in longs)
single = {u for u in seq if len(seq[u]) >= MIN_ANCHOR and dp[u] < 1.5 * base}
paths = load_ends(paths_fn)
seq.update(load_fasta(os.path.join(os.path.dirname(paths_fn), 'contigs.fasta')))
cov = {n: float(n.split('_cov_')[1]) for n in paths}
cbase = statistics.median(cov[n] for n in paths if len(seq[n]) >= 10000)
anchors = {n for n in paths if len(seq[n]) >= MIN_ANCHOR and cov[n] < 1.5 * cbase}
out_of, start_of = {}, {}
for n in sorted(anchors):
    first, last = paths[n]
    out_of[(n, '+')], out_of[(n, '-')] = last, (first[0], flip(first[1]))
    start_of[first], start_of[(last[0], flip(last[1]))] = (n, '+'), (n, '-')
ends = [(a, o) for a in sorted(anchors) for o in '+-']
cands = {e: walks_from(e, succ, seq, out_of, start_of, single) for e in ends}

truth = ''.join(l.strip() for l in open(truth_fn) if not l.startswith('>')).upper()
aln = mappy.Aligner(seq=truth, preset='asm5')
hit = {}
for a in anchors:
    hs = [h for h in aln.map(seq[a]) if h.is_primary and h.mapq >= 20]
    if hs:
        h = max(hs, key=lambda h: h.blen)
        hit[a] = (h.r_st, h.r_en, '+' if h.strand > 0 else '-')
order = sorted(hit, key=lambda a: hit[a][0])
idx = {a: i for i, a in enumerate(order)}

def true_next(e):
    a, o = e
    if a not in hit: return None, None
    d = 1 if (o == '+') == (hit[a][2] == '+') else -1
    j = idx[a] + d
    if not 0 <= j < len(order): return None, None
    b = order[j]
    gap = hit[b][0] - hit[a][1] if d == 1 else hit[a][0] - hit[b][1]
    return (b, '+' if (d == 1) == (hit[b][2] == '+') else '-'), gap

def collinear(w):
    s = spell(seq, w, FLANK, FLANK)[0]
    hs = list(aln.map(s))
    return bool(hs) and max(h.q_en - h.q_st for h in hs) >= 0.98 * len(s), len(s)

rows, queries = [], {}
for e in ends:
    t, gap = true_next(e)
    if t is None: continue
    targets = {w[-1][:2]: w for w in cands[e]}
    if t not in targets:
        kind = 'not a candidate'
    else:
        ok, _ = collinear(targets[t])
        kind = 'candidate walk spells the truth' if ok else 'candidate walk is not the true route'
    rows.append((e, t, gap, kind, targets.get(t)))
    if kind != 'candidate walk spells the truth':
        a, b = e[0], t[0]
        lo = min(hit[a][1], hit[b][1]) if gap < 0 else (hit[a][1] if hit[a][0] < hit[b][0] else hit[b][1])
        st = (hit[a][1] if hit[a][0] < hit[b][0] else hit[b][1]) - 1000
        en = (hit[b][0] if hit[a][0] < hit[b][0] else hit[a][0]) + 1000
        queries[f'{a}{e[1]}__{b}{t[1]}'] = truth[max(0, st):en]
with open(f'{out}/junctions.fa', 'w') as fh:
    for q, s in queries.items(): fh.write(f'>{q}\n{s}\n')
subprocess.run([os.path.expanduser('~/miniconda3/envs/cs466-graphaligner/bin/GraphAligner'), '-g', gfa,
                '-f', f'{out}/junctions.fa', '-a', f'{out}/junctions.gaf', '-x', 'vg', '-t', '8'],
               check=True, capture_output=True)
gaf = collections.defaultdict(list)
for l in open(f'{out}/junctions.gaf'):
    f = l.rstrip('\n').split('\t')
    gaf[f[0]].append((int(f[3]) - int(f[2]), int(f[1]), f[5]))

def nodes(p):
    import re
    return [(m[1], '+' if m[0] == '>' else '-') for m in re.findall(r'([<>])([^<>]+)', p)]

print(f'anchors {len(anchors)}, mapped {len(hit)}, ends with a true neighbour {len(rows)}')
print(collections.Counter(r[3] for r in rows))
with open(f'{out}/ends.tsv', 'w') as fh:
    fh.write('end\ttrue_next\ttruth_gap\tkind\ttrue_path_aligned\ttrue_interior_bp\tsingle_copy_inside\trevisits\tshortest_walk_bp\ttrue_path_nodes\twalk_nodes\n')
    for e, t, gap, kind, w in rows:
        q = f'{e[0]}{e[1]}__{t[0]}{t[1]}'
        rec = ['', '', '', '', '', '', '']
        if kind != 'candidate walk spells the truth' and gaf.get(q):
            al, ql, p = max(gaf[q])
            ns = nodes(p)
            inner = [n for n in ns if n[0] not in (out_of[e][0], paths[t[0]][0][0], paths[t[0]][1][0])]
            sc = sorted({u for u, _ in inner if u in single})
            rev = sum(c - 1 for c in collections.Counter(n for n in ns).values() if c > 1)
            wl = len(spell(seq, w)[0]) - len(oseq) if False else (sum(len(seq[u]) - ov for u, _, ov in w[1:-1]) if w else '')
            rec = [f'{al}/{ql}', max(gap, 0), ','.join(sc), rev, wl, ' '.join(u + o for u, o in ns), ' '.join(u + o for u, o, _ in w) if w else '']
        fh.write('\t'.join(map(str, [f'{e[0]}{e[1]}', f'{t[0]}{t[1]}', gap, kind] + rec)) + '\n')
