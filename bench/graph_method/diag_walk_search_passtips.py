"""Diagnostic only: graph_resolve's candidate search, but an anchor's end piece that occurs several times (a
short repeat SPAdes ended the contig on) no longer stops the search; the search records the anchor and keeps
going through that piece. Reports, per true-neighbour class from diag_walk_search, how many ends now get a
walk to the true neighbour that spells the truth."""
import sys, os, statistics, collections, heapq
import mappy
sys.path.insert(0, 'scripts')
from graph_resolve import load, load_ends, load_fasta, spell, flip, FLANK, MIN_ANCHOR, MAX_INTERIOR
G = 'bench/human_rat/out/spades/'
seq, dp, succ, ovl = load(G + 'assembly_graph_with_scaffolds.gfa')
base = statistics.median(dp[u] for u in seq if len(seq[u]) >= 10000)
single = {u for u in seq if len(seq[u]) >= MIN_ANCHOR and dp[u] < 1.5 * base}
paths = load_ends(G + 'contigs.paths')
seq.update(load_fasta(G + 'contigs.fasta'))
cov = {n: float(n.split('_cov_')[1]) for n in paths}
cbase = statistics.median(cov[n] for n in paths if len(seq[n]) >= 10000)
anchors = {n for n in paths if len(seq[n]) >= MIN_ANCHOR and cov[n] < 1.5 * cbase}
out_of, start_of = {}, {}
for n in sorted(anchors):
    first, last = paths[n]
    out_of[(n, '+')], out_of[(n, '-')] = last, (first[0], flip(first[1]))
    start_of[first], start_of[(last[0], flip(last[1]))] = (n, '+'), (n, '-')

def walks_passtips(start):
    heap, done, out = [(0, [(start[0], start[1], 0)])], set(), {}
    while heap:
        interior, path = heapq.heappop(heap)
        node = path[-1][:2]
        if node in done: continue
        done.add(node)
        for b, bo, ov in sorted(succ[out_of.get(node, node)]):
            if (b, bo) in start_of:
                out.setdefault(start_of[(b, bo)], path + [start_of[(b, bo)] + (ov,)])
                if b in single: continue          # a one-copy end piece really is the anchor
            if b not in single and interior + len(seq[b]) - ov <= MAX_INTERIOR:
                heapq.heappush(heap, (interior + len(seq[b]) - ov, path + [(b, bo, ov)]))
    return out

truth = ''.join(l.strip() for l in open('bench/human_rat/ref/hs6_96_101.fa') if not l.startswith('>')).upper()
aln = mappy.Aligner(seq=truth, preset='asm5')
def collinear(w):
    s = spell(seq, w, FLANK, FLANK)[0]
    hs = list(aln.map(s))
    return bool(hs) and max(h.q_en - h.q_st for h in hs) >= 0.98 * len(s)
byname = {f'{n}{o}': (n, o) for n in anchors for o in '+-'}
tally = collections.Counter(); ncand = []
for l in list(open('bench/graph_method/out/diag_walk_search/ends.tsv'))[1:]:
    f = l.rstrip('\n').split('\t')
    e, t = byname[f[0]], byname[f[1]]
    ws = walks_passtips(e); ncand.append(len(ws))
    now = 'not a candidate' if t not in ws else 'spells the truth' if collinear(ws[t]) else 'walk not the true route'
    tally[(f[3], now)] += 1
for k, v in sorted(tally.items()): print(f'{v:3d}  before: {k[0]:40s} after passing repeat tips: {k[1]}')
print('candidates per end: mean', round(sum(ncand) / len(ncand), 1), 'max', max(ncand))
