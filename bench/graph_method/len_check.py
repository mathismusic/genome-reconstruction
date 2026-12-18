"""Per join of graph_resolve.py: spelled interior length vs the true distance between the two anchors, and
which part of the method decided each end (G = guide walk, F = fallback: an end has windows in graph.windows.fa
only if the fallback handled it). A join more than 1 kb off is flagged; score_graph_joins.py cannot see this,
since it checks only which anchor follows which.

usage: len_check.py <spades dir> <truth.fa> <graph_resolve output dir (holding graph.*)>"""
import os, sys, importlib.util, mappy
spec = importlib.util.spec_from_file_location('gr', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'scripts', 'graph_resolve.py')); gr = importlib.util.module_from_spec(spec); spec.loader.exec_module(gr)
spades, truth, out = sys.argv[1:4]
seq, dp, succ, ovl = gr.load(f'{spades}/assembly_graph_with_scaffolds.gfa')
seq.update(gr.load_fasta(f'{spades}/contigs.fasta'))
paths = gr.load_ends(f'{spades}/contigs.paths')
fallback = {l[1:].rsplit('_', 1)[0] for l in open(f'{out}/graph.windows.fa') if l[0] == '>'}
al = mappy.Aligner(truth, preset='asm5')
pos = {}
for n in {l.split('\t')[0] for l in open(f'{out}/graph.joins.tsv')} | {l.split('\t')[2] for l in open(f'{out}/graph.joins.tsv')}:
    h = max(al.map(seq[n]), key=lambda h: h.mlen)
    pos[n] = (h.r_st - h.q_st, h.r_en + len(seq[n]) - h.q_en, h.strand)  # extrapolated to the contig ends
seen = set()
for line in open(f'{out}/graph.joins.tsv'):
    a, o, b, bo, s, s2, npl, walk = line.rstrip('\n').split('\t')
    key = frozenset([(a, o), (b, gr.flip(bo))])
    if key in seen: continue
    seen.add(key)
    nodes = [(x[:-1], x[-1]) for x in walk.split(',')]
    # anchors stand for their end unitigs at the junctions, as in graph_resolve (out_of / start_of)
    first, last = paths[a]
    prev = last if o == '+' else (first[0], gr.flip(first[1]))
    bfirst, blast = paths[b]
    b_in = bfirst if bo == '+' else (blast[0], gr.flip(blast[1]))
    w = [(a, o, 0)]
    for u, q in nodes[1:-1]:
        w.append((u, q, ovl[(prev, (u, q))])); prev = (u, q)
    w.append((b, bo, ovl[(prev, b_in)]))
    # interior = bases of the walk strictly between the two anchors
    full = len(gr.spell(seq, w)[0]); interior = full - len(seq[a]) - len(seq[b])
    (a0, a1, ast), (b0, b1, bst) = pos[a], pos[b]
    a_end = a1 if (o == '+') == (ast == 1) else a0
    b_start = b0 if (bo == '+') == (bst == 1) else b1
    truth = abs(b_start - a_end)
    src = ''.join('F' if f'{n}{q}' in fallback else 'G' for n, q in ((a, o), (b, gr.flip(bo))))
    flag = '  <-- off by > 1 kb' if abs(truth - interior) > 1000 else ''
    print(f"{a.split('_length')[0]}{o} -> {b.split('_length')[0]}{bo}: decided by {src}; walk interior {interior:6d}, true distance {truth:6d}, diff {truth - interior:+6d}{flag}")
