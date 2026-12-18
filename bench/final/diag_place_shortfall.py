"""How far short of the contig's end does a place's alignment stop? graph_resolve.py takes an end's guide
coordinate at the alignment's edge (r_en or r_st) without adding the end-side bases the alignment left
unaligned; this measures those bases (the shortfall) for every place, and for ends with exactly one place
(the only ones whose coordinate feeds a length-matched route).
usage: diag_place_shortfall.py <graph.gfa> <contigs.paths> <guide.fa>"""
import importlib.util, os, statistics, sys
import mappy

spec = importlib.util.spec_from_file_location('gr', os.path.join(os.path.dirname(__file__), '..', '..', 'scripts', 'graph_resolve.py'))
gr = importlib.util.module_from_spec(spec); spec.loader.exec_module(gr)
gfa, paths_fn, guide = sys.argv[1:4]
paths = gr.load_ends(paths_fn)
seq = gr.load_fasta(os.path.join(os.path.dirname(paths_fn), 'contigs.fasta'))
cov = {n: float(n.split('_cov_')[1]) for n in paths}
longs = [n for n in paths if len(seq[n]) >= 10000] or [n for n in paths if len(seq[n]) >= gr.MIN_ANCHOR]
cbase = statistics.median(cov[n] for n in longs)
anchors = sorted(n for n in paths if len(seq[n]) >= gr.MIN_ANCHOR and cov[n] < 1.5 * cbase)
ref = mappy.Aligner(guide, preset='asm20', n_threads=16)
allp, single = [], []
for a in anchors:
    L = len(seq[a])
    for o, (f0, f1) in (('+', (max(0, L - gr.FLANK), L)), ('-', (0, min(gr.FLANK, L)))):
        sf = [(f1 - f0) - h.q_en if o == '+' else h.q_st for h in ref.map(seq[a][f0:f1]) if h.q_en - h.q_st >= gr.MIN_INTO_FLANK]
        allp += sf
        if len(sf) == 1: single += sf
for name, v in (('all places', allp), ('single-place ends', single)):
    if not v: print(name, 0); continue
    v = sorted(v)
    print(f'{name}: n={len(v)} shortfall>0 {sum(x > 0 for x in v)} >=50 {sum(x >= 50 for x in v)} >=200 {sum(x >= 200 for x in v)} '
          f'median {statistics.median(v)} p90 {v[int(0.9 * (len(v) - 1))]} max {v[-1]}')
