"""Tally bench/final/guide_backing.sh: per case and real guide, the junctions the graph can resolve (v8's right
joins with the true genome as guide), how many the real guide backs, and how many v8 (ours) and the one-sided ablation joined with that guide."""
import csv, glob, os

flip = {'+': '-', '-': '+'}
key = lambda a, ao, b, bo: frozenset({(a, ao), (b, flip[bo])})
V8 = {}
for line in open('bench/graph_method/out/score_v2_jobs.txt'):
    c, m, p = line.split()[:3]
    if m == 'v8': V8[c] = p
print('case_guide\tresolvable\tguide_spanning\tguide_places_only\tguide_none\tv8_joined\tv8_joined_of_backed\tv8_joined_of_unbacked'
      '\tablation_joined\tablation_joined_of_backed\tablation_joined_of_unbacked')
for d in sorted(glob.glob('bench/final/out/guide_backing/*/')):
    cg = os.path.basename(d.rstrip('/'))
    t = d + 'oracle.score_v2.tsv'
    if not os.path.exists(t) or cg not in V8: print(cg, 'missing'); continue
    rows = [r for r in csv.DictReader(open(t), delimiter='\t') if r['verdict'] == 'correct']
    ev = lambda e: [r for r in rows if r['evidence'] == e]
    backed = ev('spanning') + ev('places_only')
    out = [cg, len(rows), len(ev('spanning')), len(ev('places_only')), len(ev('none'))]
    for jf in (V8[cg] + '.joins.tsv', f'bench/graph_method/out/v9/{cg}/graph.joins.tsv'):
        made = {key(*l.split('\t')[:4]) for l in open(jf) if l.strip()}
        joined = lambda rs: sum(key(r['a'], r['ao'], r['b'], r['bo']) in made for r in rs)
        out += [joined(rows), f'{joined(backed)}/{len(backed)}', f"{joined(ev('none'))}/{len(ev('none'))}"]
    print('\t'.join(map(str, out)))
