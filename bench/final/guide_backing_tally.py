"""Tally bench/final/guide_backing.sh: per case and real guide, the junctions the graph can resolve (v8's right
joins with the true genome as guide), how many the real guide backs, and how many v8 joined with that guide."""
import csv, glob, os

flip = {'+': '-', '-': '+'}
key = lambda a, ao, b, bo: frozenset({(a, ao), (b, flip[bo])})
V8 = {}
for line in open('bench/graph_method/out/score_v2_jobs.txt'):
    c, m, p = line.split()[:3]
    if m == 'v8': V8[c] = p
print('case_guide\tresolvable\tguide_spanning\tguide_places_only\tguide_none\tv8_joined\tv8_joined_of_backed\tv8_joined_of_unbacked')
for d in sorted(glob.glob('bench/final/out/guide_backing/*/')):
    cg = os.path.basename(d.rstrip('/'))
    t = d + 'oracle.score_v2.tsv'
    if not os.path.exists(t) or cg not in V8: print(cg, 'missing'); continue
    rows = [r for r in csv.DictReader(open(t), delimiter='\t') if r['verdict'] == 'correct']
    made = {key(*l.split('\t')[:4]) for l in open(V8[cg] + '.joins.tsv') if l.strip()}
    ev = lambda e: [r for r in rows if r['evidence'] == e]
    joined = lambda rs: sum(key(r['a'], r['ao'], r['b'], r['bo']) in made for r in rs)
    backed = ev('spanning') + ev('places_only')
    print(f"{cg}\t{len(rows)}\t{len(ev('spanning'))}\t{len(ev('places_only'))}\t{len(ev('none'))}\t{joined(rows)}\t"
          f"{joined(backed)}/{len(backed)}\t{joined(ev('none'))}/{len(ev('none'))}")
