import json
exec(open('viz/graph_method/real_graph/pick.py').read().split("rows = []")[0])
allocc = {u: occ(s) for u, s in seq.items() if len(s) <= 300000}
json.dump({u: o for u, o in allocc.items()}, open('viz/graph_method/real_graph/occ.json', 'w'))
for lo, hi in ((1938000, 1946500), (3694000, 3699500)):
    print(f'== true genome {lo/1e3:.1f}-{hi/1e3:.1f} kb, pieces in order:')
    hits = sorted((p, u, s) for u, o in allocc.items() for p, s in o if lo - len(seq[u]) < p < hi)
    for p, u, s in hits:
        print(f'  {p/1e3:9.2f} kb  {u:>7s}{s}  len {len(seq[u]):6d}  copies {copies[u]:2d}  contigs {contig_of[u]}')
print('unitigs with no exact true occurrence:', sum(1 for o in allocc.values() if not o), 'of', len(allocc))
