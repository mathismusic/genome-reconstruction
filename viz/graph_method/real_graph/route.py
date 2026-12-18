import collections, json
exec(open('viz/graph_method/real_graph/pick.py').read().split("rows = []")[0])
occj = json.load(open('viz/graph_method/real_graph/occ.json'))
# true pieces between NODE_14's end (1941.83 kb) and NODE_7 (1944.54 kb), in genome order
hits = sorted((p, u, s) for u, o in occj.items() for p, s in o if 1941800 <= p <= 1944600 and len(seq[u]) < 300000)
route = [(u, s) for p, u, s in hits if not (u in ('71853', '464111', '428544'))]
# drop pieces that are not linked in order; report gaps
path = [route[0]]
for x in route[1:]:
    if x in succ[path[-1]]: path.append(x)
    else: print('not linked:', path[-1], '->', x, '| exits of', path[-1], sorted(succ[path[-1]]))
print('route:', ' '.join(u + s for u, s in path))
for u, s in path:
    ex = sorted(succ[(u, s)])
    print(f'{u+s:>9s} len {len(seq[u]):6d} copies {copies[u]:2d} true copies {len(occj.get(u, [])):2d} exits {len(ex):2d} in contigs {sorted(set(contig_of[u]))}')
json.dump(path, open('viz/graph_method/real_graph/route.json', 'w'))
