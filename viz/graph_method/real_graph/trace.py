import collections, json
exec(open('viz/graph_method/real_graph/pick.py').read().split("rows = []")[0])
occj = {u: [tuple(x) for x in o] for u, o in json.load(open('viz/graph_method/real_graph/occ.json')).items()}
GL, OV = len(truth), 77
def pos(u, o, d):
    return [p if d == '+' else GL - p - len(seq[u]) for p, s in occj.get(u, []) if (s == o) == (d == '+')]
def trace(end):
    (u, o) = end
    d = '+' if pos(u, o, '+') else '-'
    p = pos(u, o, d)[0]
    steps = []
    while True:
        want = p + len(seq[u]) - OV
        ex = sorted(succ[(u, o)])
        nxt = [(v, t) for v, t in ex if want in pos(v, t, d)]
        if not nxt: return steps, 'broken', (u, o)
        v, t = nxt[0]
        steps.append(((v, t), len(ex)))
        u, o, p = v, t, want
        if copies[u] == 1 and len(seq[u]) >= 1000: return steps, 'reached', (u, o)
        if len(steps) > 200: return steps, 'long', (u, o)
res = []
for n, pth in paths.items():
    if sum(len(seq[u]) for u, _ in pth) < 10000: continue
    for end in (pth[-1], (pth[0][0], flip[pth[0][1]])):
        s = succ[end]
        if s and all(x not in starts and x[0] in inner for x in s):
            steps, how, last = trace(end)
            res.append((n.split('_length')[0], end, how, steps, last))
print(collections.Counter(r[2] for r in res))
for n, end, how, steps, last in sorted(res, key=lambda r: (r[2] != 'reached', len(r[3])))[:12]:
    forks = sum(1 for _, e in steps if e > 1)
    print(f'{n:8s} {end} {how:8s} hops {len(steps):3d} forks {forks:2d} -> {last} {sorted(set(contig_of[last[0]]))} | via contigs {sorted({c for (v, _), _ in steps[:-1] for c in contig_of[v]})}')
json.dump([(n, end, how, steps, last) for n, end, how, steps, last in res], open('viz/graph_method/real_graph/trace.json', 'w'))
