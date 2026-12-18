import collections, json
exec(open('viz/graph_method/real_graph/pick.py').read().split("rows = []")[0])
occj = {u: [tuple(x) for x in o] for u, o in json.load(open('viz/graph_method/real_graph/occ.json')).items()}
GL, OV = len(truth), 77
T = {'+': truth, '-': truth.translate(tr)[::-1]}
ori = lambda v, t: seq[v] if t == '+' else seq[v].translate(tr)[::-1]
def ham(v, t, d, p):
    s, w = ori(v, t), T[d][p:p + len(seq[v])]
    return sum(a != b for a, b in zip(s, w)) + abs(len(s) - len(w))
def trace(end):
    u, o = end
    occ_u = occj[u]
    p0, s0 = occ_u[0]
    d = '+' if s0 == o else '-'
    p = p0 if d == '+' else GL - p0 - len(seq[u])
    steps, mm = [], 0
    while True:
        want = p + len(seq[u]) - OV
        ex = sorted(succ[(u, o)])
        sc = sorted((ham(v, t, d, want), v, t) for v, t in ex)
        if not sc or sc[0][0] > max(2, 0.03 * len(seq[sc[0][1]])): return steps, 'broken', (u, o), mm
        h, v, t = sc[0]
        mm += h; steps.append(((v, t), len(ex), h))
        u, o, p = v, t, want
        if copies[u] == 1 and len(seq[u]) >= 1000: return steps, 'reached', (u, o), mm
        if len(steps) > 300: return steps, 'long', (u, o), mm
res = []
for n, pth in paths.items():
    if sum(len(seq[u]) for u, _ in pth) < 10000: continue
    for end in (pth[-1], (pth[0][0], flip[pth[0][1]])):
        s = succ[end]
        if s and all(x not in starts and x[0] in inner for x in s):
            res.append((n.split('_length')[0], end) + trace(end))
print('with <=3% mismatches allowed:', collections.Counter(r[3] for r in res))
br = [r for r in res if r[3] == 'broken']
print('broken after hops:', sorted(len(r[2]) for r in br))
print('reached: hops', sorted(len(r[2]) for r in res if r[3] == 'reached'), '| total mismatches', sorted(r[5] for r in res if r[3] == 'reached'))
for r in br[:6]:
    u, o = r[4]; ex = sorted(succ[(u, o)])
    print(r[0], 'breaks after', len(r[2]), 'hops at', u + o, 'len', len(seq[u]), 'copies', copies[u], 'exits', len(ex))
json.dump(res, open('viz/graph_method/real_graph/trace_tol.json', 'w'))
