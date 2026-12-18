import json
exec(open('viz/graph_method/real_graph/pick.py').read().split("rows = []")[0])
occj = {u: [tuple(x) for x in o] for u, o in json.load(open('viz/graph_method/real_graph/occ.json')).items()}
res = json.load(open('viz/graph_method/real_graph/trace_tol.json'))
GL = len(truth); T = {'+': truth, '-': truth.translate(tr)[::-1]}
with open('viz/graph_method/real_graph/junctions.fa', 'w') as fh:
    for i, r in enumerate(res):
        n, (u, o), how = r[0], r[1], r[3]
        p0, s0 = occj[u][0]
        d = '+' if s0 == o else '-'
        p = p0 if d == '+' else GL - p0 - len(seq[u])
        e = p + len(seq[u])              # end of contig X's last piece, in walk direction
        fh.write(f'>j{i}_{n}_{u}{o}_{how}\n{T[d][max(0, e - 1500):e + 4500]}\n')
print('wrote', len(res), 'junction windows (1.5 kb of X + 4.5 kb beyond its end, in walk direction)')
