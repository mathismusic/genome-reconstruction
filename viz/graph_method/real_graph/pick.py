import collections, json
exec(open('viz/graph_method/real_graph/prep.py').read().split("aln = mappy")[0])
und = collections.defaultdict(set)
for (a, ao), bs in succ.items():
    for b, bo in bs: und[a].add(b); und[b].add(a)
def hood(u, d):
    seen, fr = {u}, {u}
    for _ in range(d):
        fr = {y for x in fr for y in und[x]} - seen; seen |= fr
    return seen
truth = open('bench/human_rat/ref/hs6_96_101.fa').read().split('\n', 1)[1].replace('\n', '').upper()
tr = str.maketrans('ACGT', 'TGCA')
def occ(s):
    out, r = [], s.translate(tr)[::-1]
    for q, st in ((s, '+'), (r, '-')):
        i = truth.find(q)
        while i >= 0: out.append((i, st)); i = truth.find(q, i + 1)
    return sorted(out)
contig_of = collections.defaultdict(list)
for n, p in paths.items():
    for i, (u, o) in enumerate(p): contig_of[u].append(n.split('_length')[0])
starts = {p[0] for p in paths.values()} | {(p[-1][0], flip[p[-1][1]]) for p in paths.values()}
inner = {u for p in paths.values() for u, _ in p[1:-1]}
rows = []
for n, p in paths.items():
    if sum(len(seq[u]) for u, _ in p) < 10000: continue
    for end in (p[-1], (p[0][0], flip[p[0][1]])):
        s = succ[end]
        if s and all(x not in starts and x[0] in inner for x in s):
            rows.append((len(hood(end[0], 3)), n.split('_length')[0], end, sorted(s)))
rows.sort()
for h, n, end, s in rows[:8]:
    print(f'hood3={h:3d} {n} end {end} -> {s}; R true copies {[len(occ(seq[x[0]])) for x in s]}; R in contigs {[contig_of[x[0]] for x in s]}')
