"""Repeat graph from a GFA, as a doubled directed multigraph, with an exact
Eulerian-circuit count via the BEST theorem when the graph is balanced.

Doubling: each unitig u becomes two directed edges u+ and u-. A GFA link
(a,ao)->(b,bo) identifies head(a,ao) with tail(b,bo), and by reverse-complement
symmetry also head(b,~bo) with tail(a,~ao). Nodes are the resulting classes.
"""
import sys, collections, statistics


def load(gfa):
    seglen, segdp, links = {}, {}, []
    for line in open(gfa):
        f = line.rstrip('\n').split('\t')
        if f[0] == 'S':
            seglen[f[1]] = len(f[2]) if f[2] != '*' else None
            for tag in f[3:]:
                if tag.startswith(('DP:f:', 'dp:f:')): segdp[f[1]] = float(tag[5:])
                elif tag.startswith('LN:i:') and seglen[f[1]] is None: seglen[f[1]] = int(tag[5:])
        elif f[0] == 'L':
            links.append((f[1], f[2], f[3], f[4]))
    return seglen, segdp, links


class UF(dict):
    def find(self, x):
        self.setdefault(x, x)
        while self[x] != x:
            self[x] = self[self[x]]; x = self[x]
        return x
    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb: self[ra] = rb


def build(seglen, links):
    flip = lambda o: '-' if o == '+' else '+'
    uf = UF()
    for u in seglen:
        for o in '+-':
            uf.find((u, o, 't')); uf.find((u, o, 'h'))
    for a, ao, b, bo in links:
        uf.union((a, ao, 'h'), (b, bo, 't'))
        uf.union((b, flip(bo), 'h'), (a, flip(ao), 't'))
    edges = [((u, o), uf.find((u, o, 't')), uf.find((u, o, 'h'))) for u in seglen for o in '+-']
    nodes = sorted({n for _, s, t in edges for n in (s, t)}, key=str)
    return edges, nodes


def multiplicities(seglen, segdp, minlen=10000):
    longs = [s for s in seglen if seglen[s] and seglen[s] >= minlen and s in segdp]
    base = statistics.median(segdp[s] for s in longs)
    return {s: max(1, round(segdp[s] / base)) for s in seglen if s in segdp and seglen[s]}, base


def balance(edges, nodes, mult):
    out = collections.Counter(); inn = collections.Counter()
    for (u, o), s, t in edges:
        m = mult.get(u, 1)
        out[s] += m; inn[t] += m
    imbal = {n: out[n] - inn[n] for n in nodes if out[n] != inn[n]}
    return out, inn, imbal


def bareiss_det(M):
    """Exact integer determinant, fraction-free Gaussian elimination."""
    M = [row[:] for row in M]
    n = len(M)
    if n == 0: return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]; sign = -sign; break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def best_count(edges, nodes, mult):
    """BEST theorem: ec(G) = arborescences(G, root) * prod (outdeg(v) - 1)!"""
    import math
    idx = {n: i for i, n in enumerate(nodes)}
    N = len(nodes)
    A = [[0] * N for _ in range(N)]
    outdeg = collections.Counter()
    for (u, o), s, t in edges:
        m = mult.get(u, 1)
        A[idx[s]][idx[t]] += m
        outdeg[s] += m
    # Laplacian for in-arborescences toward root 0: L = D_out - A, delete row/col 0
    L = [[(outdeg[nodes[i]] if i == j else 0) - A[i][j] for j in range(N)] for i in range(N)]
    minor = [[L[i][j] for j in range(1, N)] for i in range(1, N)]
    arb = bareiss_det(minor)
    prod = 1
    for n in nodes:
        prod *= math.factorial(outdeg[n] - 1)
    return arb, prod, arb * prod


if __name__ == '__main__':
    gfa, label = sys.argv[1], sys.argv[2]
    seglen, segdp, links = load(gfa)
    edges, nodes = build(seglen, links)
    mult, base = multiplicities(seglen, segdp)
    out, inn, imbal = balance(edges, nodes, mult)
    print(f"==== {label}")
    print(f"unitigs {len(seglen)}   GFA links {len(links)}")
    print(f"doubled graph: {len(nodes)} nodes, {len(edges)} directed edges")
    print(f"single-copy depth {base:.2f}")
    print(f"nodes out of balance: {len(imbal)} of {len(nodes)}")
    if imbal:
        tot = sum(abs(v) for v in imbal.values())
        print(f"total absolute imbalance: {tot} edge-copies")
        print(f"imbalance histogram: {dict(sorted(collections.Counter(imbal.values()).items()))}")
    else:
        arb, prod, ec = best_count(edges, nodes, mult)
        print(f"arborescences {arb}   prod (outdeg-1)! {prod}")
        print(f"Eulerian circuits (oriented): {ec}   -> genomes ~ {ec // 2}")
