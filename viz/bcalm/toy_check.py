"""Plain-Python reference run of BCALM2 on the toy example used in bcalm_scene.py.

Follows Chikhi, Limasset, Medvedev, Bioinformatics 2016 (ISMB), Section 3-4:
  Algorithm 1 (distribute k-mers to F(lmm) and F(rmm)),
  Algorithm 2 CompactBucket (i-compaction + lonely marks),
  Algorithm 3/4 Reunite + Glue (union-find over k-mer extremities).
Directed (non-canonical) k-mers and lexicographic minimizers, as in the paper's Fig. 1.

Run:  python toy_check.py      (prints every intermediate value and asserts correctness)
bcalm_scene.py imports run() so the animation shows exactly these values.
"""
from collections import Counter

K = 5          # k-mer length
L = 2          # minimizer length
ABUND_MIN = 2  # like bcalm -abundance-min

GENOME = "TTAGGCTAAGGCTGC"   # repeat AGGCT occurs twice -> branching node
READS = [
    "TTAGGCTAA",
    "AGGCTAAGT",   # last base is a sequencing error (genome has G)
    "CTAAGGCTG",
    "TAAGGCTGC",
    "TTAGGCT",
    "AGGCTGC",
]


def kmers_of(s, k=K):
    return [s[i:i + k] for i in range(len(s) - k + 1)]


def minimizer(s, l=L):
    # lexicographic order of l-mers
    return min(s[i:i + l] for i in range(len(s) - l + 1))


def lmm(x):
    return minimizer(x[:K - 1])     # minimizer of the (k-1)-prefix


def rmm(x):
    return minimizer(x[-(K - 1):])  # minimizer of the (k-1)-suffix


def arrow(u, v):
    # u -> v  iff  suf_{k-1}(u) == pre_{k-1}(v)
    return u != v and u[-(K - 1):] == v[:K - 1]


def compact(S, allowed):
    """Apply the compaction operation while some compactable pair (u, v) passes allowed(u, v).
    (u, v) compactable in S: u -> v, v is u's only out-neighbour, u is v's only in-neighbour."""
    S = list(S)
    changed = True
    while changed:
        changed = False
        for u in S:
            outs = [w for w in S if arrow(u, w)]
            if len(outs) != 1:
                continue
            v = outs[0]
            ins = [w for w in S if arrow(w, v)]
            if len(ins) != 1 or not allowed(u, v):
                continue
            S.remove(u)
            S.remove(v)
            S.append(u + v[K - 1:])        # u glued to v with overlap k-1
            changed = True
            break
    return sorted(S)


def unitigs_by_path_walk(kset):
    """Independent check: walk maximal non-branching paths directly (no compaction operation)."""
    outs = {x: [y for y in kset if arrow(x, y)] for x in kset}
    ins = {x: [y for y in kset if arrow(y, x)] for x in kset}

    def joins_prev(x):  # x continues the unitig of its unique predecessor
        return len(ins[x]) == 1 and len(outs[ins[x][0]]) == 1

    res = []
    for x in sorted(kset):
        if joins_prev(x):
            continue
        s, cur = x, x
        while len(outs[cur]) == 1 and joins_prev(outs[cur][0]):
            cur = outs[cur][0]
            s += cur[-1]
        res.append(s)
    return sorted(res)


def run():
    R = {}
    # --- 1. k-mer counting + abundance filter
    counts = Counter(km for r in READS for km in kmers_of(r))
    solid = sorted(x for x, c in counts.items() if c >= ABUND_MIN)
    filtered = sorted(x for x, c in counts.items() if c < ABUND_MIN)
    R.update(counts=dict(sorted(counts.items())), solid=solid, filtered=filtered)

    # --- 2. de Bruijn graph
    edges = sorted((u, v) for u in solid for v in solid if arrow(u, v))
    R["edges"] = edges

    # --- 3. target: direct compaction of the whole graph
    direct = compact(solid, lambda u, v: True)
    R["direct_unitigs"] = direct
    R["unitigs_walk"] = unitigs_by_path_walk(solid)

    # --- 4. distribute (Algorithm 1)
    R["lmm"] = {x: lmm(x) for x in solid}
    R["rmm"] = {x: rmm(x) for x in solid}
    buckets = {}
    for x in solid:
        buckets.setdefault(lmm(x), []).append(x)
        if lmm(x) != rmm(x):
            buckets.setdefault(rmm(x), []).append(x)
    buckets = {m: sorted(v) for m, v in sorted(buckets.items())}
    R["buckets"] = buckets
    R["doubled"] = sorted(x for x in solid if lmm(x) != rmm(x))

    # --- CompactBucket (Algorithm 2): i-compaction, then lonely marks
    compacted = {}      # bucket -> list of (string, lonely_prefix, lonely_suffix)
    output_direct, reunite_file = [], []
    for i, F in buckets.items():
        U = compact(F, lambda u, v, i=i: rmm(u) == i == lmm(v))
        compacted[i] = []
        for u in U:
            lp, ls = (i != lmm(u)), (i != rmm(u))
            compacted[i].append((u, lp, ls))
            (reunite_file if (lp or ls) else output_direct).append((u, lp, ls))
    R.update(compacted=compacted, output_direct=output_direct, reunite_file=reunite_file)

    # --- Reunite (Algorithm 3) with union-find over distinct k-mer extremities
    parent = {}
    for u, _, _ in reunite_file:
        parent.setdefault(u[:K], u[:K])
        parent.setdefault(u[-K:], u[-K:])

    def find(a):
        while parent[a] != a:
            a = parent[a]
        return a

    unions = []
    for u, lp, ls in reunite_file:
        if lp and ls:
            unions.append((u[-K:], u[:K]))
            parent[find(u[-K:])] = find(u[:K])
    classes = {}
    for e in parent:
        classes.setdefault(find(e), []).append(e)
    classes = sorted(sorted(c) for c in classes.values())
    R.update(uf_unions=unions, uf_classes=classes)

    chains, reunited = [], []
    for C in classes:
        P = [(u, lp, ls) for (u, lp, ls) in reunite_file
             if (lp and u[:K] in C) or (ls and u[-K:] in C)]
        while any(not lp for (_, lp, _) in P):
            start = next(p for p in P if not p[1])
            P.remove(start)
            s, pieces = start, [start]
            while True:
                nxt = next((v for v in P if s[0][-K:] == v[0][:K]), None)
                if nxt is None:
                    break
                P.remove(nxt)
                pieces.append(nxt)
                s = (s[0] + nxt[0][K:], s[1], nxt[2])   # Glue: overlap k, inherit lonely bits
            chains.append({"class": C, "pieces": pieces, "result": s[0]})
            reunited.append(s[0])
    R.update(chains=chains, reunited=sorted(reunited))
    R["final_unitigs"] = sorted([u for u, _, _ in output_direct] + reunited)
    return R


def main():
    R = run()
    print(f"k={K}  l={L}  abundance-min={ABUND_MIN}  genome={GENOME}")
    print("reads:", READS)
    print("\n[1] k-mer counts:")
    for x, c in R["counts"].items():
        print(f"   {x}  x{c}" + ("   <- filtered" if x in R["filtered"] else ""))
    print("    solid:", R["solid"])
    print("    filtered:", R["filtered"])
    print("\n[2] edges:")
    for u, v in R["edges"]:
        print(f"   {u} -> {v}   overlap {u[1:]}  min {rmm(u)}")
    print("\n[3] direct unitigs:", R["direct_unitigs"], "| path-walk:", R["unitigs_walk"])
    print("\n[4] lmm / rmm:")
    for x in R["solid"]:
        print(f"   {x}  lmm={R['lmm'][x]}  rmm={R['rmm'][x]}" + ("   doubled" if x in R["doubled"] else ""))
    print("    buckets:")
    for m, v in R["buckets"].items():
        print(f"   F({m}) = {v}")
    print("    per-bucket compaction (string, lonely_prefix, lonely_suffix):")
    for m, v in R["compacted"].items():
        print(f"   {m}: {v}")
    print("    output directly:", R["output_direct"])
    print("    reunite file:", R["reunite_file"])
    print("\n[5] UF unions:", R["uf_unions"])
    print("    UF classes:", R["uf_classes"])
    for ch in R["chains"]:
        print("    chain:", [p[0] for p in ch["pieces"]], "->", ch["result"])
    print("    final unitigs:", R["final_unitigs"])

    # ---- assertions
    assert R["direct_unitigs"] == R["unitigs_walk"]
    assert R["final_unitigs"] == R["direct_unitigs"], "BCALM2 result != direct compaction"
    assert all(c >= ABUND_MIN for x, c in R["counts"].items() if x in kmers_of(GENOME))
    assert R["filtered"] and not set(R["filtered"]) & set(kmers_of(GENOME))
    assert set(R["solid"]) == set(kmers_of(GENOME))
    # every edge u->v: rmm(u) == lmm(v) == m and both endpoints are in bucket m
    for u, v in R["edges"]:
        m = rmm(u)
        assert m == lmm(v) and u in R["buckets"][m] and v in R["buckets"][m]
    # graph is genuinely branching
    assert any(sum(1 for e in R["edges"] if e[0] == x) > 1 for x in R["solid"])
    print("\nALL ASSERTIONS PASSED")


if __name__ == "__main__":
    main()
