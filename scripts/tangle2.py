import sys, collections, statistics, math

gfa = sys.argv[1]
seglen, segdp, links = {}, {}, []
for line in open(gfa):
    f = line.rstrip('\n').split('\t')
    if f[0] == 'S':
        name = f[1]
        seglen[name] = len(f[2]) if f[2] != '*' else None
        for tag in f[3:]:
            if tag.startswith(('DP:f:', 'dp:f:')): segdp[name] = float(tag[5:])
            elif tag.startswith('LN:i:') and seglen[name] is None: seglen[name] = int(tag[5:])
    elif f[0] == 'L':
        links.append((f[1], f[2], f[3], f[4]))

# ---- junctions: union-find over segment endpoints joined by links ----
par = {}
def find(x):
    par.setdefault(x, x)
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
def uni(a, b):
    ra, rb = find(a), find(b)
    if ra != rb: par[ra] = rb
for s in seglen:
    find((s, 'h')); find((s, 't'))
for a, ao, b, bo in links:
    uni((a, 'h' if ao == '+' else 't'), (b, 't' if bo == '+' else 'h'))

junc = collections.defaultdict(list)
for s in seglen:
    for side in ('h', 't'):
        junc[find((s, side))].append((s, side))
degs = collections.Counter(len(v) for v in junc.values())
print(f"unitigs: {len(seglen)}   links: {len(links)}   junctions: {len(junc)}")
print(f"junction degree distribution: {dict(sorted(degs.items()))}")
branch = {j: v for j, v in junc.items() if len(v) >= 4}
print(f"branching junctions (degree >=4): {len(branch)}")

# ---- multiplicity from DP, normalised on long unitigs ----
longs = [s for s in seglen if seglen[s] and seglen[s] >= 10000 and s in segdp]
if longs:
    base = statistics.median(segdp[s] for s in longs)
    print(f"single-copy depth (median DP of unitigs >=10kb, n={len(longs)}): {base:.2f}")
    mult = {s: max(1, round(segdp[s] / base)) for s in seglen if s in segdp and seglen[s]}
    # only trust multiplicity where there is enough sequence to average over
    trust = {s: m for s, m in mult.items() if seglen[s] >= 500}
    print(f"multiplicity histogram (unitigs >=500bp, n={len(trust)}): {dict(sorted(collections.Counter(trust.values()).items()))}")
    extra = sum(m - 1 for m in trust.values())
    extrabp = sum(seglen[s] * (trust[s] - 1) for s in trust)
    print(f"extra repeat copies to place: {extra}    bases they carry: {extrabp}")
    rep = sorted(((trust[s], seglen[s], segdp[s], s) for s in trust if trust[s] > 1), reverse=True)[:10]
    if rep:
        print("multi-copy unitigs (mult, length, DP):")
        for m, L, dp, s in rep:
            print(f"    mult {m}   {L:>8} bp   DP {dp:>8.1f}   {s}")

# ---- local ambiguity: a balanced degree-d junction admits (d/2)! pairings ----
bits = sum(math.log2(math.factorial(len(v) // 2)) for v in branch.values())
print(f"\nlocal pairing ambiguity across branching junctions: {bits:.1f} bits")
print("  (heuristic: product of (d/2)! per junction; NOT the exact Eulerian circuit count,")
print("   which needs the BEST/Matrix-Tree determinant on the multiplicity-weighted graph)")
