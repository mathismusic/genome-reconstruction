"""Shape of an assembly graph: how much sequence is wired, and how many forks exist.

Reads either a GFA (S/L lines) or a BCALM2 unitig FASTA (L:<s>:<id>:<s> header tags).
A fork is an oriented unitig end with >=2 outgoing links: a place where the reads
offer a choice. An island is a unitig with no link on either end: a place where the
reads offer nothing.
"""
import sys, collections

def load_gfa(path):
    seg, links = {}, []
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if f[0] == 'S':
            L = len(f[2]) if f[2] != '*' else 0
            for t in f[3:]:
                if t.startswith('LN:i:') and not L: L = int(t[5:])
            seg[f[1]] = L
        elif f[0] == 'L':
            links.append((f[1], f[2], f[3], f[4]))
    return seg, links

def load_bcalm(path):
    seg, links = {}, []
    for line in open(path):
        if line[0] != '>': continue
        f = line[1:].split()
        name = f[0]
        for t in f[1:]:
            if t.startswith('LN:i:'): seg[name] = int(t[5:])
            elif t.startswith('L:'):
                _, so, other, oo = t.split(':')
                links.append((name, '+' if so == '+' else '-', other, oo))
    return seg, links

def shape(seg, links, label):
    flip = lambda o: '-' if o == '+' else '+'
    # a link and its reverse-complement twin are one link; keep one of each
    seen = set()
    uniq = []
    for a, ao, b, bo in links:
        key = min((a, ao, b, bo), (b, flip(bo), a, flip(ao)))
        if key in seen: continue
        seen.add(key); uniq.append((a, ao, b, bo))
    links = uniq
    outd, deg = collections.Counter(), collections.Counter()
    for a, ao, b, bo in links:
        outd[(a, ao)] += 1; outd[(b, flip(bo))] += 1
        deg[a] += 1; deg[b] += 1
    tot = sum(seg.values())
    iso = [u for u in seg if deg[u] == 0]
    forks = sum(1 for u in seg for o in '+-' if outd[(u, o)] >= 2)
    deadends = sum(1 for u in seg for o in '+-' if outd[(u, o)] == 0)
    iso_bp = sum(seg[u] for u in iso)
    print(f"==== {label}")
    print(f"  unitigs {len(seg):>7}   links {len(links):>7}   sequence {tot/1e6:>7.3f} Mb")
    print(f"  islands (no link either end) : {len(iso):>7}  = {iso_bp/1e6:.3f} Mb "
          f"({100*iso_bp/tot:.1f}% of sequence)")
    print(f"  forks   (end with >=2 out)   : {forks:>7}")
    print(f"  dead ends (end with 0 out)   : {deadends:>7} of {2*len(seg)}")
    print(f"  outdegree histogram {dict(sorted(collections.Counter(outd[(u,o)] for u in seg for o in '+-').items())[:6])}")
    # where the long sequence lives
    for lo, hi in [(1000, 10000), (10000, 100000), (100000, 10**9)]:
        i = [u for u in seg if deg[u] == 0 and lo <= seg[u] < hi]
        c = [u for u in seg if deg[u] > 0 and lo <= seg[u] < hi]
        if i or c:
            print(f"    [{lo:>6},{hi:>8}): islands {len(i):>5} ({sum(seg[u] for u in i)/1e6:.3f} Mb)"
                  f"   wired {len(c):>5} ({sum(seg[u] for u in c)/1e6:.3f} Mb)")

for path in sys.argv[1:]:
    seg, links = (load_bcalm if path.endswith(('.fa', '.fasta')) else load_gfa)(path)
    shape(seg, links, path)
