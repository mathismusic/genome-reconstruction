"""Joins implied by GraphAligner: along each GAF path, an anchor contig's exit unitig followed later
by another anchor's entry unitig. Anchors are graph_resolve.py's (>= 1 kb, coverage < 1.5x typical).
usage: gaf_joins.py <contigs.paths> <alignments.gaf> <graph.gfa> <out-prefix>
Writes <prefix>.fasta, and <prefix>.anchors.fa + <prefix>.joins.tsv in graph_resolve.py's format for score_graph_joins.py.
Joins are kept only where each end has one partner; output is spelled from contigs and unitigs (no guide bases, no N).
A contig whose whole unitig path a join's walk already spells is not output a second time."""
import sys, re, statistics, collections

paths_fn, gaf, gfa, prefix = sys.argv[1:5]
COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda x: x.translate(COMP)[::-1]
flip = lambda o: '-' if o == '+' else '+'
paths, name = {}, None
for line in open(paths_fn):
    line = line.strip()
    if line.startswith('NODE'):
        name = None if line.endswith("'") else line
    elif name:
        nodes = [(x[:-1], x[-1]) for x in line.replace(';', ',').strip(',').split(',')]
        paths.setdefault(name, []).extend(nodes)
length = {n: int(n.split('_')[3]) for n in paths}
cov = {n: float(n.split('_cov_')[1]) for n in paths}
longs = [n for n in paths if length[n] >= 10000] or [n for n in paths if length[n] >= 1000]
base = statistics.median(cov[n] for n in longs)
anchors = {n for n in paths if length[n] >= 1000 and cov[n] < 1.5 * base}
exit_of, entry_of = {}, {}
for n in anchors:
    p = paths[n]
    exit_of[p[-1]] = (n, '+'); exit_of[(p[0][0], flip(p[0][1]))] = (n, '-')
    entry_of[p[0]] = (n, '+'); entry_of[(p[-1][0], flip(p[-1][1]))] = (n, '-')

votes, interior = collections.Counter(), {}
for line in open(gaf):
    f = line.split('\t')
    walk = [(u, '+' if d == '>' else '-') for d, u in re.findall(r'([<>])([^<>]+)', f[5])]
    last = None
    for i, node in enumerate(walk):
        if node in entry_of and last and entry_of[node][0] != last[0][0]:
            votes[(last[0], entry_of[node])] += 1
            interior[(last[0], entry_of[node])] = walk[last[1]:i + 1]
        if node in exit_of:
            last = (exit_of[node], i)
print(f'anchors {len(anchors)}; GAF alignments {sum(1 for _ in open(gaf))}; anchor-to-anchor transitions {sum(votes.values())}')
for (a, b), v in sorted(votes.items()):
    print(f'{a[0].split("_length")[0]}{a[1]} -> {b[0].split("_length")[0]}{b[1]}  x{v}')

seq, ovl = {}, {}
for line in open(gfa):
    f = line.rstrip('\n').split('\t')
    if f[0] == 'S': seq[f[1]] = f[2]
    elif f[0] == 'L':
        ov = int(f[5].rstrip('M'))
        ovl[((f[1], f[2]), (f[3], f[4]))] = ovl[((f[3], flip(f[4])), (f[1], flip(f[2])))] = ov
contig = {}
name = None
for line in open(paths_fn.replace('contigs.paths', 'contigs.fasta')):
    if line[0] == '>': name = line[1:].strip(); contig[name] = []
    else: contig[name].append(line.strip())
contig = {n: ''.join(v) for n, v in contig.items()}
oseq = lambda u, o: seq[u] if o == '+' else rc(seq[u])
cseq = lambda n, o: contig[n] if o == '+' else rc(contig[n])

partners = collections.defaultdict(set)
for (a, b) in votes:
    partners[a].add(b); partners[(b[0], flip(b[1]))].add((a[0], flip(a[1])))
joins = {}
for (a, b), w in interior.items():
    back = (b[0], flip(b[1]))
    if len(partners[a]) == 1 and len(partners[back]) == 1:
        joins[a] = (b, w)
        joins[back] = ((a[0], flip(a[1])), [(u, flip(o)) for u, o in reversed(w)])
print(f'consistent joins {len(joins) // 2}')

def extend(s, w, nxt):
    for prev, node in zip(w, w[1:-1]):
        s += oseq(*node)[ovl[(prev, node)]:]
    return s + (cseq(*nxt)[ovl[(w[-2], w[-1])]:] if nxt else '')

spelled = [w for _, w in joins.values()]
def inside(p):  # unitig path p, read either way, lies within a join's walk
    q = [(u, flip(o)) for u, o in reversed(p)]
    return any(w[i:i + len(p)] in (p, q) for w in spelled for i in range(len(w) - len(p) + 1))

used, out, dropped = set(), [], 0
starts = [(a, o) for a in sorted(anchors) for o in '+-' if (a, flip(o)) not in joins] + [(a, '+') for a in sorted(anchors)]
for a, o in starts:
    if a in used: continue
    used.add(a); s, cur = cseq(a, o), (a, o)
    if cur not in joins and (a, flip(o)) not in joins and inside(paths[a]):
        dropped += 1; continue
    while cur in joins:
        nxt, w = joins[cur]
        if nxt[0] in used:  # closed a circle: add the interior, drop the overlap with the start
            s = extend(s, w, None)[:-ovl[(w[-2], w[-1])]]
            break
        s, cur = extend(s, w, nxt), nxt
        used.add(nxt[0])
    out.append(s)
others = [n for n in paths if n not in anchors]
out += [contig[n] for n in others if not inside(paths[n])]
dropped += sum(1 for n in others if inside(paths[n]))
with open(f'{prefix}.fasta', 'w') as fh:
    for i, s in enumerate(out): fh.write(f'>seq_{i}_len_{len(s)}\n{s}\n')
print(f'output sequences {len(out)}, {sum(map(len, out)):,} bp; contigs spelled inside a join walk, not output again {dropped}')
with open(f'{prefix}.anchors.fa', 'w') as fh:
    for a in sorted(anchors): fh.write(f'>{a}\n{contig[a]}\n')
with open(f'{prefix}.joins.tsv', 'w') as fh:  # score = GAF votes; no runner-up; candidates = GAF partners
    for (a, o), (b, w) in sorted(joins.items()):
        walk = [a + o] + [u + q for u, q in w[1:-1]] + [b[0] + b[1]]
        fh.write(f"{a}\t{o}\t{b[0]}\t{b[1]}\t{votes.get(((a, o), b), 0)}\t0\t{len(partners[(a, o)])}\t{','.join(walk)}\n")
