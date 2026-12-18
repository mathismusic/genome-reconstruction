"""Resolve the branch points of an assembly graph with a guide genome.

Anchors are single-copy unitigs (>= MIN_ANCHOR bp, depth < 1.5 x the typical single-copy depth).
From each anchor end, the shortest walk through non-anchor unitigs to each anchor end it can reach is
spelled as a window: the last FLANK bp of the anchor, the whole interior, the first FLANK bp of the
next anchor. The choice that matters is which anchor comes next; one walk per candidate keeps the
count linear where enumerating every walk through a chain of bubbles would be exponential.
All windows are aligned to the full guide; a walk's score is the matching bases of its best single
alignment reaching MIN_INTO_FLANK bp into both flanks. An end keeps its best walk only if it beats
the runner-up, and a join is made only when both ends choose each other. The output is spelled from
unitig sequences alone: no guide bases and no N.

usage: graph_resolve.py <graph.gfa> <guide.fa> <out-prefix>
"""
import sys, subprocess, statistics, collections, heapq

FLANK, MIN_ANCHOR, MAX_INTERIOR, MIN_INTO_FLANK, MIN_LEFTOVER = 1000, 1000, 20000, 200, 500
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
rc = lambda s: s.translate(COMP)[::-1]
flip = lambda o: '-' if o == '+' else '+'


def load(gfa):
    seq, dp, succ = {}, {}, collections.defaultdict(set)
    for line in open(gfa):
        f = line.rstrip('\n').split('\t')
        if f[0] == 'S':
            seq[f[1]] = f[2]
            tags = dict((t[:2], t[5:]) for t in f[3:])
            dp[f[1]] = float(tags['DP']) if 'DP' in tags else float(tags.get('KC', 0)) / max(len(f[2]), 1)
        elif f[0] == 'L':
            a, ao, b, bo, ov = f[1], f[2], f[3], f[4], int(f[5].rstrip('M'))
            succ[(a, ao)].add((b, bo, ov))
            succ[(b, flip(bo))].add((a, flip(ao), ov))
    return seq, dp, succ


def oseq(seq, node):
    u, o = node
    return seq[u] if o == '+' else rc(seq[u])


def walks_from(start, succ, seq, anchors):
    """The shortest walk (lists of (unitig, orientation, overlap)) from anchor end `start` through
    non-anchor unitigs to each anchor end it reaches within MAX_INTERIOR bp of interior sequence."""
    heap, done, out = [(0, [(start[0], start[1], 0)])], set(), {}
    while heap:
        interior, path = heapq.heappop(heap)
        node = path[-1][:2]
        if node in done: continue
        done.add(node)
        for b, bo, ov in sorted(succ[node]):
            if b in anchors:
                out.setdefault((b, bo), path + [(b, bo, ov)])
            elif interior + len(seq[b]) - ov <= MAX_INTERIOR:
                heapq.heappush(heap, (interior + len(seq[b]) - ov, path + [(b, bo, ov)]))
    return list(out.values())


def spell(seq, walk, head=None, tail=None):
    s = oseq(seq, walk[0][:2])
    left = len(s) if head is None else min(head, len(s))
    s = s[len(s) - left:]
    for u, o, ov in walk[1:-1]:
        s += oseq(seq, (u, o))[ov:]
    last = oseq(seq, walk[-1][:2])[walk[-1][2]:]
    right = len(last) if tail is None else min(tail, len(last))
    return s + last[:right], left, right


def chain(start, joins, used):
    walk, cur = [(start[0], start[1], 0)], start
    used.add(start[0])
    while cur in joins and joins[cur][0][-1][0] not in used:
        walk += joins[cur][0][1:]
        cur = walk[-1][:2]
        used.add(cur[0])
    return walk, cur


gfa, guide, prefix = sys.argv[1:4]
seq, dp, succ = load(gfa)
longs = [u for u in seq if len(seq[u]) >= 10000] or [u for u in seq if len(seq[u]) >= MIN_ANCHOR]
base = statistics.median(dp[u] for u in longs)
anchors = {u for u in seq if len(seq[u]) >= MIN_ANCHOR and dp[u] < 1.5 * base}
ends = [(a, o) for a in sorted(anchors) for o in '+-']

cands = {e: walks_from(e, succ, seq, anchors) for e in ends}
with open(f'{prefix}.windows.fa', 'w') as fh:
    meta = {}
    for e, ws in cands.items():
        for i, w in enumerate(ws):
            s, left, right = spell(seq, w, FLANK, FLANK)
            name = f'{e[0]}{e[1]}_{i}'
            meta[name] = (e, i, left, right, len(s))
            fh.write(f'>{name}\n{s}\n')
score = collections.Counter()
paf = subprocess.run(['minimap2', '-x', 'asm20', '-c', '-t', '16', guide, f'{prefix}.windows.fa'],
                     capture_output=True, text=True, check=True).stdout
for line in paf.splitlines():
    f = line.split('\t')
    e, i, left, right, qlen = meta[f[0]]
    if int(f[2]) <= left - MIN_INTO_FLANK and int(f[3]) >= qlen - right + MIN_INTO_FLANK:
        score[(e, i)] = max(score[(e, i)], int(f[9]))

best = {}
for e, ws in cands.items():
    ranked = sorted(((score[(e, i)], i) for i in range(len(ws))), reverse=True)
    if ranked and ranked[0][0] > 0 and (len(ranked) == 1 or ranked[0][0] > ranked[1][0]):
        best[e] = (ws[ranked[0][1]], ranked[0][0], ranked[1][0] if len(ranked) > 1 else 0)

joins = {}
for e, (w, s, s2) in best.items():
    back = (w[-1][0], flip(w[-1][1]))
    if back in best and best[back][0][-1][:2] == (e[0], flip(e[1])):
        joins[e] = (w, s, s2)

with open(f'{prefix}.joins.tsv', 'w') as fh:
    for (a, o), (w, s, s2) in sorted(joins.items()):
        fh.write(f"{a}\t{o}\t{w[-1][0]}\t{w[-1][1]}\t{s}\t{s2}\t{len(cands[(a, o)])}\t{','.join(u + q for u, q, _ in w)}\n")

used, out = set(), []
for a, o in ends:
    if a not in used and (a, flip(o)) not in joins:
        out.append(chain((a, o), joins, used)[0])
for a in sorted(anchors - used):  # every end joined: a circular chain
    walk, cur = chain((a, '+'), joins, used)
    if cur in joins and joins[cur][0][-1][0] == a:
        walk += joins[cur][0][1:-1]
    out.append(walk)
in_walks = {u for w in out for u, _, _ in w}
leftovers = [u for u in sorted(seq) if u not in in_walks and len(seq[u]) >= MIN_LEFTOVER]

with open(f'{prefix}.fasta', 'w') as fh:
    for i, w in enumerate(out):
        s = spell(seq, w)[0] if len(w) > 1 else oseq(seq, w[0][:2])
        fh.write(f'>walk_{i} unitigs={len(w)}\n{s}\n')
    for u in leftovers:
        fh.write(f'>unitig_{u}\n{seq[u]}\n')
with open(f'{prefix}.anchors.fa', 'w') as fh:
    for a in sorted(anchors): fh.write(f'>{a}\n{seq[a]}\n')

print(f'single-copy depth {base:.2f}; anchors {len(anchors)}; anchor ends {len(ends)}')
print(f'ends with >=1 candidate walk {sum(1 for ws in cands.values() if ws)}; '
      f'windows {len(meta)}; windows scored > 0 {len(score)}')
print(f'decided ends {len(best)}; reciprocal joins {len(joins) // 2}')
print(f'output sequences {len(out) + len(leftovers)} ({len(out)} walks, {len(leftovers)} leftover unitigs)')
