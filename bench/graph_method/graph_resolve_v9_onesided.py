"""Resolve the branch points left by SPAdes with a guide genome.

SPAdes contigs are walks in the assembly graph that its paired reads already resolved. Anchors are
single-copy contigs (>= MIN_ANCHOR bp, coverage < 1.5 x the typical single-copy coverage); a decision is
made only where an anchor contig stops: which anchor comes next, and by which walk through the graph.

Places. The last FLANK bp of each anchor end are aligned to the guide on their own; every alignment
covering >= MIN_INTO_FLANK bp is a place of that end (aligning the end alone, not the whole anchor, keeps a
second copy of the end from being hidden behind the anchor's full-length alignment). An end with no place
decides nothing.

Guide walk. At each place, the guide stretch that starts at the end and runs MAX_INTERIOR bp onward is
aligned to the assembly graph with GraphAligner; only an alignment starting within MIN_INTO_FLANK bp of the
stretch's start counts (later parts of the stretch align elsewhere). Its path is read from the end's last
unitig outward to the first single-copy unitig it enters (>= MIN_ANCHOR bp, depth < 1.5 x single-copy
depth). That unitig must lie in the anchor whose start unitig the path passed last; the walk is the path up
to that start. Repeat unitigs, including anchors' end unitigs, never stop the path, so the guide, not the
length of the walk, chooses the route. Each such walk is scored at its place: the matching bases of its
window (the last FLANK bp of the anchor, the walk, the first FLANK bp of the next anchor) aligned to the
guide stretch, on the stretch's strand, covering the branch point (the window's first base after the anchor)
and reaching MIN_INTO_FLANK bp into the next anchor. The place already fixes where the end is, so the
alignment need not run through the end itself: guide-only sequence between the end and the branch point (a
deletion in the assembled genome) does not stop it, while the stretch keeps it within MAX_INTERIOR bp
after the place. The end takes the
best-scoring walk if it beats the runner-up or both reach the same anchor. A guide walk counts even when its
window does not align at the place (score 0, mostly a path that enters the next anchor by only a few bases):
on the six benchmark cases this did better than ignoring such walks or handing the end to the fallback.

Fallback. Where no place's guide path reaches an anchor, candidate walks are enumerated instead, for each
anchor the end reaches within MAX_INTERIOR bp of interior (never through a single-copy unitig): the shortest
walk, and, when the end and that anchor's entering end each have exactly one place and the two face each
other on the same guide sequence, the walk whose interior length (bases strictly between the two anchors) is
closest to the guide's distance between the two places. With several places (an end inside a repeat family)
some unrelated anchor faces one of them by chance, and a walk of about any length can be found through the
repeat's tangle, so the distance is not evidence there. The shortest walk alone can cut through a repeat whose body the guide
spans; there is no length cutoff, since the assembled genome may have lost sequence the guide has. Each
window is scored as above against each place's guide stretch; an anchor's score is its best walk's, and the
end keeps its best anchor only if it scores above zero and beats the runner-up.

A join is made when both ends choose each other, and also when only one end chooses (one-sided), provided
the chosen end chose nothing itself, no other end chose it, the choice's window scores above zero (guide
sequence really spans the branch point) and no other anchor the end reaches scores above zero. With no second
end to agree, the one choice must be backed by the guide and unopposed. These two conditions were set after
inspecting the one-sided joins' errors on the benchmark cases (v9). The output is spelled from SPAdes contig sequences
(contigs.fasta, next to contigs.paths) and unitig sequences alone: no guide bases and no N. Contigs not
joined are output unchanged, so with no decisions the output is SPAdes' contigs; the one exception is a contig
whose whole unitig path a join's walk already spells, which is not output a second time. A contig SPAdes built
across a gap (';' in contigs.paths) is kept whole, as SPAdes wrote it: only its outer ends, which match its
first and last unitigs, take part in joins. Needs GraphAligner (env GRAPHALIGNER, default: the
cs466-graphaligner conda env).

usage: graph_resolve.py <graph.gfa> <contigs.paths> <guide.fa> <out-prefix>
"""
import sys, os, re, subprocess, statistics, collections, heapq
import mappy

FLANK, MIN_ANCHOR, MAX_INTERIOR, MIN_INTO_FLANK = 1000, 1000, 20000, 200
GRAPHALIGNER = os.environ.get('GRAPHALIGNER', os.path.expanduser('~/miniconda3/envs/cs466-graphaligner/bin/GraphAligner'))
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
rc = lambda s: s.translate(COMP)[::-1]
flip = lambda o: '-' if o == '+' else '+'


def load(gfa):
    seq, dp, succ, ovl = {}, {}, collections.defaultdict(set), {}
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
            ovl[((a, ao), (b, bo))] = ovl[((b, flip(bo)), (a, flip(ao)))] = ov
    return seq, dp, succ, ovl


def load_paths(fn):
    """Unitig path (oriented) of each SPAdes contig, across any ';' gaps."""
    nodes, name = collections.defaultdict(list), None
    for line in open(fn):
        line = line.strip()
        if line.startswith('NODE'):
            name = None if line.endswith("'") else line
        elif name:
            nodes[name] += [(x[:-1], x[-1]) for x in line.rstrip(';').split(',')]
    return dict(nodes)


def load_ends(fn):
    """First and last unitig (oriented) of each SPAdes contig path, across any ';' gaps."""
    return {n: (p[0], p[-1]) for n, p in load_paths(fn).items()}


def inside(p, walks):
    """True when unitig path p, read either way, lies within one of the walks (lists of oriented unitigs)."""
    q = [(u, flip(o)) for u, o in reversed(p)]
    return any(w[i:i + len(p)] in (p, q) for w in walks for i in range(len(w) - len(p) + 1))


def load_fasta(fn):
    out, name = {}, None
    for line in open(fn):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]; out[name] = []
        else:
            out[name].append(line)
    return {n: ''.join(s) for n, s in out.items()}


def oseq(seq, node):
    u, o = node
    return seq[u] if o == '+' else rc(seq[u])


def walks_from(start, succ, seq, out_of, start_of, single):
    """The shortest walk (lists of (node, orientation, overlap)) from anchor end `start` to the start
    of each anchor it reaches within MAX_INTERIOR bp of interior sequence."""
    heap, done, out = [(0, [(start[0], start[1], 0)])], set(), {}
    while heap:
        interior, path = heapq.heappop(heap)
        node = path[-1][:2]
        if node in done: continue
        done.add(node)
        for b, bo, ov in sorted(succ[out_of.get(node, node)]):
            if (b, bo) in start_of:
                out.setdefault(start_of[(b, bo)], path + [start_of[(b, bo)] + (ov,)])
            elif b not in single and interior + len(seq[b]) - ov <= MAX_INTERIOR:
                heapq.heappush(heap, (interior + len(seq[b]) - ov, path + [(b, bo, ov)]))
    return list(out.values())


def reach_from(start, succ, seq, out_of, start_of, single):
    """For anchor end `start`: every unitig node it reaches by walks_from's moves, with the set of interior
    lengths (sum of unitig length minus overlap) it is reached with, as a bitset (bit L set: length L)."""
    mask = (1 << (MAX_INTERIOR + 1)) - 1
    reach, new = collections.defaultdict(int), collections.defaultdict(int)
    todo = collections.deque([out_of[start]])
    new[out_of[start]] = 1  # length 0 at the end itself, removed below
    while todo:
        n = todo.popleft()
        dn = new.pop(n, 0)
        for b, bo, ov in succ[n]:
            if (b, bo) in start_of or b in single:
                continue
            add = (dn << (len(seq[b]) - ov)) & mask & ~reach[(b, bo)]
            if add:
                reach[(b, bo)] |= add
                if not new[(b, bo)]:
                    todo.append((b, bo))
                new[(b, bo)] |= add
    return reach


def closest_bit(bits, x):
    """The set bit of `bits` nearest to x (lower one on a tie), or None."""
    if not bits:
        return None
    for d in range(MAX_INTERIOR + 1):
        for v in (x - d, x + d):
            if 0 < v <= MAX_INTERIOR and bits >> v & 1:
                return v
    return None


def length_walk(start, t, want, reach, pred, seq, out_of, start_of):
    """The walk from anchor end `start` into anchor start unitig t whose interior (bases strictly between
    the two anchors: unitig lengths minus overlaps, minus the overlap into t) is closest to `want`."""
    s = out_of[start]
    best = None  # (distance to want, interior, predecessor of t, its reach length, overlap into t)
    for p, ov in sorted(pred[t]):
        if p == s:
            k = (abs(-ov - want), -ov, p, 0, ov)
        else:
            L = closest_bit(reach.get(p, 0), want + ov)
            if L is None:
                continue
            k = (abs(L - ov - want), L - ov, p, L, ov)
        if best is None or k < best:
            best = k
    if best is None:
        return None
    _, _, cur, L, ov = best
    path = [start_of[t] + (ov,)]
    while cur != s:
        c = len(seq[cur[0]])
        for q, ovq in sorted(pred[cur]):
            if q == s and L == c - ovq:
                path.append(cur + (ovq,)); cur = s; break
            if 0 < L - c + ovq and reach.get(q, 0) >> (L - c + ovq) & 1:
                path.append(cur + (ovq,)); cur, L = q, L - c + ovq; break
    path.append((start[0], start[1], 0))
    return path[::-1]


def spell(seq, walk, head=None, tail=None):
    s = oseq(seq, walk[0][:2])
    left = len(s) if head is None else min(head, len(s))
    s = s[len(s) - left:]
    for u, o, ov in walk[1:-1]:
        s += oseq(seq, (u, o))[ov:]
    last = oseq(seq, walk[-1][:2])[walk[-1][2]:]
    right = len(last) if tail is None else min(tail, len(last))
    return s + last[:right], left, right


def reverse(w):
    """Walk w read from its other end; each overlap stays with the link it belongs to."""
    return [(u, flip(o), w[i + 1][2] if i + 1 < len(w) else 0) for i, (u, o, _) in reversed(list(enumerate(w)))]


def make_joins(best):
    """Joins from each decided end's (walk, score, runner-up score): both ends chose each other, or one-sided
    (the chosen end chose nothing, nobody else chose it, score > 0 and runner-up 0). Keyed by end, both ends."""
    joins = {}
    for e, (w, s, s2) in best.items():
        back = (w[-1][0], flip(w[-1][1]))
        if back in best and best[back][0][-1][:2] == (e[0], flip(e[1])):
            joins[e] = (w, s, s2)
    claimed = collections.Counter((w[-1][0], flip(w[-1][1])) for w, _, _ in best.values())
    for e, (w, s, s2) in sorted(best.items()):
        back = (w[-1][0], flip(w[-1][1]))
        if back not in best and claimed[back] == 1 and back[0] != e[0] and s > 0 and s2 == 0:
            joins[e], joins[back] = (w, s, s2), (reverse(w), s, s2)
    return joins


def chain(start, joins, used):
    walk, cur = [(start[0], start[1], 0)], start
    used.add(start[0])
    while cur in joins and joins[cur][0][-1][0] not in used:
        walk += joins[cur][0][1:]
        cur = walk[-1][:2]
        used.add(cur[0])
    return walk, cur

def window_score(seq, w, s_guide):
    """Matching bases of walk w's window (FLANK bp of each anchor around the walk) aligned to the guide
    stretch s_guide (which starts at the end's place and runs in the walk's direction): on its strand,
    covering the branch point and reaching MIN_INTO_FLANK bp into the next anchor."""
    s, left, right = spell(seq, w, FLANK, FLANK)
    best = 0
    for h in mappy.Aligner(seq=s_guide, preset='asm20').map(s):
        if h.strand == 1 and h.q_st <= left and h.q_en >= len(s) - right + MIN_INTO_FLANK:
            best = max(best, h.mlen)
    return best


if __name__ == '__main__':
    gfa, paths_fn, guide, prefix = sys.argv[1:5]
    seq, dp, succ, ovl = load(gfa)
    longs = [u for u in seq if len(seq[u]) >= 10000] or [u for u in seq if len(seq[u]) >= MIN_ANCHOR]
    base = statistics.median(dp[u] for u in longs)
    single = {u for u in seq if len(seq[u]) >= MIN_ANCHOR and dp[u] < 1.5 * base}

    paths = load_ends(paths_fn)
    seq.update(load_fasta(os.path.join(os.path.dirname(paths_fn), 'contigs.fasta')))
    cov = {name: float(name.split('_cov_')[1]) for name in paths}
    longs = [n for n in paths if len(seq[n]) >= 10000] or [n for n in paths if len(seq[n]) >= MIN_ANCHOR]
    cbase = statistics.median(cov[n] for n in longs)
    anchors = {n for n in paths if len(seq[n]) >= MIN_ANCHOR and cov[n] < 1.5 * cbase}
    out_of, start_of = {}, {}
    for n in sorted(anchors):
        first, last = paths[n]
        out_of[(n, '+')], out_of[(n, '-')] = last, (first[0], flip(first[1]))
        start_of[first], start_of[(last[0], flip(last[1]))] = (n, '+'), (n, '-')
    ends = [(a, o) for a in sorted(anchors) for o in '+-']

    members, name = collections.defaultdict(set), None
    for line in open(paths_fn):
        line = line.strip()
        if line.startswith('NODE'): name = None if line.endswith("'") else line
        elif name in anchors: members[name] |= {x[:-1] for x in line.replace(';', ',').split(',') if x}
    ref = mappy.Aligner(guide, preset='asm20', n_threads=16)
    place = collections.defaultdict(list)  # anchor end -> every (guide sequence, g0, g1, guide stretch from the end)
    pos = collections.defaultdict(list)    # anchor end -> per place (guide sequence, guide coordinate of the end, +1/-1 walk direction)
    with open(f'{prefix}.stretches.fa', 'w') as fh:
        for a in sorted(anchors):
            L = len(seq[a])
            for o, (f0, f1) in (('+', (max(0, L - FLANK), L)), ('-', (0, min(FLANK, L)))):
                for h in ref.map(seq[a][f0:f1]):
                    if h.q_en - h.q_st < MIN_INTO_FLANK:
                        continue
                    n = h.q_en - h.q_st  # measured from the guide edge at the contig's end side
                    if (o == '+') == (h.strand == 1):
                        g0 = h.r_en - n; s = ref.seq(h.ctg, g0, g0 + n + MAX_INTERIOR)
                    else:
                        g0 = h.r_st; s = rc(ref.seq(h.ctg, max(0, g0 - MAX_INTERIOR), g0 + n))
                    fh.write(f'>{a}{o}|{len(place[(a, o)])}\n{s}\n')
                    place[(a, o)].append((h.ctg, g0, g0 + n, s))
                    pos[(a, o)].append((h.ctg, g0 + n, 1) if (o == '+') == (h.strand == 1) else (h.ctg, g0, -1))
    subprocess.run([GRAPHALIGNER, '-g', gfa, '-f', f'{prefix}.stretches.fa', '-a', f'{prefix}.stretches.gaf',
                    '-x', 'vg', '-t', '16'], check=True, capture_output=True)

    picks = collections.defaultdict(list)  # end -> (score, picked anchor end, walk) per guide walk that reaches an anchor
    for line in open(f'{prefix}.stretches.gaf'):
        f = line.split('\t')
        if int(f[2]) >= MIN_INTO_FLANK:
            continue
        q, k = f[0].rsplit('|', 1)
        e = (q[:-1], q[-1])
        s_guide = place[e][int(k)][3]
        nodes = [(u, '+' if d == '>' else '-') for d, u in re.findall(r'([<>])([^<>]+)', f[5])]
        s = out_of[e]
        if s not in nodes and (s[0], flip(s[1])) in nodes:
            nodes = [(u, flip(o)) for u, o in reversed(nodes)]
        if s not in nodes:
            continue
        walk, prev, last_start = [(e[0], e[1], 0)], s, None
        for node in nodes[nodes.index(s) + 1:]:
            if node in start_of:
                last_start = (node, len(walk), prev)
            if node[0] in single:
                if last_start and start_of[last_start[0]][0] != e[0] and node[0] in members[start_of[last_start[0]][0]]:
                    st, i, p = last_start
                    w = walk[:i] + [start_of[st] + (ovl[(p, st)],)]
                    picks[e].append((window_score(seq, w, s_guide), start_of[st], w))
                break
            walk.append((node[0], node[1], ovl[(prev, node)]))
            prev = node
    best = {}
    for e, ps in picks.items():
        ps.sort(key=lambda p: -p[0])
        if len(ps) == 1 or ps[0][0] > ps[1][0] or ps[0][1] == ps[1][1]:
            best[e] = (ps[0][2], ps[0][0], max([p[0] for p in ps if p[1] != ps[0][1]] or [0]))  # runner-up: best other anchor

    pred = collections.defaultdict(list)
    for a, nbrs in list(succ.items()):
        for b, bo, ov in nbrs:
            pred[(b, bo)].append((a, ov))
    entry = {v: k for k, v in start_of.items()}  # anchor entered in an orientation -> its start unitig
    cands = {e: walks_from(e, succ, seq, out_of, start_of, single) for e in ends if e not in picks}
    fallback = matched = 0
    with open(f'{prefix}.windows.fa', 'w') as fh:
        for e, ws in cands.items():
            routes, reach = {w[-1][:2]: [w] for w in ws}, None  # next anchor -> its candidate walks
            if len(pos.get(e, [])) == 1:
                (ctg, xend, d), = pos[e]
                for y, rs in routes.items():
                    py = pos.get((y[0], flip(y[1])), [])
                    if len(py) != 1:
                        continue
                    c, yend, dy = py[0]
                    if c != ctg or dy != -d or not -FLANK <= (yend - xend) * d <= MAX_INTERIOR:
                        continue
                    if reach is None:
                        reach = reach_from(e, succ, seq, out_of, start_of, single)
                    w = length_walk(e, entry[y], (yend - xend) * d, reach, pred, seq, out_of, start_of)
                    if w and w not in rs:
                        rs.append(w); matched += 1
            i = 0
            for rs in routes.values():
                for w in rs:
                    fh.write(f'>{e[0]}{e[1]}_{i}\n{spell(seq, w, FLANK, FLANK)[0]}\n'); i += 1
            scored = []  # (score, walk) of each next anchor's best walk
            for rs in routes.values():
                sc = [(max([window_score(seq, w, s_guide) for _, _, _, s_guide in place.get(e, [])] or [0]), k)
                      for k, w in enumerate(rs)]
                top, k = max(sc)
                scored.append((top, rs[k]))
            scored.sort(key=lambda x: -x[0])
            if scored and scored[0][0] > 0 and (len(scored) == 1 or scored[0][0] > scored[1][0]):
                best[e] = (scored[0][1], scored[0][0], scored[1][0] if len(scored) > 1 else 0)
                fallback += 1

    joins = make_joins(best)

    with open(f'{prefix}.joins.tsv', 'w') as fh:
        for (a, o), (w, s, s2) in sorted(joins.items()):
            fh.write(f"{a}\t{o}\t{w[-1][0]}\t{w[-1][1]}\t{s}\t{s2}\t{len(place[(a, o)])}\t{','.join(u + q for u, q, _ in w)}\n")

    used, out = set(), []
    for a, o in ends:
        if a not in used and (a, flip(o)) not in joins:
            out.append(chain((a, o), joins, used)[0])
    for a in sorted(anchors - used):  # every end joined: a circular chain
        if a in used: continue
        walk, cur = chain((a, '+'), joins, used)
        if cur in joins and joins[cur][0][-1][0] == a:
            walk += joins[cur][0][1:-1]
        out.append(walk)
    full = load_paths(paths_fn)  # a contig a join's walk spells is already in the output: not repeated on its own
    spelled = [[out_of[e]] + [(u, o) for u, o, _ in w[1:-1]] + [entry[w[-1][:2]]] for e, (w, _, _) in joins.items()]
    alone = [w for w in out if len(w) == 1 and inside(full[w[0][0]], spelled)]
    out = [w for w in out if not (len(w) == 1 and inside(full[w[0][0]], spelled))]
    leftovers = [n for n in paths if n not in anchors and not inside(full[n], spelled)]
    dropped = len(alone) + sum(1 for n in paths if n not in anchors) - len(leftovers)

    with open(f'{prefix}.fasta', 'w') as fh:
        for i, w in enumerate(out):
            s = spell(seq, w)[0] if len(w) > 1 else oseq(seq, w[0][:2])
            fh.write(f'>walk_{i} nodes={len(w)}\n{s}\n')
        for n in leftovers:
            fh.write(f'>{n}\n{seq[n]}\n')
    with open(f'{prefix}.anchors.fa', 'w') as fh:
        for a in sorted(anchors): fh.write(f'>{a}\n{seq[a]}\n')

    print(f'single-copy contig coverage {cbase:.2f}; anchor contigs {len(anchors)}; anchor ends {len(ends)}')
    print(f'anchor ends with a guide place {len(place)} of {len(ends)}; places {sum(map(len, place.values()))}')
    print(f'ends decided by the guide walk {len(best) - fallback}; ends decided by the fallback {fallback}')
    print(f'fallback walks matched to a guide distance {matched}')
    one_sided = sum(1 for e, (w, _, _) in joins.items() if e in best and (w[-1][0], flip(w[-1][1])) not in best)
    print(f'decided ends {len(best)}; joins {len(joins) // 2} ({one_sided} of them one-sided)')
    print(f'output sequences {len(out) + len(leftovers)} ({len(out)} anchor walks, {len(leftovers)} other contigs unchanged)')
    print(f'contigs spelled inside a join walk, not output again {dropped} ({len(alone)} of them anchors)')
