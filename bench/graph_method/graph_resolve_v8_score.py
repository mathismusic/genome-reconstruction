"""VARIANT of scripts/graph_resolve.py v7 (fallback choice). Env FALLBACK_FILTER=1: a fallback candidate counts only if
the next anchor's end facing X has a place on the same guide sequence, facing back at one of X's places, between
-FLANK and MAX_INTERIOR bp downstream of it. FALLBACK_FILTER=unique: the same, and X's end must have exactly one
place (else it gets no fallback candidates). FALLBACK_FILTER=unique_else_v7: the filter only for ends with exactly one
place; other ends keep v7's unfiltered fallback. Env FALLBACK_SCORE=Y: the fallback scores a window by the matching
letters of its best counting alignment that lie in the next anchor's part (default: all matching letters).

Resolve the branch points left by SPAdes with a guide genome.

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

Fallback. Where no place's guide path reaches an anchor, candidate walks are enumerated instead: the
shortest walk from the end to the start of each anchor it reaches within MAX_INTERIOR bp of interior, never
through a single-copy unitig. Each window is scored as above against each place's guide stretch; the end
keeps its best walk only if it scores above zero and beats the runner-up.

A join is made only when both ends choose each other. The output is spelled from SPAdes contig sequences
(contigs.fasta, next to contigs.paths) and unitig sequences alone: no guide bases and no N. Contigs not
joined are output unchanged, so with no decisions the output is SPAdes' contigs. A contig SPAdes built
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


def load_ends(fn):
    """First and last unitig (oriented) of each SPAdes contig path, across any ';' gaps."""
    nodes, name = collections.defaultdict(list), None
    for line in open(fn):
        line = line.strip()
        if line.startswith('NODE'):
            name = None if line.endswith("'") else line
        elif name:
            nodes[name] += [(x[:-1], x[-1]) for x in line.rstrip(';').split(',')]
    return {n: (p[0], p[-1]) for n, p in nodes.items()}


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

def y_matches(h, ylo):
    m, q = 0, h.q_st
    for op, arg in re.findall(r'([:*+\-])([0-9]+|[a-z]+)', h.cs):
        if op == ':':
            m += max(0, q + int(arg) - max(q, ylo)); q += int(arg)
        elif op == '*': q += 1
        elif op == '+': q += len(arg)
    return m


def window_score(seq, w, s_guide, inside_y=False):
    """Matching bases of walk w's window (FLANK bp of each anchor around the walk) aligned to the guide
    stretch s_guide (which starts at the end's place and runs in the walk's direction): on its strand,
    covering the branch point and reaching MIN_INTO_FLANK bp into the next anchor."""
    s, left, right = spell(seq, w, FLANK, FLANK)
    best = 0
    for h in mappy.Aligner(seq=s_guide, preset='asm20').map(s, cs=inside_y):
        if h.strand == 1 and h.q_st <= left and h.q_en >= len(s) - right + MIN_INTO_FLANK:
            best = max(best, y_matches(h, len(s) - right) if inside_y else h.mlen)
    return best


def faces(place, x, y):
    for cx, x0, x1, dx, _ in place.get(x, []):
        for cy, y0, y1, dy, _ in place.get(y, []):
            if cx == cy and dy == -dx and -FLANK <= (y0 - x1 if dx == 1 else x0 - y1) <= MAX_INTERIOR:
                return True
    return False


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
    place = collections.defaultdict(list)  # anchor end -> every (guide sequence, g0, g1, direction leaving the end, guide stretch from the end)
    with open(f'{prefix}.stretches.fa', 'w') as fh:
        for a in sorted(anchors):
            L = len(seq[a])
            for o, (f0, f1) in (('+', (max(0, L - FLANK), L)), ('-', (0, min(FLANK, L)))):
                for h in ref.map(seq[a][f0:f1]):
                    if h.q_en - h.q_st < MIN_INTO_FLANK:
                        continue
                    n = h.q_en - h.q_st  # measured from the guide edge at the contig's end side
                    if (o == '+') == (h.strand == 1):
                        g0 = h.r_en - n; s = ref.seq(h.ctg, g0, g0 + n + MAX_INTERIOR); d = 1
                    else:
                        g0 = h.r_st; s = rc(ref.seq(h.ctg, max(0, g0 - MAX_INTERIOR), g0 + n)); d = -1
                    fh.write(f'>{a}{o}|{len(place[(a, o)])}\n{s}\n')
                    place[(a, o)].append((h.ctg, g0, g0 + n, d, s))
    subprocess.run([GRAPHALIGNER, '-g', gfa, '-f', f'{prefix}.stretches.fa', '-a', f'{prefix}.stretches.gaf',
                    '-x', 'vg', '-t', '16'], check=True, capture_output=True)

    picks = collections.defaultdict(list)  # end -> (score, picked anchor end, walk) per guide walk that reaches an anchor
    for line in open(f'{prefix}.stretches.gaf'):
        f = line.split('\t')
        if int(f[2]) >= MIN_INTO_FLANK:
            continue
        q, k = f[0].rsplit('|', 1)
        e = (q[:-1], q[-1])
        s_guide = place[e][int(k)][4]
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
            best[e] = (ps[0][2], ps[0][0], ps[1][0] if len(ps) > 1 else 0)

    cands = {e: walks_from(e, succ, seq, out_of, start_of, single) for e in ends if e not in picks}
    fallback = 0
    with open(f'{prefix}.windows.fa', 'w') as fh:
        for e, ws in cands.items():
            mode = os.environ.get('FALLBACK_FILTER', '0')
            if mode == '1' or (mode in ('unique', 'unique_else_v7') and len(place.get(e, [])) == 1):
                ws = [w for w in ws if faces(place, e, (w[-1][0], flip(w[-1][1])))]
            elif mode == 'unique':
                ws = []
            for i, w in enumerate(ws):
                fh.write(f'>{e[0]}{e[1]}_{i}\n{spell(seq, w, FLANK, FLANK)[0]}\n')
            score = [max([window_score(seq, w, pl[4], os.environ.get('FALLBACK_SCORE') == 'Y') for pl in place.get(e, [])] or [0]) for w in ws]
            ranked = sorted(((score[i], i) for i in range(len(ws))), reverse=True)
            if ranked and ranked[0][0] > 0 and (len(ranked) == 1 or ranked[0][0] > ranked[1][0]):
                best[e] = (ws[ranked[0][1]], ranked[0][0], ranked[1][0] if len(ranked) > 1 else 0)
                fallback += 1

    joins = {}
    for e, (w, s, s2) in best.items():
        back = (w[-1][0], flip(w[-1][1]))
        if back in best and best[back][0][-1][:2] == (e[0], flip(e[1])):
            joins[e] = (w, s, s2)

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
    leftovers = [n for n in paths if n not in anchors]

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
    print(f'decided ends {len(best)}; reciprocal joins {len(joins) // 2}')
    print(f'output sequences {len(out) + len(leftovers)} ({len(out)} anchor walks, {len(leftovers)} other contigs unchanged)')
