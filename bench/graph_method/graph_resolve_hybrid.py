"""graph_resolve.py with the guide aligned to the graph first, and graph_resolve.py's own decision as the fallback.

Where no place's guide alignment reaches an anchor, the end is decided exactly as in graph_resolve.py
(shortest walk per candidate, windows scored at the end's places). Otherwise as follows.

Anchors, places and the both-ends rule are as in graph_resolve.py. For each place of an anchor end in the
guide, the guide stretch that starts at the end and runs MAX_INTERIOR bp onward is aligned to the assembly
graph with GraphAligner; only an alignment starting within MIN_INTO_FLANK bp of the stretch's start counts. The alignment path is read from the end's last unitig outward up to the first
single-copy unitig it enters (>= MIN_ANCHOR bp, depth < 1.5 x single-copy depth). That unitig must lie in
the anchor whose start unitig the path passed last; the walk is the path up to that start, and that anchor
is the place's pick, scored as in graph_resolve.py (the window of FLANK bp of each anchor around the walk,
aligned at the place). Repeat unitigs, including anchors' end unitigs, never stop the path. A place whose
path enters no anchor this way picks nothing. RULE (argv 5) combines an end's places: "agree" decides
only if every place that picks agrees, "best" takes the place with the highest score if it beats the
runner-up or both pick the same anchor. The walk
taken from the guide is spelled from graph sequence only: no guide bases, no N.

usage: graph_resolve_hybrid.py <graph.gfa> <contigs.paths> <guide.fa> <out-prefix> [agree|best]   (or env ALIGN_RULE)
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

    RULE = sys.argv[5] if len(sys.argv) > 5 else os.environ.get('ALIGN_RULE', 'agree')
    members, name = collections.defaultdict(set), None
    for line in open(paths_fn):
        line = line.strip()
        if line.startswith('NODE'): name = None if line.endswith("'") else line
        elif name in anchors: members[name] |= {x[:-1] for x in line.replace(';', ',').split(',') if x}
    ref = mappy.Aligner(guide, preset='asm20', n_threads=16)
    nplace, stretch = collections.Counter(), {}
    with open(f'{prefix}.stretches.fa', 'w') as fh:
        for a in sorted(anchors):
            L = len(seq[a])
            for o, (f0, f1) in (('+', (max(0, L - FLANK), L)), ('-', (0, min(FLANK, L)))):
                for h in ref.map(seq[a][f0:f1]):
                    if h.q_en - h.q_st < MIN_INTO_FLANK:
                        continue
                    n = h.q_en - h.q_st
                    if (o == '+') == (h.strand == 1):
                        g0 = h.r_en - n; s = ref.seq(h.ctg, g0, g0 + n + MAX_INTERIOR)
                    else:
                        g0 = h.r_st; s = rc(ref.seq(h.ctg, max(0, g0 - MAX_INTERIOR), g0 + n))
                    fh.write(f'>{a}{o}|{nplace[(a, o)]}\n{s}\n')
                    stretch[f'{a}{o}|{nplace[(a, o)]}'] = (s, n)
                    nplace[(a, o)] += 1
    subprocess.run([GRAPHALIGNER, '-g', gfa, '-f', f'{prefix}.stretches.fa', '-a', f'{prefix}.stretches.gaf',
                    '-x', 'vg', '-t', '16'], check=True, capture_output=True)
    def window_score(w, s_guide, n):
        """graph_resolve.py's score at one place: matching bases of the window (FLANK of each anchor around the
        walk) aligned to the guide stretch, reaching MIN_INTO_FLANK into both flanks and overlapping the place."""
        s, left, right = spell(seq, w, FLANK, FLANK)
        best = 0
        for h in mappy.Aligner(seq=s_guide, preset='asm20').map(s):
            if (h.q_st <= left - MIN_INTO_FLANK and h.q_en >= len(s) - right + MIN_INTO_FLANK
                    and min(n, h.r_en) - max(0, h.r_st) >= MIN_INTO_FLANK):
                best = max(best, h.mlen)
        return best
    picks = collections.defaultdict(list)  # end -> (window score, picked anchor end, walk) per place
    for line in open(f'{prefix}.stretches.gaf'):
        f = line.split('\t')
        if int(f[2]) >= MIN_INTO_FLANK:  # only the alignment that starts in the end itself; later parts of the stretch align elsewhere
            continue
        q = f[0].rsplit('|', 1)[0]
        e = (q[:-1], q[-1])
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
                    picks[e].append((window_score(w, *stretch[f[0]]), start_of[st], w))
                break
            walk.append((node[0], node[1], ovl[(prev, node)]))
            prev = node
    best = {}
    for e, ps in picks.items():
        ps.sort(key=lambda p: -p[0])
        if RULE == 'agree' and len({t for _, t, _ in ps}) == 1:
            best[e] = (ps[0][2], ps[0][0], 0)
        elif RULE == 'best' and (len(ps) == 1 or ps[0][0] > ps[1][0] or ps[0][1] == ps[1][1]):
            best[e] = (ps[0][2], ps[0][0], ps[1][0] if len(ps) > 1 else 0)

    cands = {e: walks_from(e, succ, seq, out_of, start_of, single) for e in ends}
    with open(f'{prefix}.windows.fa', 'w') as fh:
        wseq = {}
        for e, ws in cands.items():
            for i, w in enumerate(ws):
                wseq[(e, i)] = spell(seq, w, FLANK, FLANK)
                fh.write(f'>{e[0]}{e[1]}_{i}\n{wseq[(e, i)][0]}\n')
    score = collections.Counter()
    place = collections.defaultdict(list)  # anchor end -> every (guide sequence, g0, g1) where its last FLANK bp align
    for a in sorted(anchors):
        L = len(seq[a])
        for o, (f0, f1) in (('+', (max(0, L - FLANK), L)), ('-', (0, min(FLANK, L)))):
            for h in ref.map(seq[a][f0:f1]):
                if h.q_en - h.q_st < MIN_INTO_FLANK:
                    continue
                n = h.q_en - h.q_st  # measured from the guide edge at the contig's end side
                g0 = h.r_en - n if (o == '+') == (h.strand == 1) else h.r_st
                place[(a, o)].append((h.ctg, g0, g0 + n))
    for e, ws in cands.items():
        pad = max([len(wseq[(e, i)][0]) for i in range(len(ws))] or [0]) + MAX_INTERIOR
        for ctg, g0, g1 in place.get(e, []):
            r0 = max(0, g0 - pad)
            local = mappy.Aligner(seq=ref.seq(ctg, r0, g1 + pad), preset='asm20')
            for i in range(len(ws)):
                s, left, right = wseq[(e, i)]
                for h in local.map(s):
                    if (h.q_st <= left - MIN_INTO_FLANK and h.q_en >= len(s) - right + MIN_INTO_FLANK
                            and min(g1, r0 + h.r_en) - max(g0, r0 + h.r_st) >= MIN_INTO_FLANK):
                        score[(e, i)] = max(score[(e, i)], h.mlen)

    best5 = {}  # graph_resolve.py's decision, used only where no guide alignment reaches an anchor
    for e, ws in cands.items():
        ranked = sorted(((score[(e, i)], i) for i in range(len(ws))), reverse=True)
        if ranked and ranked[0][0] > 0 and (len(ranked) == 1 or ranked[0][0] > ranked[1][0]):
            best5[e] = (ws[ranked[0][1]], ranked[0][0], ranked[1][0] if len(ranked) > 1 else 0)

    fallback = 0
    for e in ends:
        if e not in picks and e in best5:
            best[e] = best5[e]; fallback += 1

    joins = {}
    for e, (w, s, s2) in best.items():
        back = (w[-1][0], flip(w[-1][1]))
        if back in best and best[back][0][-1][:2] == (e[0], flip(e[1])):
            joins[e] = (w, s, s2)

    with open(f'{prefix}.joins.tsv', 'w') as fh:
        for (a, o), (w, s, s2) in sorted(joins.items()):
            fh.write(f"{a}\t{o}\t{w[-1][0]}\t{w[-1][1]}\t{s}\t{s2}\t{nplace[(a, o)]}\t{','.join(u + q for u, q, _ in w)}\n")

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
    print(f'anchor ends with a guide place {len(nplace)} of {len(ends)}; places {sum(nplace.values())}; '
          f'ends whose guide path reaches an anchor {len(picks)}; rule {RULE}; ends decided by the fallback {fallback}')
    print(f'decided ends {len(best)}; reciprocal joins {len(joins) // 2}')
    print(f'output sequences {len(out) + len(leftovers)} ({len(out)} anchor walks, {len(leftovers)} other contigs unchanged)')
