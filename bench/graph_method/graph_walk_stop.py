"""graph_walk.py plus a stop rule: at a fork every way in the graph is scored, including ways with no copy
left. The walk goes on only if the best way scores > 0, beats the runner-up, and has a copy left; otherwise
it stops there (logged in <prefix>.stops.tsv) instead of guessing. SPAdes contigs are whole units: a walk
enters a contig only at one of its two ends and takes all of it, so a fork chooses among the next contigs
(or unitigs that belong to no contig); only the alignment look-ahead reads into a contig. A unitig's copy count is at least the
number of times SPAdes' contigs use it, so read depth never forces a SPAdes contig to be broken.

Walk the assembly graph; at every fork, take the way on whose sequence aligns best to the full guide
genome across the fork. SPAdes contigs are kept as they are: entering a contig at its first unitig, the
walk takes the whole contig (as in contigs.fasta) and decides nothing inside it, provided every unitig
in it still has a copy left; otherwise it steps into that unitig alone, so no sequence is walked more
often than its copy count allows. Elsewhere it steps unitig by unitig. Walks are extended until they cannot go on, so the output is complete walks.

Alignment: minimap2's index of the whole guide, through mappy: base-level alignment with mismatches and
gaps, not exact k-mer matching. An alignment's score is +1 per matching base and -1 per mismatched,
inserted or deleted base (matches minus edit distance), so guide sequence the walk skips counts
against it. A candidate's score is the best alignment score over all concatenations of a suffix of the walk before the fork with a prefix of the sequence after it, each side
at least SIDE bp. One alignment computes that maximum: a local alignment of (last CAP bp before + first
CAP bp after) that covers at least SIDE bp on each side of the fork is one such concatenation, its start
and end choosing the suffix and the prefix, so the best of them is the best concatenation (up to
minimap2's search heuristics). CAP only bounds the search; decisions where a winning alignment reaches
a CAP boundary are counted. The highest score wins; when the top scores tie, the way with the most
copies left is taken and the decision is logged as a tie.

Copies: each unitig may be walked as many times as it occurs in the genome, estimated from read depth
(depth / single-copy depth, rounded, at least 1); taking a contig uses one copy of each of its unitigs.
When a walk stops, the next starts from the longest single-copy contig all of whose unitigs have a copy
left, then any such contig, then any unitig with a copy left, of at least MIN_START bp.

usage: graph_walk.py <graph.gfa> <contigs.paths> <guide.fa> <out-prefix>   (contigs.fasta beside contigs.paths)
"""
import sys, os, statistics, collections
import mappy

SIDE, CAP, MIN_START = 100, 20000, 500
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


def load_paths(fn):
    """Unitigs (oriented) of each SPAdes contig, across any ';' gaps."""
    nodes, name = collections.defaultdict(list), None
    for line in open(fn):
        line = line.strip()
        if line.startswith('NODE'):
            name = None if line.endswith("'") else line
        elif name:
            nodes[name] += [(x[:-1], x[-1]) for x in line.rstrip(';').split(',')]
    return dict(nodes)


def load_fasta(fn):
    out, name = {}, None
    for line in open(fn):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]; out[name] = []
        else:
            out[name].append(line)
    return {n: ''.join(s) for n, s in out.items()}


def oseq(node):
    u, o = node
    return seq[u] if o == '+' else rc(seq[u])


def allowed_ways(node):
    """Ways into the start of a contig, or into a unitig that belongs to no contig; never into a contig's middle."""
    return [(b, bo, ov) for b, bo, ov in sorted(succ[node]) if (b, bo) in enter or b not in in_contig]


def has_copy(b, bo):
    return free([u for u, _ in paths[enter[(b, bo)][0]]]) if (b, bo) in enter else budget[b] > 0


def open_ways(node):
    return [w for w in allowed_ways(node) if has_copy(w[0], w[1])]


def free(units):
    return all(budget[u] >= c for u, c in collections.Counter(units).items())


def take(b, bo, ov):
    """Stepping into (b, bo): the sequence appended, the node the walk is left at, the unitigs used."""
    if (b, bo) in enter:
        n, o, last = enter[(b, bo)]
        return (cseq[n] if o == '+' else rc(cseq[n]))[ov:], last, [u for u, _ in paths[n]]
    return oseq((b, bo))[ov:], (b, bo), [b]


def ahead(way):
    s, node, _ = take(*way)
    while len(s) < CAP:
        nxt = open_ways(node)
        if len(nxt) != 1: break
        t, node, _ = take(*nxt[0])
        s += t
    return s[:CAP]


def score(before, after):
    j, best, at_cap = len(before), 0, False
    for h in aligner.map(before + after):
        if h.q_st <= j - SIDE and h.q_en >= j + min(SIDE, len(after)) and h.mlen - h.NM > best:
            best = h.mlen - h.NM
            at_cap = (h.q_st == 0 and j == CAP) or (h.q_en == j + len(after) and len(after) == CAP)
    return best, at_cap


def extend(node, s, walk_id, direction):
    """Extend from oriented node, the walk so far spelling s, until no way on is left."""
    while True:
        ways = allowed_ways(node)
        if not ways: return s
        way = ways[0]
        if len(ways) == 1 and not has_copy(way[0], way[1]): return s
        if len(ways) > 1:
            before = s[-CAP:]
            cands = []
            for w in ways:
                a = ahead(w)
                sc, at_cap = score(before, a)
                cands.append((sc, int(has_copy(w[0], w[1])), w, a, at_cap))
            ranked = sorted(cands, key=lambda c: c[0], reverse=True)
            tie = ranked[0][0] == ranked[1][0]
            reason = 'no_match' if ranked[0][0] == 0 else 'tie' if tie else 'no_copy' if ranked[0][1] <= 0 else None
            if reason:
                stops.append((walk_id, direction, len(s), reason,
                              ';'.join(f'{c[2][0]}{c[2][1]}:{c[0]}:{c[1]}' for c in ranked)))
                return s
            d = len(decisions)
            decisions.append((walk_id, direction, len(s), tie, ranked[0][0], ranked[0][4],
                              ';'.join(f'{c[2][0]}{c[2][1]}:{c[0]}' for c in ranked)))
            for i, c in enumerate(ranked):
                qfa.write(f'>d{d}_c{i}_j{len(before)}\n{before + c[3]}\n')
            way = ranked[0][2]
        t, node, used = take(*way)
        for u in used: budget[u] -= 1
        s += t


gfa, paths_fn, guide, prefix = sys.argv[1:5]
seq, dp, succ = load(gfa)
paths = load_paths(paths_fn)
cseq = load_fasta(os.path.join(os.path.dirname(paths_fn), 'contigs.fasta'))
enter = {}
for n, p in paths.items():
    enter[p[0]] = (n, '+', p[-1])
    enter[(p[-1][0], flip(p[-1][1]))] = (n, '-', (p[0][0], flip(p[0][1])))
longs = [u for u in seq if len(seq[u]) >= 10000] or [u for u in seq if len(seq[u]) >= 1000]
base = statistics.median(dp[u] for u in longs)
copies = {u: max(1, round(dp[u] / base)) for u in seq}
uses = collections.Counter(u for p in paths.values() for u, _ in p)
copies = {u: max(c, uses[u]) for u, c in copies.items()}  # every SPAdes contig can be taken whole once
budget = dict(copies)
in_contig = {u for p in paths.values() for u, _ in p}
ccov = {n: float(n.split('_cov_')[1]) for n in paths}
clong = [n for n in paths if len(cseq[n]) >= 10000] or [n for n in paths if len(cseq[n]) >= 1000]
cbase = statistics.median(ccov[n] for n in clong)
aligner = mappy.Aligner(guide, preset='asm20', n_threads=8)

decisions, walks, stops = [], [], []
qfa = open(f'{prefix}.decisions.fa', 'w')
while True:
    left = [n for n in paths if free([u for u, _ in paths[n]]) and len(cseq[n]) >= MIN_START]
    if left:
        n = max(left, key=lambda n: (round(ccov[n] / cbase) <= 1, len(cseq[n]), n))
        s0, first, last, used = cseq[n], paths[n][0], paths[n][-1], [u for u, _ in paths[n]]
    else:
        left = [u for u in seq if u not in in_contig and budget[u] > 0 and len(seq[u]) >= MIN_START]
        if not left: break
        u = max(left, key=lambda u: (copies[u] == 1, len(seq[u]), u))
        s0, first, last, used = seq[u], (u, '+'), (u, '+'), [u]
    for u in used: budget[u] -= 1
    w = len(walks)
    fwd = extend(last, s0, w, 'fwd')
    back = extend((first[0], flip(first[1])), rc(s0), w, 'back')
    walks.append(rc(back) + fwd[len(s0):])
qfa.close()

with open(f'{prefix}.fasta', 'w') as fh:
    for i, s in enumerate(walks):
        fh.write(f'>walk_{i} len={len(s)}\n{s}\n')
with open(f'{prefix}.decisions.tsv', 'w') as fh:
    fh.write('decision\twalk\tdirection\tpos\ttie\tbest_score\tat_cap\tcandidates(node:score, chosen first)\n')
    for i, row in enumerate(decisions):
        fh.write('\t'.join(map(str, (i,) + row)) + '\n')

with open(f'{prefix}.stops.tsv', 'w') as fh:
    fh.write('walk\tdirection\tpos\treason\tcandidates(node:score:copies_left, best first)\n')
    for row in stops: fh.write('\t'.join(map(str, row)) + '\n')
print('stops ' + ' '.join(f'{k}={v}' for k, v in sorted(collections.Counter(r[3] for r in stops).items())))
print(f'unitigs in no contig: {len(set(seq) - in_contig)}')
ties = sum(r[3] for r in decisions)
print(f'single-copy depth {base:.2f}; unitigs {len(seq)}; contigs {len(paths)}; '
      f'unitig copies walked {sum(copies.values()) - sum(budget.values())} of {sum(copies.values())}; '
      f'overspent unitigs {sum(b < 0 for b in budget.values())}')
print(f'walks {len(walks)}; total {sum(map(len, walks))} bp; longest {max(map(len, walks))} bp')
print(f'fork decisions {len(decisions)}: decided by score {len(decisions) - ties}, ties {ties} '
      f'(all-zero {sum(r[3] and r[4] == 0 for r in decisions)}); winner reached CAP {sum(r[5] for r in decisions)}')
