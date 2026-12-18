"""Per-join verdict and guide evidence for any method's joins (graph_resolve.py or gaf_joins.py output).

Verdict (v2). Each anchor END is placed on the truth by its own terminal FLANK bp (mappy asm5; hits primary,
mapq >= 20, >= MIN_INTO_FLANK bp), not by the whole contig, so a chimeric contig cannot drag its end to the
wrong place. A split alignment gives several primary hits: the end is placed by the hit nearest the contig
end, extrapolated to the end. A join A->B is correct when, walking along the truth from A's leaving end in the
direction it leaves, the first placed end met is B's entering end, facing back. Ends of other anchors are
skipped when the anchor's whole unitig path is spelled inside the join's walk (path containment, not name).
Ends up to TOL = (largest graph overlap + 25) bp behind A's end still count as ahead, since adjacent contigs
overlap by up to k bp. An anchor with an unplaced end can still sit between A and B: if its whole-contig
hit lies there by more than TOL, the join is 'wrong' too. If either end of the join is not placed, the
verdict is 'unplaced'.

Walk. graph_resolve's two ends of a join pick their walks independently, and the output spells the direction
its chain() follows; that chaining is replayed here and the output direction is the one scored. The other
direction's interior is recorded, and the join is flagged when the two walks differ.

Evidence. It is one yardstick for every method. The join's window is spelled from its walk: A's last FLANK bp,
the interior, then B's first FLANK bp. graph_resolve_v8.spell does the spelling, and A's part includes the
k bp A shares with the next unitig. The window is aligned to the whole guide (mappy asm20). The classes:
  spanning     one alignment covers >= MIN_INTO_FLANK bp of each anchor's own sequence in the window
  places_only  not spanning, but each end has exactly one place and the two face each other on one guide
               sequence within [-FLANK, MAX_INTERIOR] (places as in graph_resolve_v8's place loop: asm20,
               every hit >= MIN_INTO_FLANK bp)
  none         neither
The guide gap and the walk interior are recorded for places_only joins, with no threshold on them.

Fill. The verdict checks only which anchor follows which, so the window is also aligned to the truth (asm5).
The fill hit must cover the whole window (to within END_SLACK bp at each end) and, when A's end is placed,
sit where A's end is (within END_SLACK + 100 bp, same truth sequence), so a paralog cannot stand in for a
locus whose own alignment is split. The length error is max(|net|, largest indel), net = reference span
minus query span of that hit (the quantity len_check.py measures). Classes use QUAST's thresholds
(local_misassembly_min_length 200, extensive-mis-size 1000), so they map onto its counts:
  ok          length error < 200
  local       200-999
  relocation  >= 1000
  broken      no such hit (wrong partner, or an error the aligner splits)
An anchor end that is itself a repeat can align, with the interior, to a copy at the true junction even when
the walk is too short; requiring the whole window prevents that. The interior identity (window bases between
the two anchors' parts, largest indel excluded) is recorded, not judged.

usage: score_graph_joins_v2.py <truth.fa> <prefix of joins output> <circular: 0|1> <graph.gfa> <contigs.paths> <guide.fa>
Writes <prefix>.score_v2.tsv (one row per join) and prints the verdict-by-evidence table.
"""
import sys, os, re, collections
import mappy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_resolve_v8 import load, load_fasta, spell, flip, FLANK, MAX_INTERIOR, MIN_INTO_FLANK

END_SLACK, LOCAL, RELOCATION = 100, 200, 1000

truth_fn, prefix, circular, gfa, paths_fn, guide_fn = sys.argv[1:7]
circular = circular == '1'
seq, _, _, ovl = load(gfa)
TOL = max(ovl.values()) + 25
seq.update(load_fasta(os.path.join(os.path.dirname(paths_fn), 'contigs.fasta')))
anchors = set(load_fasta(f'{prefix}.anchors.fa'))
upath, name = collections.defaultdict(list), None
for line in open(paths_fn):
    line = line.strip()
    if line.startswith('NODE'): name = None if line.endswith("'") else line
    elif name: upath[name] += [(x[:-1], x[-1]) for x in line.replace(';', ',').split(',') if x]
out_of = {}
for n in anchors:
    out_of[(n, '+')], out_of[(n, '-')] = upath[n][-1], (upath[n][0][0], flip(upath[n][0][1]))


def end_seq(a, o):
    L = len(seq[a])
    return seq[a][max(0, L - FLANK):] if o == '+' else seq[a][:min(FLANK, L)]


def guide_places(a, o):
    out = []
    for h in guide.map(end_seq(a, o)):
        if h.q_en - h.q_st >= MIN_INTO_FLANK:
            d = 1 if (o == '+') == (h.strand == 1) else -1
            out.append((h.ctg, h.r_en if d == 1 else h.r_st, d))
    return out


def truth_place(a, o):
    s = end_seq(a, o)
    hs = [h for h in truth.map(s) if h.is_primary and h.mapq >= 20 and h.q_en - h.q_st >= MIN_INTO_FLANK]
    if not hs: return None
    h = max(hs, key=lambda h: h.q_en) if o == '+' else min(hs, key=lambda h: h.q_st)
    d = 1 if (o == '+') == (h.strand == 1) else -1
    if o == '+': x = h.r_en + (len(s) - h.q_en) if h.strand == 1 else h.r_st - (len(s) - h.q_en)
    else: x = h.r_st - h.q_st if h.strand == 1 else h.r_en + h.q_st
    return h.ctg, x, d


def build_walk(a, ao, b, bo, walk_str):
    nodes = [(x[:-1], x[-1]) for x in walk_str.split(',')][1:-1]
    yin = out_of[(b, flip(bo))]
    full = [out_of[(a, ao)]] + nodes + [(yin[0], flip(yin[1]))]
    w = [(a, ao, 0)] + [(u, o, ovl[(p, (u, o))]) for p, (u, o) in zip(full, full[1:])]
    w[-1] = (b, bo, w[-1][2])
    return w, full


jw = {}  # anchor end -> (next anchor, its orientation, walk) as written in joins.tsv
for line in open(f'{prefix}.joins.tsv'):
    f = line.rstrip('\n').split('\t')
    jw[(f[0], f[1])] = (f[2], f[3], f[7])
used, in_output = set(), set()  # replay of graph_resolve's chain(): which direction of each join is spelled


def follow(cur):
    used.add(cur[0])
    while cur in jw and jw[cur][0] not in used:
        in_output.add(cur); cur = jw[cur][:2]; used.add(cur[0])
    return cur


for a in sorted(anchors):
    for o in '+-':
        if a not in used and (a, flip(o)) not in jw: follow((a, o))
for a in sorted(anchors):
    if a in used: continue
    cur = follow((a, '+'))
    if cur in jw and jw[cur][0] == a: in_output.add(cur)

truth = mappy.Aligner(truth_fn, preset='asm5', n_threads=16)
tlen = {n: len(s) for n, s, _ in mappy.fastx_read(truth_fn)}
tpos = {(n, o): p for n in anchors for o in '+-' for p in [truth_place(n, o)] if p}
body = {}  # whole-contig truth hit of each anchor with an unplaced end: (sequence, start, end)
for n in {n for n in anchors for o in '+-' if (n, o) not in tpos}:
    hs = [h for h in truth.map(seq[n]) if h.is_primary and h.mapq >= 20]
    if hs:
        h = max(hs, key=lambda h: h.q_en - h.q_st)
        body[n] = (h.ctg, h.r_st, h.r_en)


def interior_identity(h, qa, qb):
    """Identity of hit h over query [qa, qb) from its cs tag, the largest indel left out."""
    m = x = 0
    gaps, q = [], h.q_st
    for op, arg in re.findall(r'([:*+\-])([0-9]+|[a-z]+)', h.cs):
        if op == ':':
            n = int(arg); m += max(0, min(q + n, qb) - max(q, qa)); q += n
        elif op == '*':
            x += qa <= q < qb; q += 1
        elif op == '+':
            if qa <= q < qb: gaps.append(len(arg))
            q += len(arg)
        elif qa <= q <= qb:
            gaps.append(len(arg))
    if gaps: gaps.remove(max(gaps))
    tot = m + x + sum(gaps)
    return round(m / tot, 4) if tot else ''


def fill_check(s, left, right, near):
    """(class, net, largest indel, interior identity) of window s against the truth; near = A's end on the truth."""
    best = None
    for h in truth.map(s, cs=True):
        if h.q_st > END_SLACK or h.q_en < len(s) - END_SLACK: continue
        at = h.r_st + (left - h.q_st) if h.strand == 1 else h.r_en - (left - h.q_st)
        if near and (h.ctg != near[0] or abs(at - near[1]) > END_SLACK + 100): continue
        if best is None or h.mlen > best.mlen: best = h
    if best is None:
        return 'broken', '', '', ''
    net = (best.r_en - best.r_st) - (best.q_en - best.q_st)
    indel = max([int(n) for n, _ in re.findall(r'(\d+)([ID])', best.cigar_str)] or [0])
    err = max(abs(net), indel)
    cls = 'ok' if err < LOCAL else 'local' if err < RELOCATION else 'relocation'
    return cls, net, indel, interior_identity(best, left, len(s) - right)


def interior(w):
    return sum(len(seq[u]) - ov for u, _, ov in w[1:-1]) - w[-1][2]


def contained(s, full):
    p = upath[s]
    q = [(u, flip(o)) for u, o in reversed(p)]
    k = len(p)
    return any(full[i:i + k] in (p, q) for i in range(len(full) - k + 1))


def ahead(x, y, d, t):
    dist = (y - x) * d
    return (dist + TOL) % tlen[t] - TOL if circular else dist


def verdict(a, ao, b, bo, skip):
    if (a, ao) not in tpos or (b, flip(bo)) not in tpos:
        return 'unplaced'
    t, x, d = tpos[(a, ao)]
    best = None
    for (s, o), (ts, y, ds) in tpos.items():
        if s in skip or ts != t: continue
        dist = ahead(x, y, d, t)
        if dist > -TOL and (best is None or dist < best[0]):
            best = (dist, (s, o), ds)
    if not (best and best[1] == (b, flip(bo)) and best[2] == -d):
        return 'wrong'
    for s, (ts, s0, s1) in body.items():
        if s not in skip and s != b and ts == t and min(ahead(x, s0, d, t), ahead(x, s1, d, t)) > TOL \
                and max(ahead(x, s0, d, t), ahead(x, s1, d, t)) < best[0] - TOL:
            return 'wrong'
    return 'correct'


guide = mappy.Aligner(guide_fn, preset='asm20', n_threads=16)
tally, fills, differ, seen = collections.Counter(), collections.Counter(), 0, set()
with open(f'{prefix}.score_v2.tsv', 'w') as fh:
    fh.write('a\tao\tb\tbo\tverdict\tevidence\tx_own\ty_own\tx_places\ty_places\tguide_gap\tinterior\t'
             'other_dir_interior\twalks_differ\tfill\tfill_net\tfill_max_indel\tfill_interior_identity\tskipped\n')
    for (a, ao), (b, bo, ws) in sorted(jw.items()):
        key = frozenset([(a, ao), (b, flip(bo))])
        if key in seen: continue
        seen.add(key)
        if (a, ao) not in in_output and (b, flip(bo)) in in_output:
            a, ao, b, bo, ws = b, flip(bo), a, flip(ao), jw[(b, flip(bo))][2]
        w, full = build_walk(a, ao, b, bo, ws)
        other = jw.get((b, flip(bo)))
        ow, ofull = build_walk(b, flip(bo), a, flip(ao), other[2]) if other else (None, None)
        walks_differ = bool(other) and [(u, flip(o)) for u, o in reversed(ofull)] != full
        differ += walks_differ
        skip = {a} | {s for s in anchors if s not in (a, b) and contained(s, full)}
        v = verdict(a, ao, b, bo, skip)
        s, left, right = spell(seq, w, FLANK, FLANK)
        xo = yo = -1
        for h in guide.map(s):
            x_own, y_own = min(h.q_en, left - w[1][2]) - h.q_st, h.q_en - max(h.q_st, len(s) - right)
            if min(x_own, y_own) > min(xo, yo): xo, yo = x_own, y_own
        fill, net, indel, ident = fill_check(s, left, right, tpos[(a, ao)][:2] if (a, ao) in tpos else None)
        px, py = guide_places(a, ao), guide_places(b, flip(bo))
        gap = ''
        if min(xo, yo) >= MIN_INTO_FLANK:
            ev = 'spanning'
        else:
            ev = 'none'
            if len(px) == 1 and len(py) == 1:
                (cx, x, d), (cy, y, dy) = px[0], py[0]
                if cx == cy and dy == -d and -FLANK <= (y - x) * d <= MAX_INTERIOR:
                    ev, gap = 'places_only', (y - x) * d
        skipped = ','.join(sorted(n.split('_length')[0] for n in skip - {a}))
        fh.write(f'{a}\t{ao}\t{b}\t{bo}\t{v}\t{ev}\t{xo}\t{yo}\t{len(px)}\t{len(py)}\t{gap}\t{interior(w)}\t'
                 f'{interior(ow) if ow else ""}\t{int(walks_differ)}\t{fill}\t{net}\t{indel}\t{ident}\t{skipped}\n')
        tally[(v, ev)] += 1
        fills[(v, fill)] += 1

classes = ('spanning', 'places_only', 'none')
print('verdict    ' + ' '.join(f'{c:>11}' for c in classes) + '   total')
for v in ('correct', 'wrong', 'unplaced'):
    print(f'{v:<10} ' + ' '.join(f'{tally[(v, c)]:>11}' for c in classes) + f'   {sum(tally[(v, c)] for c in classes):>5}'
          + '   | fill ok/local/relocation/broken ' + '/'.join(str(fills[(v, f)]) for f in ('ok', 'local', 'relocation', 'broken')))
print(f'joins {len(seen)} | walks differ by direction {differ} | anchor ends placed on the truth {len(tpos)} of '
      f'{2 * len(anchors)} | TOL {TOL}')
