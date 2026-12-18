"""At each join that is right by order but whose fill is not 'ok' (score_graph_joins_v2.py), is there a route of
the true length in the graph? Asks frozen v8's own search (reach_from + length_walk: walks from A's end that
avoid single-copy unitigs and anchor starts, cycles allowed) for the walk whose interior is closest to the true
interior, then spells it and runs the same fill test against the truth. Classes:
  fixable_guide_len    v8's length-matched walk to the true interior fills 'ok', and the guide gives that
                       length (both ends have exactly one place, facing, |guide gap - true interior| < LOCAL)
  fixable_guide_off    it fills 'ok', but the guide's gap is off or unknown (no one-place pair)
  matched_walk_not_ok  a walk within LOCAL bp of the true interior exists, but the one length_walk backtracks
                       to does not fill 'ok' (others of the same length through a cycle might)
  graph_limit          no walk within LOCAL bp of the true interior inside v8's search space
  beyond_search        true interior > MAX_INTERIOR, outside v8's search by construction
"fixable" assumes the true interior, which no method knows; the guide_len split says when the guide knows it.
With cycles almost any length exists in a tandem repeat, so the walk is spelled and tested, not just found.

usage: diag_true_length_route.py <truth.fa> <prefix> <graph.gfa> <contigs.paths> <guide.fa> <circular: 0|1>
(reads <prefix>.score_v2.tsv)
"""
import sys, os, re, csv, statistics, collections
import mappy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_resolve_v8 import load, load_ends, load_fasta, spell, flip, reach_from, length_walk, FLANK, MIN_ANCHOR, MAX_INTERIOR

LOCAL, RELOCATION, END_SLACK = 200, 1000, 100
CLASSES = ('fixable_guide_len', 'fixable_guide_off', 'matched_walk_not_ok', 'graph_limit', 'beyond_search')
truth_fn, prefix, gfa, paths_fn, guide_fn, circular = sys.argv[1:7]
circular = circular == '1'
seq, dp, succ, ovl = load(gfa)
TOL = max(ovl.values()) + 25
longs = [u for u in seq if len(seq[u]) >= 10000] or [u for u in seq if len(seq[u]) >= MIN_ANCHOR]
base = statistics.median(dp[u] for u in longs)
single = {u for u in seq if len(seq[u]) >= MIN_ANCHOR and dp[u] < 1.5 * base}
paths = load_ends(paths_fn)
seq.update(load_fasta(os.path.join(os.path.dirname(paths_fn), 'contigs.fasta')))
anchors = set(load_fasta(f'{prefix}.anchors.fa'))
out_of, start_of = {}, {}
for n in sorted(anchors):
    first, last = paths[n]
    out_of[(n, '+')], out_of[(n, '-')] = last, (first[0], flip(first[1]))
    start_of[first], start_of[(last[0], flip(last[1]))] = (n, '+'), (n, '-')
entry = {v: k for k, v in start_of.items()}
pred = collections.defaultdict(list)
for a, nbrs in list(succ.items()):
    for b, bo, ov in nbrs:
        pred[(b, bo)].append((a, ov))
truth = mappy.Aligner(truth_fn, preset='asm5', n_threads=8)
tlen = {n: len(q) for n, q, _ in mappy.fastx_read(truth_fn)}
guide = mappy.Aligner(guide_fn, preset='asm20', n_threads=8)


def place(a, o):
    L = len(seq[a]); s = seq[a][max(0, L - FLANK):] if o == '+' else seq[a][:min(FLANK, L)]
    hs = [h for h in truth.map(s) if h.is_primary and h.mapq >= 20 and h.q_en - h.q_st >= 200]
    if not hs: return None
    h = max(hs, key=lambda h: h.q_en) if o == '+' else min(hs, key=lambda h: h.q_st)
    d = 1 if (o == '+') == (h.strand == 1) else -1
    if o == '+': x = h.r_en + (len(s) - h.q_en) if h.strand == 1 else h.r_st - (len(s) - h.q_en)
    else: x = h.r_st - h.q_st if h.strand == 1 else h.r_en + h.q_st
    return h.ctg, x, d


def guide_gap(e, y):
    """v8's guide distance between anchor end e and the entering end of y, or None without a one-place pair."""
    ps = []
    for a, o in (e, (y[0], flip(y[1]))):
        L = len(seq[a]); s = seq[a][max(0, L - FLANK):] if o == '+' else seq[a][:min(FLANK, L)]
        ps.append([(h.ctg, h.r_en if d == 1 else h.r_st, d) for h in guide.map(s) if h.q_en - h.q_st >= 200
                   for d in [1 if (o == '+') == (h.strand == 1) else -1]])
    if len(ps[0]) != 1 or len(ps[1]) != 1: return None
    (cx, x, d), (cy, yy, dy) = ps[0][0], ps[1][0]
    g = (yy - x) * d
    return g if cx == cy and dy == -d and -FLANK <= g <= MAX_INTERIOR else None


def fill(w, near):
    s, left, right = spell(seq, w, FLANK, FLANK)
    best = None
    for h in truth.map(s):
        if h.q_st > END_SLACK or h.q_en < len(s) - END_SLACK: continue
        at = h.r_st + (left - h.q_st) if h.strand == 1 else h.r_en - (left - h.q_st)
        if h.ctg != near[0] or abs(at - near[1]) > END_SLACK + 100: continue
        if best is None or h.mlen > best.mlen: best = h
    if best is None: return 'broken'
    err = max(abs((best.r_en - best.r_st) - (best.q_en - best.q_st)),
              max([int(n) for n, _ in re.findall(r'(\d+)([ID])', best.cigar_str)] or [0]))
    return 'ok' if err < LOCAL else 'local' if err < RELOCATION else 'relocation'


tally = collections.Counter()
print('join\tfill\tinterior\ttrue_interior\tguide_gap\troute_interior\troute_fill\tclass')
for r in csv.DictReader(open(f'{prefix}.score_v2.tsv'), delimiter='\t'):
    if r['verdict'] != 'correct' or r['fill'] == 'ok': continue
    e, y = (r['a'], r['ao']), (r['b'], r['bo'])
    (t, x, d), (_, yb, _) = place(*e), place(y[0], flip(y[1]))
    true_int = (yb - x) * d
    if circular: true_int = (true_int + TOL) % tlen[t] - TOL
    g = guide_gap(e, y)
    w = length_walk(e, entry[y], true_int, reach_from(e, succ, seq, out_of, start_of, single), pred, seq, out_of, start_of) \
        if -FLANK < true_int <= MAX_INTERIOR else None
    ri = rf = ''
    if true_int > MAX_INTERIOR:
        cls = 'beyond_search'
    elif w is None:
        cls = 'graph_limit'
    else:
        ri = sum(len(seq[u]) - ov for u, _, ov in w[1:-1]) - w[-1][2]
        if abs(ri - true_int) > LOCAL:
            cls = 'graph_limit'
        else:
            rf = fill(w, (t, x))
            cls = ('fixable_guide_len' if g is not None and abs(g - true_int) < LOCAL else 'fixable_guide_off') \
                if rf == 'ok' else 'matched_walk_not_ok'
    tally[cls] += 1
    name = lambda n: n.split('_length')[0]
    print(f"{name(e[0])}{e[1]}>{name(y[0])}{y[1]}\t{r['fill']}\t{r['interior']}\t{true_int}\t{'' if g is None else g}\t{ri}\t{rf}\t{cls}")
print('summary ' + ' '.join(f'{k}={tally[k]}' for k in CLASSES))
