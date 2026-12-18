"""Why does the fallback pick a wrong anchor when the true route is among its candidates? For every end the frozen
v7 hands to the fallback, each candidate route's window (see graph_resolve.window_score) is aligned to each guide
stretch of the end, and the best counting alignment is described: matching letters in total and in each part of
the window (X's last FLANK letters, the route, Y's first FLANK letters), and where it starts in the stretch.
Also: does Y's end facing X have a place on the same guide sequence, facing X, at most MAX_INTERIOR downstream of
one of X's places ("place filter")? Then the fallback's decision is replayed under alternative scores.
usage: diag_fallback_choice.py <gfa> <contigs.paths> <guide.fa> <fallback_ends.tsv> <truth ends.tsv> <out prefix>"""
import sys, os, re, statistics, collections, importlib.util
import mappy
spec = importlib.util.spec_from_file_location('gr', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'scripts', 'graph_resolve.py'))
gr = importlib.util.module_from_spec(spec); spec.loader.exec_module(gr)
FLANK, MAX_INTERIOR, MIN_INTO_FLANK, flip = gr.FLANK, gr.MAX_INTERIOR, gr.MIN_INTO_FLANK, gr.flip

gfa, paths_fn, guide, fb_fn, truth_fn, prefix = sys.argv[1:7]
seq, dp, succ, ovl = gr.load(gfa)
longs = [u for u in seq if len(seq[u]) >= 10000] or [u for u in seq if len(seq[u]) >= gr.MIN_ANCHOR]
base = statistics.median(dp[u] for u in longs)
single = {u for u in seq if len(seq[u]) >= gr.MIN_ANCHOR and dp[u] < 1.5 * base}
paths = gr.load_ends(paths_fn)
seq.update(gr.load_fasta(os.path.join(os.path.dirname(paths_fn), 'contigs.fasta')))
cov = {n: float(n.split('_cov_')[1]) for n in paths}
longs = [n for n in paths if len(seq[n]) >= 10000] or [n for n in paths if len(seq[n]) >= gr.MIN_ANCHOR]
cbase = statistics.median(cov[n] for n in longs)
anchors = {n for n in paths if len(seq[n]) >= gr.MIN_ANCHOR and cov[n] < 1.5 * cbase}
out_of, start_of = {}, {}
for n in sorted(anchors):
    first, last = paths[n]
    out_of[(n, '+')], out_of[(n, '-')] = last, (first[0], flip(first[1]))
    start_of[first], start_of[(last[0], flip(last[1]))] = (n, '+'), (n, '-')

ref = mappy.Aligner(guide, preset='asm20', n_threads=16)
place = collections.defaultdict(list)  # end -> (guide seq, g0, g1, direction leaving the end, stretch); as graph_resolve
for a in sorted(anchors):
    L = len(seq[a])
    for o, (f0, f1) in (('+', (max(0, L - FLANK), L)), ('-', (0, min(FLANK, L)))):
        for h in ref.map(seq[a][f0:f1]):
            if h.q_en - h.q_st < MIN_INTO_FLANK: continue
            n = h.q_en - h.q_st
            if (o == '+') == (h.strand == 1):
                g0 = h.r_en - n; s = ref.seq(h.ctg, g0, g0 + n + MAX_INTERIOR); d = 1
            else:
                g0 = h.r_st; s = gr.rc(ref.seq(h.ctg, max(0, g0 - MAX_INTERIOR), g0 + n)); d = -1
            place[(a, o)].append((h.ctg, g0, g0 + n, d, s))


def facing_gap(x, y):
    """Smallest guide distance from a place of end x, downstream, to a place of end y facing back at it (None if none
    within [-FLANK, MAX_INTERIOR])."""
    best = None
    for cx, x0, x1, dx, _ in place.get(x, []):
        for cy, y0, y1, dy, _ in place.get(y, []):
            if cx != cy or dy != -dx: continue
            gap = y0 - x1 if dx == 1 else x0 - y1
            if -FLANK <= gap <= MAX_INTERIOR and (best is None or gap < best): best = gap
    return best


def parts(h, left, ylo):
    """Matching letters of hit h (strand 1) in query [0,left), [left,ylo), [ylo,end), from its cs string."""
    m, q = [0, 0, 0], h.q_st
    for op, arg in re.findall(r'([:*+\-~])([0-9]+|[a-z]+)', h.cs):
        if op == ':':
            for _ in range(int(arg)):
                m[0 if q < left else 1 if q < ylo else 2] += 1; q += 1
        elif op == '*': q += 1
        elif op == '+': q += len(arg)
    return m


def describe(w, e):
    s, left, right = gr.spell(seq, w, FLANK, FLANK)
    ylo, best = len(s) - right, None
    for ctg, g0, g1, d, sg in place.get(e, []):
        for h in mappy.Aligner(seq=sg, preset='asm20').map(s, cs=True):
            if h.strand == 1 and h.q_st <= left and h.q_en >= ylo + MIN_INTO_FLANK and (best is None or h.mlen > best['mlen']):
                mx, mr, my = parts(h, left, ylo)
                best = dict(mlen=h.mlen, mX=mx, mroute=mr, mY=my, r_st=h.r_st, r_en=h.r_en, q_st=h.q_st, q_en=h.q_en,
                            route_len=ylo - left, intoY=h.q_en - ylo)
    return best


truth = {l.split('\t')[0]: l.split('\t')[1] for l in list(open(truth_fn))[1:]}
rows, sims = [], collections.Counter()
SCORES = {'v7 (all matching letters)': lambda d: d['mlen'] if d else 0,
          'matching letters inside Y': lambda d: d['mY'] if d else 0}
with open(f'{prefix}.tsv', 'w') as fh:
    fh.write('end\ttrue_next\tcandidate\tis_true\tplace_filter_gap\tscore_v7\tm_X\tm_route\tm_Y\tinto_Y\troute_len\thit_r_st\thit_q_st\n')
    for line in open(fb_fn):
        e_s, status, pick = line.rstrip('\n').split('\t')
        e = (e_s[:-1], e_s[-1]); tn = truth.get(e_s, '-')
        ws = gr.walks_from(e, succ, seq, out_of, start_of, single)
        info = []
        for w in ws:
            y = w[-1][0] + w[-1][1]
            d = describe(w, e)
            gap = facing_gap(e, (w[-1][0], flip(w[-1][1])))
            info.append((y, d, gap))
            fh.write(f"{e_s}\t{tn}\t{y}\t{int(y == tn)}\t{'' if gap is None else gap}\t" +
                     ('\t'.join(str(d[k]) for k in ('mlen', 'mX', 'mroute', 'mY', 'intoY', 'route_len', 'r_st', 'q_st')) if d else '0\t\t\t\t\t\t\t') + '\n')
        for name, f in SCORES.items():
            for filt in (False, True):
                sc = sorted(((f(d), y) for y, d, gap in info if not filt or gap is not None), reverse=True)
                if sc and sc[0][0] > 0 and (len(sc) == 1 or sc[0][0] > sc[1][0]):
                    out = 'right' if sc[0][1] == tn else 'wrong'
                else:
                    out = 'undecided'
                sims[(name + (' + place filter' if filt else ''), out)] += 1
        tinfo = [x for x in info if x[0] == tn]
        rows.append((e_s, tn, status, pick, tinfo[0][2] if tinfo else 'no true candidate',
                     [(y, gap) for y, d, gap in info if y == pick]))
with open(f'{prefix}.summary.txt', 'w') as fh:
    for name in [n + s for n in SCORES for s in ('', ' + place filter')]:
        fh.write(f"{name:45s} right {sims[(name, 'right')]:3d}  wrong {sims[(name, 'wrong')]:3d}  undecided {sims[(name, 'undecided')]:3d}\n")
    have_true = [r for r in rows if r[4] != 'no true candidate']
    fh.write(f"\nends whose true neighbour is a candidate: {len(have_true)}; of these the true neighbour passes the place filter: "
             f"{sum(r[4] is not None for r in have_true)}\n")
    wrong = [r for r in rows if r[2] == 'decided' and r[3] != r[1]]
    fh.write(f"v7 wrong picks: {len(wrong)}; of these the picked anchor passes the place filter: "
             f"{sum(1 for r in wrong if r[5] and r[5][0][1] is not None)}\n")
print(open(f'{prefix}.summary.txt').read())
