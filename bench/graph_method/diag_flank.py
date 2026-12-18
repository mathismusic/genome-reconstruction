"""For every candidate window: how far its best alignment reaches into each 1 kb flank, and its matches.
Compares the current rule (most matches, >= 200 bp into both flanks) with rules that ask how completely
the flanks are covered, counting right/wrong picks against the truth.

usage: diag_flank.py <prefix> <windows-vs-guide.paf> <anchors-to-truth.paf>"""
import sys, json, collections

prefix, paf_fn, truth_paf = sys.argv[1:4]
FLANK = 1000
d = json.load(open(f'{prefix}.debug.json'))
qlen, name = {}, None
for line in open(f'{prefix}.windows.fa'):
    if line.startswith('>'): name = line[1:].strip()
    else: qlen[name] = len(line.strip())
pos, strand = {}, {}
for line in open(truth_paf):
    f = line.split('\t')
    if int(f[11]) >= 20 and int(f[10]) > pos.get(f[0], (0, 0, 0))[2]:
        pos[f[0]] = (f[5], int(f[7]), int(f[10])); strand[f[0]] = f[4]
rank = {k: i for i, k in enumerate(sorted(pos, key=lambda k: pos[k][:2]))}


def true_pick(a, o, b, bo):
    if a not in rank or b not in rank: return None
    step = 1 if (o == '+') == (strand[a] == '+') else -1
    return rank[b] == rank[a] + step and ((bo == '+') == (strand[b] == '+')) == (step == 1)


feat = collections.defaultdict(lambda: (0, 0))  # window -> best (min flank reach, matches) and best matches
mat = collections.Counter()
fit = collections.Counter()  # matches / max(window length, guide span): the whole window explained by a guide stretch of its own length
gap = collections.defaultdict(list)
ident = collections.Counter()  # best identity (matches / alignment block length) among records reaching >= 900 into both flanks
for line in open(paf_fn):
    f = line.split('\t')
    q, qs, qe, m = f[0], int(f[2]), int(f[3]), int(f[9])
    reach = min(FLANK - qs, qe - (qlen[q] - FLANK))
    if reach >= 200: mat[q] = max(mat[q], m)
    feat[q] = max(feat[q], (min(reach, FLANK), m))
    if reach >= 200:
        fit[q] = max(fit[q], m / max(qlen[q], int(f[8]) - int(f[7])))
    if reach >= 900: ident[q] = max(ident[q], m / int(f[10]))
    if reach >= 900: gap[q].append((int(f[8]) - int(f[7])) - (qe - qs))


def pick(scores):
    r = sorted(scores, reverse=True)
    return r[0][1] if r and r[0][0] > (0,) * len(r[0][0]) and (len(r) == 1 or r[0][0] > r[1][0]) else None


rules = {'current: most matches (reach >= 200)': lambda w: (mat[w],),
         'reach: deepest weaker-flank reach, then matches': lambda w: (feat[w][0], feat[w][1]) if feat[w][0] >= 200 else (0, 0),
         'full: reach >= 900 required, then matches': lambda w: (mat[w],) if feat[w][0] >= 900 else (0,),
         'fit: matches / max(window, guide span)': lambda w: (fit[w],),
         'ident: reach >= 900, then highest identity': lambda w: (ident[w],)}
true_reach, wrong_reach = [], []
for rname, fn in rules.items():
    tally, picks = collections.Counter(), {}
    for e, targets in d['cands'].items():
        a, o = e.split('|')
        b = pick([(fn(f'{a}{o}_{i}'), t) for i, t in enumerate(targets)])
        picks[e] = b
        if b: tally[true_pick(a, o, *b.split('|'))] += 1
        else: tally['undecided'] += 1
    flip = lambda x: x[:-1] + ('-' if x[-1] == '+' else '+')
    mutual = collections.Counter()
    for e, b in picks.items():
        if b and picks.get(flip(b)) == flip(e):
            a, o = e.split('|'); mutual[true_pick(a, o, *b.split('|'))] += 1
    print(f'{rname:52s} picks right={tally[True]} wrong={tally[False]} undecided={tally["undecided"]} | '
          f'mutual right={mutual[True] // 2} wrong={mutual[False] // 2} joins')
for e, targets in d['cands'].items():
    a, o = e.split('|')
    for i, t in enumerate(targets):
        w = f'{a}{o}_{i}'
        if feat[w][0] >= 200:
            (true_reach if true_pick(a, o, *t.split('|')) else wrong_reach).append(feat[w][0])
q = lambda xs: sorted(xs)[len(xs) // 2] if xs else None
print(f'weaker-flank reach of windows reaching >= 200: true neighbours n={len(true_reach)} median={q(true_reach)} '
      f'>=900: {sum(x >= 900 for x in true_reach)} | wrong n={len(wrong_reach)} median={q(wrong_reach)} >=900: {sum(x >= 900 for x in wrong_reach)}')
tg, wg = [], []
for e, targets in d['cands'].items():
    a, o = e.split('|')
    for i, t in enumerate(targets):
        w = f'{a}{o}_{i}'
        if gap[w]: (tg if true_pick(a, o, *t.split('|')) else wg).append(min(gap[w], key=abs))
print('guide span minus window span, windows reaching >= 900: true', sorted(tg)[::max(1, len(tg) // 8)],
      '| wrong: n', len(wg), 'with |gap| > 500:', sum(abs(x) > 500 for x in wg), 'quantiles', sorted(wg)[::max(1, len(wg) // 8)])
ti, wi = [], []
for e, targets in d['cands'].items():
    a, o = e.split('|')
    for i, t in enumerate(targets):
        w = f'{a}{o}_{i}'
        if ident[w]: (ti if true_pick(a, o, *t.split('|')) else wi).append(round(ident[w], 3))
print('identity, windows reaching >= 900: true', sorted(ti)[::max(1, len(ti) // 8)], '| wrong', sorted(wi)[::max(1, len(wi) // 8)])
