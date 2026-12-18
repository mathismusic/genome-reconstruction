"""Why a decided end's pick is not returned. For each end A whose winner B did not pick A back:
(a) B picked another anchor, (b) B has no candidate walk to A, (c) B has a walk to A but its window
scored 0. Each pick is also checked against the truth (next anchor along the truth, same orientation rule
as score_graph_joins.py).

usage: diag_mutual.py <prefix.debug.json> <anchors-to-truth.paf>"""
import sys, json, collections

d = json.load(open(sys.argv[1]))
pos, strand = {}, {}
for line in open(sys.argv[2]):
    f = line.split('\t')
    if int(f[11]) >= 20 and int(f[10]) > pos.get(f[0], (0, 0, 0))[2]:
        pos[f[0]] = (f[5], int(f[7]), int(f[10])); strand[f[0]] = f[4]
order = sorted(pos, key=lambda k: pos[k][:2])
rank = {k: i for i, k in enumerate(order)}
flip = lambda o: '-' if o == '+' else '+'


def true_pick(a, o, b, bo):
    if a not in rank or b not in rank: return None
    step = 1 if (o == '+') == (strand[a] == '+') else -1
    return rank[b] == rank[a] + step and ((bo == '+') == (strand[b] == '+')) == (step == 1)


tally, rows = collections.Counter(), []
for e, (t, s, s2) in d['best'].items():
    a, o = e.split('|'); b, bo = t.split('|')
    back, want = f'{b}|{flip(bo)}', f'{a}|{flip(o)}'
    ok = true_pick(a, o, b, bo)
    if back in d['best'] and d['best'][back][0] == want:
        kind = 'mutual'
    elif back not in d['best']:
        kind = 'B undecided'
    elif want not in d['cands'][back]:
        kind = '(b) B has no walk to A'
    elif d['score'].get(f"{back}|{d['cands'][back].index(want)}", 0) == 0:
        kind = '(c) B has a walk to A, window scored 0'
    else:
        kind = '(a) B picked another anchor'
    tally[(kind, ok)] += 1
    if kind.startswith('(a)'):
        c, co = d['best'][back][0].split('|')
        rows.append((a, o, b, bo, ok, c, co, true_pick(b, flip(bo), c, co), s, d['best'][back][1]))
for (k, ok), n in sorted(tally.items(), key=lambda x: (x[0][0], str(x[0][1]))):
    print(f'{k:42s} A-pick true={ok}: {n}')
print('\n(a) detail: A pick (right?) | B picked C (right?) | scores')
for a, o, b, bo, ok, c, co, okc, s, sc in rows:
    sh = lambda n: n.split('_length')[0]
    print(f'{sh(a)}{o} -> {sh(b)}{bo} ({ok}) | {sh(b)}{flip(bo)} -> {sh(c)}{co} ({okc}) | {s} vs {sc}')
