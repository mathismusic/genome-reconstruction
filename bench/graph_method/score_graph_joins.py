"""Per-decision accuracy of graph_resolve.py joins against the truth genome.

Anchors are mapped to the truth (minimap2 asm5, primary, mapq >= 20). A join A->B is correct when B is
the next mapped anchor after A in the direction the walk leaves A, entered in the same direction
(wrap-around when the truth is circular). A join is 'contested' when either end had >= 2 candidate walks.

usage: score_graph_joins.py <truth.fa> <prefix of graph_resolve output> <circular: 0|1>
"""
import sys, subprocess, collections

truth, prefix, circular = sys.argv[1], sys.argv[2], sys.argv[3] == '1'
paf = subprocess.run(['minimap2', '-x', 'asm5', '--secondary=no', '-t', '8', truth, f'{prefix}.anchors.fa'],
                     capture_output=True, text=True, check=True).stdout
hit = {}
for line in paf.splitlines():
    f = line.split('\t')
    if int(f[11]) >= 20 and int(f[10]) > hit.get(f[0], (0,))[0]:
        hit[f[0]] = (int(f[10]), f[5], int(f[7]), f[4])
order = collections.defaultdict(list)
for a, (_, t, pos, _) in hit.items():
    order[t].append((pos, a))
rank = {}
for t, xs in order.items():
    for i, (_, a) in enumerate(sorted(xs)):
        rank[a] = (t, i, len(xs))

rows, seen = [], set()
for line in open(f'{prefix}.joins.tsv'):
    a, ao, b, bo, s, s2, ncand = line.split('\t')[:7]
    key = frozenset([(a, ao), (b, '-' if bo == '+' else '+')])
    rows.append((key, a, ao, b, bo, int(ncand)))
contested = collections.defaultdict(bool)
for key, *_, n in rows:
    contested[key] |= n >= 2

tally = collections.Counter()
for key, a, ao, b, bo, _ in rows:
    if key in seen: continue
    seen.add(key)
    kind = 'contested' if contested[key] else 'single-walk'
    if a not in rank or b not in rank:
        tally[(kind, 'unmappable')] += 1; continue
    (ta, ia, n), (tb, ib, _) = rank[a], rank[b]
    da = 1 if (ao == '+') == (hit[a][3] == '+') else -1
    db = 1 if (bo == '+') == (hit[b][3] == '+') else -1
    nxt = (ia + da) % n if circular else ia + da
    tally[(kind, 'correct' if ta == tb and da == db and ib == nxt else 'wrong')] += 1

for kind in ('contested', 'single-walk'):
    print(kind, ' '.join(f'{v}={tally[(kind, v)]}' for v in ('correct', 'wrong', 'unmappable')))
print('all', ' '.join(f'{v}={tally[("contested", v)] + tally[("single-walk", v)]}' for v in ('correct', 'wrong', 'unmappable')),
      f'| anchors mapped {len(rank)}')
