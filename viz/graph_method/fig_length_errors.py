"""Joins right by partner but filled with the wrong length (real guides, all cases): could a walk of the true
length have been chosen, and does the guide know that length? (diag_true_length_route.py output)"""
import os, collections
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
CLASSES = [('fixable_guide_len', 'the guide knows the true length; v8\'s length matching would find a right walk', '#2e9e5b'),
           ('fixable_guide_off', 'a right walk exists, but the guide\'s gap is wrong or unknown', '#f4a259'),
           ('matched_walk_not_ok', 'v8\'s walk of about the true length does not match the true genome', '#8a93a6'),
           ('graph_limit', 'no walk within 200 letters of the true length in the search', '#dc3c3d')]
TEXT, TEXT2 = '#191919', '#666666'
agg = collections.Counter()
for line in open(os.path.join(ROOT, 'bench/graph_method/out/score_v2_jobs.txt')):
    c, m, p = line.split()[:3]
    if 'oracle' in c or m == 'v7': continue
    last = open(os.path.join(ROOT, p + '.route.txt')).read().strip().splitlines()[-1]
    for kv in last.split()[1:]:
        k, v = kv.split('='); agg[m, k] += int(v)
fig, ax = plt.subplots(figsize=(13, 4.6))
fig.subplots_adjust(left=0.2, right=0.97, top=0.70, bottom=0.30)
fig.text(0.02, 0.95, 'Wrong-length fills: in only 2 of 29 did v8 miss a length the guide knew', fontsize=15, fontweight='bold', color=TEXT, va='top')
fig.text(0.02, 0.86, 'Every join here has the right partner but a filled stretch at least 200 letters off. For each, a walk of the TRUE length was searched\n'
         'for in the graph (v8\'s own search), spelled and checked against the true genome. Real guide species, all test regions.',
         fontsize=10.5, color=TEXT2, va='top', linespacing=1.4)
rows = [('v8 (ours)', 'v8'), ('GraphAligner', 'ga'), ('pairs the graph forces\n(shortest walk)', 'forced')]
for i, (lab, m) in enumerate(rows):
    left = 0
    for k, _, col in CLASSES:
        v = agg[m, k]
        if v:
            ax.barh(i, v, 0.62, left=left, color=col, edgecolor='white', linewidth=1.5)
            ax.text(left + v / 2, i, str(v), ha='center', va='center', color='white', fontsize=10.5, fontweight='bold')
        left += v
    ax.text(left + 0.4, i, f'{left} joins', va='center', fontsize=10, color=TEXT2)
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows], fontsize=10.5, color=TEXT)
ax.invert_yaxis(); ax.set_xlim(0, 36); ax.tick_params(axis='y', length=0); ax.set_xticks([])
for s in ('top', 'right', 'left', 'bottom'): ax.spines[s].set_visible(False)
for j, (_, desc, col) in enumerate(CLASSES):
    x, y = 0.02 + (j % 2) * 0.49, 0.17 - (j // 2) * 0.08
    fig.patches.append(plt.Rectangle((x, y), 0.012, 0.035, transform=fig.transFigure, fc=col, ec='none'))
    fig.text(x + 0.018, y + 0.017, desc, fontsize=9.8, color=TEXT, va='center')
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'length_errors.png')
fig.savefig(out, dpi=150); print(out)
