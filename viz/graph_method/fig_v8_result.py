"""v8 (length-matched fallback routes for ends with one guide place): what it changes (sketch), the dev-case results of
each variant (bench/graph_method/out/summary_*.txt), and the held-out chr2 result (bench/heldout_chr2/out)."""
import re
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, AQUA, ORANGE, GREY, RED, GREEN = '#257de0', '#00b894', '#f47230', '#8a93a6', '#dc3c3d', '#2e9e5b'
TEXT, TEXT2, TRACK = '#191919', '#666666', '#eef0f4'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})
O = 'bench/graph_method/out'


def parse(fn, case):
    for l in open(fn):
        if l.startswith(case + ' '):
            c, w = map(int, re.search(r'correct=(\d+) wrong=(\d+)', l).groups())
            return c, w, int(re.search(r'misasm=(\d+)', l).group(1)), int(re.search(r'NGA50=(\d+)', l).group(1))


def title(ax, t, sub):
    ax.text(0, 1.18, t, transform=ax.transAxes, fontsize=13.5, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.16, sub, transform=ax.transAxes, fontsize=10, color=TEXT2, va='top', linespacing=1.35)


fig = plt.figure(figsize=(21, 8.6), dpi=150)
gs = fig.add_gridspec(1, 3, left=0.03, right=0.985, top=0.73, bottom=0.1, wspace=0.42, width_ratios=[0.8, 1.15, 0.75])
fig.text(0.03, 0.95, 'v8: when both ends sit at one place in the guide, pick the route whose length matches the guide',
         fontsize=17.5, fontweight='bold', color=TEXT)

ax = fig.add_subplot(gs[0, 0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: what v8 changes (fallback only)',
      'v7 offered one route per anchor, the shortest. v8 adds a second: the route whose\n'
      'length is closest to the guide\'s distance d between X\'s place and Y\'s place. Only\n'
      'when X and Y each match the guide at exactly ONE place (else d may be chance).')
ax.add_patch(Rectangle((0.0, 0.80), 1.0, 0.05, fc=TRACK, ec='none')); ax.text(0.0, 0.88, 'guide', fontsize=10, color=TEXT2)
ax.add_patch(Rectangle((0.05, 0.80), 0.2, 0.05, fc=BLUE, ec='white')); ax.text(0.15, 0.825, 'X place', ha='center', va='center', color='white', fontsize=9.5, fontweight='bold')
ax.add_patch(Rectangle((0.75, 0.80), 0.2, 0.05, fc=AQUA, ec='white')); ax.text(0.85, 0.825, 'Y place', ha='center', va='center', color='white', fontsize=9.5, fontweight='bold')
ax.add_patch(FancyArrowPatch((0.25, 0.76), (0.75, 0.76), arrowstyle='<->', mutation_scale=12, color=TEXT2, lw=1.5))
ax.text(0.5, 0.70, 'd = 2,300 letters', ha='center', fontsize=10.5, color=TEXT2)
ax.add_patch(Rectangle((0.05, 0.45), 0.2, 0.06, fc=BLUE, ec='white')); ax.text(0.15, 0.48, 'X', ha='center', va='center', color='white', fontweight='bold')
ax.add_patch(Rectangle((0.75, 0.45), 0.2, 0.06, fc=AQUA, ec='white')); ax.text(0.85, 0.48, 'Y', ha='center', va='center', color='white', fontweight='bold')
ax.add_patch(FancyArrowPatch((0.25, 0.50), (0.75, 0.50), arrowstyle='-|>', mutation_scale=12, color=RED, lw=2, connectionstyle='arc3,rad=-0.25'))
ax.text(0.5, 0.60, 'shortest route: 663 letters (too short)', ha='center', fontsize=10, color=RED)
ax.add_patch(FancyArrowPatch((0.25, 0.46), (0.75, 0.46), arrowstyle='-|>', mutation_scale=12, color=GREEN, lw=2, connectionstyle='arc3,rad=0.6'))
ax.text(0.5, 0.17, 'length-matched route: through the repeat\'s\nloop, closest to d', ha='center', fontsize=10, color=GREEN)
ax.text(0.0, 0.03, 'Example: chimp guide, NODE_38 to NODE_7; true distance 2,287.', fontsize=9.5, color=TEXT2)

ax = fig.add_subplot(gs[0, 1])
title(ax, 'Real data: test cases (bacteria, rat guide, fly: unchanged by all)',
      'Right joins (green), wrong joins (red), misassemblies (mis), NGA50. A filter allowing only anchors that\n'
      'face X in the guide added WRONG joins at ends with many guide places. v8, chosen by a rule fixed in\n'
      'advance (wrong joins, then misassemblies), adds joins and length with no new error.')
variants = [('v7', 'v7 (frozen)'), ('v8f', 'place filter, all ends'), ('v8route1', 'v8 = length-matched routes'), ('v8combo', 'v8 + place filter (rejected)')]
cases = [('graph_hs_orangutan', 'orangutan guide'), ('graph_hs_chimp', 'chimp guide'), ('graph_hs_oracle', 'perfect guide')]
y, ticks, labels = 0, [], []
for case, cname in cases:
    for tag, vname in variants:
        c, w, m, n50 = parse(f'{O}/summary_{tag}.txt', case)
        ax.barh(y, c, 0.7, color=GREEN, edgecolor='white'); ax.barh(y, w, 0.7, left=c, color=RED, edgecolor='white')
        ax.text(c + w + 0.5, y, f'{c}' + (f' + {w} wrong' if w else '') + f'   mis {m}   NGA50 {n50 / 1e6:.2f} Mb', va='center', fontsize=9.5,
                color=RED if (w or m) else TEXT, fontweight='bold' if tag == 'v8route1' else 'normal')
        ticks.append(y); labels.append(vname); y += 1
    ax.text(-0.5, y - 4.6, cname, ha='right', va='center', fontsize=11, fontweight='bold', color=TEXT, transform=ax.transData)
    y += 0.8
ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=9.5); ax.invert_yaxis(); ax.set_xlim(0, 62); ax.set_xlabel('joins')
for s in ('top', 'right'): ax.spines[s].set_visible(False)

ax = fig.add_subplot(gs[0, 2])
title(ax, 'Real data: held-out human chr2',
      'Methods frozen before this region was looked at.\n'
      'Hatched: joins the scorer calls wrong that are correct\n'
      'sequence (checked by hand). Misassemblies: SPAdes\' own 1.')
H = 'bench/heldout_chr2/out'
y, ticks, labels = 0, [], []
for g, gname in (('orangutan', 'orangutan'), ('chimp', 'chimp'), ('oracle', 'perfect')):
    for tag, d in (('v7', f'{H}/ours_{g}/joins_score.txt'), ('v8', f'{H}/v8_{g}/joins_score.txt')):
        c, w = map(int, re.search(r'all correct=(\d+) wrong=(\d+)', open(d).read()).groups())
        ax.barh(y, c, 0.7, color=GREEN, edgecolor='white')
        ax.barh(y, w, 0.7, left=c, color='white', edgecolor=GREEN, hatch='///', lw=1)
        ax.text(c + w + 0.5, y, f'{c + w}', va='center', fontsize=10, fontweight='bold' if tag == 'v8' else 'normal')
        ticks.append(y); labels.append(f'{gname} guide, {tag}'); y += 1
    y += 0.5
ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=9.5); ax.invert_yaxis(); ax.set_xlim(0, 40); ax.set_xlabel('joins (all correct sequence)')
for s in ('top', 'right'): ax.spines[s].set_visible(False)
fig.savefig('viz/graph_method/v8_result.png')
print('wrote viz/graph_method/v8_result.png')
