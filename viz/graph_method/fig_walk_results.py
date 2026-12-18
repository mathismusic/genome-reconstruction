"""Results of the literal graph walk (scripts/graph_walk.py) on the human 5 Mb window: guide decisions vs
copy-budget-forced moves, each checked against the truth, and the resulting misassemblies."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREY, RED, LIGHT = '#257de0', '#f47230', '#8a93a6', '#dc3c3d', '#d9dce3'
TEXT, TEXT2 = '#191919', '#666666'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def title(ax, t, sub):
    ax.text(0, 1.14, t, transform=ax.transAxes, fontsize=15, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.12, sub, transform=ax.transAxes, fontsize=11, color=TEXT2, va='top', linespacing=1.35)


fig = plt.figure(figsize=(18, 11.5), dpi=150)
gs = fig.add_gridspec(2, 2, left=0.07, right=0.97, top=0.88, bottom=0.07, hspace=0.62, wspace=0.22)

ax = fig.add_subplot(gs[0, 0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: a forced move',
      'Each piece may be walked as often as read depth says it occurs. If its copies run out early,\n'
      'the walk reaches a fork where the right exit is used up, and takes the other with no guide check.')
def bar(x0, x1, y, c, lab):
    ax.add_patch(Rectangle((x0, y - 0.06), x1 - x0, 0.12, fc=c, ec='white', lw=1.2))
    ax.text((x0 + x1) / 2, y, lab, ha='center', va='center', color='white' if c != LIGHT else TEXT2, fontweight='bold')
bar(0.02, 0.22, 0.5, BLUE, 'walk so far'); bar(0.30, 0.44, 0.5, GREY, 'R')
bar(0.60, 0.84, 0.78, LIGHT, 'Y: right exit'); bar(0.60, 0.84, 0.22, ORANGE, 'Z: wrong exit')
for a, b in (((0.22, 0.5), (0.30, 0.5)), ((0.44, 0.52), (0.62, 0.76)), ((0.44, 0.48), (0.62, 0.24))):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=14, color=GREY, lw=1.6))
ax.text(0.86, 0.78, 'no copies left:\nblocked', va='center', color=TEXT2); ax.text(0.86, 0.22, 'taken: the\nonly way left', va='center', color=RED)

def stack(ax, rows, ttl, sub):
    title(ax, ttl, sub)
    labs = [r[0] for r in rows]
    for i, (lab, r, w, t) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.barh(y, r, color=BLUE, height=0.6); ax.barh(y, w, left=r, color=RED, height=0.6); ax.barh(y, t, left=r + w, color=LIGHT, height=0.6)
        ax.text(r + w + t + 8, y, f'{r} right / {w} wrong / {t} truth can\'t tell', va='center', fontsize=10, color=TEXT)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(labs[::-1]); ax.set_xlim(0, 2500)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.set_xlabel('moves', color=TEXT2)

ax = fig.add_subplot(gs[0, 1])
stack(ax, [('perfect guide: guide decided', 697, 14, 10), ('perfect guide: forced', 337, 1013, 63),
           ('chimp: guide decided', 580, 44, 35), ('chimp: forced', 288, 809, 108)],
      'Real data: the guide chooses well, the copy count does not',
      'Every move checked against the true genome. Guide-decided moves: 97% right (perfect guide),\n'
      '88% (chimp). Moves forced by the copy count: about 70% wrong.')

ax = fig.add_subplot(gs[1, :])
title(ax, 'Real data: human 5 Mb window, misassemblies (bars) and NGA50 (labels)',
      'The full walk now places every letter once (99% of the genome covered, nothing duplicated) but makes about 60 misassemblies,\n'
      'as many with the perfect guide as with rat, whose guide decided nothing. Join-only-where-both-agree makes 0-2; SPAdes alone 0.')
guides = ['rat', 'orangutan', 'chimp', 'perfect guide']
data = {'SPAdes alone': ([0, 0, 0, 0], ['210 kb'] * 4, GREY),
        'ours, conservative (graph_resolve)': ([0, 1, 2, 1], ['210 kb', '240 kb', '253 kb', '342 kb'], ORANGE),
        'ours, full walk (graph_walk)': ([65, 61, 59, 64], ['136 kb', '146 kb', '147 kb', '156 kb'], BLUE)}
w = 0.26
for j, (lab, (vals, ng, c)) in enumerate(data.items()):
    xs = [i + (j - 1) * w for i in range(4)]
    ax.bar(xs, vals, w * 0.92, color=c, label=lab)
    for x, v, n in zip(xs, vals, ng): ax.text(x, v + 0.8, f'{v}\n{n}', ha='center', fontsize=10, color=TEXT)
ax.set_xticks(range(4)); ax.set_xticklabels([f'guide: {g}' for g in guides]); ax.set_ylim(0, 82)
ax.set_ylabel('QUAST misassemblies', color=TEXT2)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.legend(frameon=False, loc='upper left', ncol=3)
fig.savefig('viz/graph_method/walk_results.png', facecolor='white')
print('wrote viz/graph_method/walk_results.png')
