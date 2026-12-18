"""Where the walk still loses: entering a SPAdes contig in its middle cuts it. Real panels: misassemblies
vs NGA50 on the human 5 Mb window for SPAdes, the conservative join, the full walk and the walk with the stop rule."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

GREY, ORANGE, BLUE, GREEN, RED = '#8a93a6', '#f47230', '#257de0', '#16a37a', '#dc3c3d'
TEXT, TEXT2, LIGHT = '#191919', '#666666', '#d9dce3'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def title(ax, t, sub):
    ax.text(0, 1.17, t, transform=ax.transAxes, fontsize=14, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.15, sub, transform=ax.transAxes, fontsize=10.5, color=TEXT2, va='top', linespacing=1.35)


fig = plt.figure(figsize=(19, 7), dpi=150)
gs = fig.add_gridspec(1, 3, left=0.03, right=0.98, top=0.78, bottom=0.11, wspace=0.28, width_ratios=[1.15, 1, 1])

ax = fig.add_subplot(gs[0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: entering a contig in the middle',
      'One SPAdes contig is A-B-C. The graph also links piece X to B. If the walk\n'
      'goes X then B then C, the contig is cut: A ends up in a different output piece.')
def bar(x0, x1, y, c, lab, tc='white'):
    ax.add_patch(Rectangle((x0, y - 0.07), x1 - x0, 0.14, fc=c, ec='white', lw=2))
    ax.text((x0 + x1) / 2, y, lab, ha='center', va='center', color=tc, fontweight='bold')
bar(0.30, 0.50, 0.70, LIGHT, 'A', TEXT2); bar(0.50, 0.70, 0.70, GREY, 'B'); bar(0.70, 0.90, 0.70, GREY, 'C')
ax.text(0.60, 0.83, 'one SPAdes contig', ha='center', color=TEXT2)
bar(0.02, 0.22, 0.30, BLUE, 'X')
ax.add_patch(FancyArrowPatch((0.22, 0.34), (0.52, 0.62), arrowstyle='-|>', mutation_scale=16, color=RED, lw=2))
ax.text(0.40, 0.40, 'walk steps into B', color=RED)
ax.text(0.40, 0.12, 'output: X B C, and A separately', ha='center', color=TEXT)

rows = {'chimp': [(0, 210, 'SPAdes alone\n36/36 big contigs whole', GREY),
                  (2, 253, 'conservative join', ORANGE),
                  (61, 172, 'full walk\n14/36 whole', BLUE),
                  (10, 159, 'walk + stop rule\n23/36 whole', GREEN)],
        'perfect guide': [(0, 210, 'SPAdes alone\n36/36 whole', GREY),
                          (1, 342, 'conservative join', ORANGE),
                          (61, 163, 'full walk\n17/36 whole', BLUE),
                          (9, 181, 'walk + stop rule\n25/36 whole', GREEN)]}
for k, (g, pts) in enumerate(rows.items()):
    ax = fig.add_subplot(gs[k + 1])
    title(ax, f'Real data, guide: {g}',
          'Human 5 Mb window. Up and left is better: longer correct pieces\n'
          '(NGA50) and fewer false joins (misassemblies).')
    for x, y, lab, c in pts:
        ax.scatter(x, y, s=110, color=c, edgecolor='white', linewidth=2, zorder=3)
        right = x < 40
        ax.annotate(lab, (x, y), xytext=(10 if right else -10, 0), textcoords='offset points',
                    ha='left' if right else 'right', va='center', fontsize=10, color=TEXT)
    ax.set_xlim(-4, 70); ax.set_ylim(120, 370)
    ax.set_xlabel('QUAST misassemblies', color=TEXT2); ax.set_ylabel('NGA50 (kb)', color=TEXT2)
    ax.grid(color='#eeeeee', lw=0.8); ax.set_axisbelow(True)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
fig.savefig('viz/graph_method/walk_stop.png', facecolor='white')
print('wrote viz/graph_method/walk_stop.png')
