"""Why 'enter contigs only at their ends' makes almost no joins: SPAdes contigs share repeat unitigs."""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREY, INK, MUTED, RED, GREEN = '#257de0', '#f47230', '#9aa0aa', '#1f2328', '#5f6670', '#d64545', '#008a17'
fig, ax = plt.subplots(figsize=(12, 4.4)); ax.set_xlim(0, 12); ax.set_ylim(0, 4.4); ax.axis('off')
def box(x, y, w, c, lab, h=0.38):
    ax.add_patch(Rectangle((x, y - h/2), w, h, facecolor=c, edgecolor='white', lw=1.5))
    ax.text(x + w/2, y, lab, ha='center', va='center', color='white', weight='bold', fontsize=10)
def arr(x0, y0, x1, y1, c, ls='-', lw=1.6):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=13, color=c, lw=lw, ls=ls))
ax.text(0, 4.3, 'Why "contigs only entered at their ends" joins almost nothing on human', fontsize=12.5, weight='bold', color=INK, va='top')
box(0.2, 2.9, 2.0, BLUE, 'contig X'); ax.text(1.2, 3.25, 'ends at the repeat R', ha='center', fontsize=9, color=MUTED)
box(3.0, 2.0, 1.6, ORANGE, 'Y'); box(4.6, 2.0, 0.9, GREY, 'R'); box(5.5, 2.0, 1.6, ORANGE, 'Y')
ax.text(4.95, 1.55, 'contig Y passes THROUGH R\n(SPAdes resolved that copy)', ha='center', fontsize=9, color=MUTED, va='top')
box(8.2, 2.9, 2.0, BLUE, 'contig Z')
arr(2.2, 2.9, 4.6, 2.2, RED, '--'); arr(5.5, 2.2, 8.2, 2.9, RED, '--')
ax.text(3.0, 2.85, 'X -> R -> Z goes through the\nmiddle of Y: now forbidden', fontsize=9.5, color=RED, weight='bold')
ax.text(7.6, 1.75, 'Perfect guide, human: 92 of 94 walk ends\nstop here (links only into contig middles).\nResult: 3 joins, NGA50 = SPAdes (210 kb), 0 mis.', fontsize=9.5, color=INK, va='top')
ax.text(0.2, 0.55, "graph_resolve gets through: it keeps single-copy contigs (X, Z) whole but may walk through repeat pieces\n(R) whoever owns them -> 10 joins (9 right), 342 kb with the perfect guide.", fontsize=9.8, color=GREEN, va='center')
fig.savefig('viz/graph_method/ends_only.png', dpi=140, bbox_inches='tight')
