"""Sketch: how QUAST's NGA50 treats a correct join and a false join, and why misassemblies must be reported with it."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

BLUE, ORANGE, GREY, RED = '#257de0', '#f47230', '#8a93a6', '#dc3c3d'
TEXT, TEXT2 = '#191919', '#666666'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})
fig, ax = plt.subplots(figsize=(14, 6.2), dpi=150)
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
ax.text(0, 1.02, 'Sketch: what each metric sees when two contigs are joined', fontsize=15, fontweight='bold', color=TEXT, transform=ax.transAxes)
ax.text(0, 0.975, 'QUAST aligns the output to the true genome and cuts it wherever a join is false; NGA50 is computed on the cut pieces.',
        fontsize=11, color=TEXT2, va='top', transform=ax.transAxes)
def bar(x0, x1, y, c, lab):
    ax.add_patch(Rectangle((x0, y - 0.045), x1 - x0, 0.09, fc=c, ec='white', lw=2))
    ax.text((x0 + x1) / 2, y, lab, ha='center', va='center', color='white', fontweight='bold')
rows = [(0.78, 'no join (SPAdes alone)', [(0.30, 0.48, GREY, 'A'), (0.52, 0.70, GREY, 'B')], 'NGA50 sees A and B', 'misassemblies +0'),
        (0.50, 'correct join (B really follows A)', [(0.30, 0.48, BLUE, 'A'), (0.48, 0.66, BLUE, 'B')], 'NGA50 sees one piece A+B: up', 'misassemblies +0'),
        (0.22, 'false join (C does not follow A)', [(0.30, 0.48, ORANGE, 'A'), (0.48, 0.66, ORANGE, 'C')], 'cut back to A and C: NGA50 as if no join', 'misassemblies +1')]
for y, lab, bars, m1, m2 in rows:
    ax.text(0.0, y, lab, va='center', color=TEXT)
    for x0, x1, c, l in bars: bar(x0, x1, y, c, l)
    ax.text(0.73, y + 0.025, m1, va='center', color=TEXT)
    ax.text(0.73, y - 0.035, m2, va='center', color=RED if m2.endswith('+1') else TEXT2)
ax.plot([0.48, 0.48], [0.16, 0.28], color=RED, lw=2.5, ls=(0, (3, 2)))
ax.text(0.0, 0.04, 'So NGA50 rewards correct joins but never punishes false ones; only the misassembly count does.',
        color=TEXT, fontweight='bold')
fig.savefig('viz/graph_method/nga50_vs_misassembly.png', facecolor='white', bbox_inches='tight', pad_inches=0.3)
print('ok')
