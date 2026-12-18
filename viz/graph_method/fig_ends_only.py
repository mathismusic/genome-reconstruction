"""Sketch: why ends-only entry joins nothing. A contig often ends at a repeat that SPAdes placed inside another
contig, so the only way on is into that contig's middle."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, GREY, RED, GREEN, LIGHT = '#257de0', '#8a93a6', '#dc3c3d', '#16a37a', '#d9dce3'
TEXT, TEXT2 = '#191919', '#666666'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})
fig, ax = plt.subplots(figsize=(14, 6.4), dpi=150)
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
ax.text(0, 1.03, 'Sketch: why "enter contigs only at their ends" joins almost nothing', fontsize=15, fontweight='bold', color=TEXT, transform=ax.transAxes)
ax.text(0, 0.985, 'SPAdes puts the repeat R inside contig Y (it could tell where that copy goes), but contig X also ends at R.\n'
        'The only way on from X is into the middle of Y, which the rule forbids, so the walk stops.',
        fontsize=11, color=TEXT2, va='top', transform=ax.transAxes, linespacing=1.35)
def bar(x0, x1, y, c, lab, tc='white'):
    ax.add_patch(Rectangle((x0, y - 0.05), x1 - x0, 0.10, fc=c, ec='white', lw=2))
    ax.text((x0 + x1) / 2, y, lab, ha='center', va='center', color=tc, fontweight='bold')
bar(0.02, 0.30, 0.60, BLUE, 'contig X'); ax.text(0.16, 0.69, 'ends here', ha='center', color=TEXT2)
bar(0.45, 0.62, 0.30, GREY, 'P'); bar(0.62, 0.72, 0.30, '#5b6478', 'R'); bar(0.72, 0.90, 0.30, GREY, 'Q')
ax.text(0.675, 0.19, 'contig Y = P-R-Q', ha='center', color=TEXT2)
ax.add_patch(FancyArrowPatch((0.30, 0.58), (0.64, 0.36), arrowstyle='-|>', mutation_scale=16, color=RED, lw=2))
ax.text(0.47, 0.52, 'only link from X: into R,\nthe middle of Y  →  stop', color=RED, ha='left')
ax.text(0.0, 0.05, 'Real graph (human window): 463 of the 1,046 contig ends link only into the middle of another contig.\n'
        'Result with the perfect guide: the guide decided only 3 forks; 0 misassemblies, NGA50 210 kb, the same as SPAdes alone.',
        color=TEXT, fontweight='bold', linespacing=1.4)
fig.savefig('viz/graph_method/ends_only.png', facecolor='white', bbox_inches='tight', pad_inches=0.3)
print('ok')
