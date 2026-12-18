"""graph_walk.py (literal method) on human: forks the guide decided vs moves forced by the copy budget."""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, RED, GREY, INK, MUTED, GREEN = '#257de0', '#f47230', '#d64545', '#9aa0aa', '#1f2328', '#5f6670', '#008a17'
fig, (a, b) = plt.subplots(1, 2, figsize=(13, 4.6), gridspec_kw={'width_ratios': [1.05, 1]})
a.set_xlim(0, 10); a.set_ylim(0, 5); a.axis('off')
a.text(0, 4.9, 'The failure: a walk never stops; when copies run out it is forced', fontsize=12, weight='bold', color=INK, va='top')
def box(x, y, w, c, lab):
    a.add_patch(Rectangle((x, y - 0.2), w, 0.4, facecolor=c, edgecolor='white', lw=1.2))
    a.text(x + w/2, y, lab, ha='center', va='center', color='white', weight='bold', fontsize=10)
def arr(x0, y0, x1, y1, c=INK, lw=1.3, ls='-'):
    a.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=12, color=c, lw=lw, ls=ls))
box(0.1, 2.6, 2.1, BLUE, 'walk so far'); box(2.6, 2.6, 1.0, GREY, 'R')
box(4.3, 3.4, 1.9, BLUE, 'B (true)'); box(4.3, 1.8, 1.9, ORANGE, 'C')
arr(2.2, 2.6, 2.6, 2.6); arr(3.6, 2.6, 4.3, 3.4, GREY, ls='--'); arr(3.6, 2.6, 4.3, 1.8, RED, lw=2.2)
a.text(4.3, 3.7, 'copies left: 0  (used up earlier,\nor read depth said too few)', fontsize=9, color=MUTED, va='bottom')
a.text(4.3, 1.5, 'only way with copies left -> taken,\nguide never asked', fontsize=9, color=RED, va='top', weight='bold')
a.text(6.6, 2.6, 'Also forced: forks where the\nguide matches no way at all;\nit picks the way with most copies.', fontsize=9.5, color=INK, va='center')
a.text(0, 0.15, "Spec gap: your method says how to choose at a fork, not what to do when the guide can't choose.\ngraph_walk.py always keeps going.", fontsize=9.5, color=MUTED)

b.set_title('Human, perfect guide (CHM13): every move graph_walk.py made at a fork', fontsize=11.5, weight='bold', color=INK, loc='left')
cats = ['guide decided\n(459)', 'forced by copy\nbudget (689)']
right, wrong, other = [444, 689 - 481], [5, 481], [10, 0]
y = [1, 0]
b.barh(y, right, color=GREEN, height=0.5, label='right')
b.barh(y, wrong, left=right, color=RED, height=0.5, label='wrong')
b.barh(y, other, left=[r + w for r, w in zip(right, wrong)], color=GREY, height=0.5, label='truth is a tie')
b.set_yticks(y, cats, fontsize=10); b.set_xlabel('moves', color=MUTED)
for yy, r, w in zip(y, right, wrong):
    b.text(r + w + 15, yy, f'{w} wrong ({100 * w / (r + w):.0f}%)', va='center', fontsize=10, color=RED, weight='bold')
b.set_xlim(0, 1000); b.spines[['top', 'right']].set_visible(False); b.legend(frameon=False, loc='center right', fontsize=9)
b.text(0, -0.75, 'Result: 41 misassemblies, sequence repeated 1.3-1.55x.  Chimp: guide-decided forks 89% right.\nForced-move counts are jill\'s; guide-decided counts from bench/graph_method/out/walk/summary.txt.',
       fontsize=8.8, color=MUTED, va='top', transform=b.get_yaxis_transform())
fig.tight_layout()
fig.savefig('viz/graph_method/walk_failure.png', dpi=140, bbox_inches='tight')
