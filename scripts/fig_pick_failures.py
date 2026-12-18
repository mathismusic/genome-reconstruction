"""Perfect human guide: why most of graph_resolve's picks are wrong, and the proposed fix."""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREY, INK, MUTED, RED, GREEN = '#257de0', '#f47230', '#9aa0aa', '#1f2328', '#5f6670', '#d64545', '#008a17'
fig, (a, b) = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw={'width_ratios': [1.1, 1]})
labels = ['right', 'wrong: a wrong walk\nscores higher', 'wrong: right walk not aligned\nin one piece (whole chr6)', 'wrong: walk tried is\nnot the real path', 'wrong: real neighbour\nnot reachable']
vals = [31, 14, 9, 15, 8]; cols = [GREEN, RED, '#e88a8a', '#f2a600', GREY]
a.barh(range(5)[::-1], vals, color=cols, height=0.6)
for i, v in enumerate(vals): a.text(v + 0.5, 4 - i, str(v), va='center', fontsize=11, weight='bold', color=INK)
a.set_yticks(range(5)[::-1], labels, fontsize=10); a.set_xlim(0, 38); a.spines[['top', 'right']].set_visible(False)
a.set_xlabel('picks (one per contig end)', color=MUTED)
a.set_title('Perfect guide, human: 77 clear picks, only 31 right', fontsize=12, weight='bold', color=INK, loc='left')
b.set_xlim(0, 10); b.set_ylim(0, 5.2); b.axis('off')
b.set_title('Proposed fix: look only next to where X sits in the guide', fontsize=12, weight='bold', color=INK, loc='left')
def box(x, y, w, c, lab, h=0.36):
    b.add_patch(Rectangle((x, y - h/2), w, h, facecolor=c, edgecolor='white', lw=1.4))
    if lab: b.text(x + w/2, y, lab, ha='center', va='center', color='white', weight='bold', fontsize=10)
b.text(0, 4.55, 'guide', fontsize=9.5, color=MUTED, va='center')
box(0.9, 4.55, 1.3, BLUE, 'X'); box(2.2, 4.55, 0.8, GREY, 'R'); box(3.0, 4.55, 1.3, BLUE, 'Z')
b.text(4.6, 4.55, '...', fontsize=12, color=MUTED, va='center'); box(5.2, 4.55, 1.1, ORANGE, ''); box(6.3, 4.55, 0.8, GREY, 'R'); box(7.1, 4.55, 1.1, ORANGE, 'C')
b.add_patch(Rectangle((0.8, 4.25), 3.6, 0.6, fill=False, ec=GREEN, lw=2, ls='--'))
b.text(0.8, 4.0, 'only this stretch: right after where X itself aligns', fontsize=9.5, color=GREEN, va='top', weight='bold')
b.text(0, 3.2, 'Now: each candidate walk (X-R-Z, X-R-C, ...) is aligned to the whole\nchromosome. A wrong walk can match some other copy of R and score\nhigher (14), and the right one can get lost among repeats (9).', fontsize=9.8, color=INK, va='top')
b.text(0, 1.6, 'Fix: X is unique, so first find X in the guide; then score each walk\nonly against the guide just past X. A walk into C cannot match there.\nAddresses 23 of the 46 wrong picks; the other 23 (walk search) need\na separate fix.', fontsize=9.8, color=INK, va='top')
fig.tight_layout(); fig.savefig('viz/graph_method/pick_failures.png', dpi=140)
