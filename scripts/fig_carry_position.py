"""The general version: carry the guide position along the walk, so every repeat occurrence is judged where it is."""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREY, INK, MUTED, GREEN, RED = '#257de0', '#f47230', '#9aa0aa', '#1f2328', '#5f6670', '#008a17', '#d64545'
fig, ax = plt.subplots(figsize=(13, 6.2)); ax.set_xlim(0, 13); ax.set_ylim(0, 6.2); ax.axis('off')
def box(x, y, w, c, lab, h=0.4):
    ax.add_patch(Rectangle((x, y - h/2), w, h, facecolor=c, edgecolor='white', lw=1.5, zorder=3))
    ax.text(x + w/2, y, lab, ha='center', va='center', color='white', weight='bold', fontsize=10.5, zorder=4)
def t(x, y, s, size=10.5, c=INK, w='normal', ha='left'):
    ax.text(x, y, s, fontsize=size, color=c, weight=w, ha=ha, va='center', zorder=5)
t(0.1, 5.95, 'General version: carry "where am I in the guide" along the walk', 13.5, w='bold')
t(0.1, 5.2, 'guide', 10, MUTED)
xs = [(1.0, 1.3, BLUE, 'X'), (2.3, 0.8, GREY, 'R1'), (3.1, 0.8, GREY, 'R2'), (3.9, 0.8, GREY, 'R3'), (4.7, 1.3, BLUE, 'Z')]
for x, w, c, l in xs: box(x, 5.2, w, c, l)
t(6.2, 5.2, '...  R1, R2, R3 also occur elsewhere  ...', 10, MUTED)
for i, (x, lab) in enumerate([(2.3, 'p'), (3.1, 'p+1'), (3.9, 'p+2'), (4.7, 'p+3')]):
    ax.annotate('', xy=(x, 4.85), xytext=(x, 4.55), arrowprops=dict(arrowstyle='-|>', color=GREEN, lw=1.6))
    t(x, 4.38, lab, 9.5, GREEN, 'bold', 'center')
t(0.1, 3.75, 'walk', 10, MUTED)
box(1.0, 3.75, 1.3, BLUE, 'X'); box(2.3, 3.75, 0.8, GREY, 'R1'); box(3.1, 3.75, 0.8, GREY, 'R2'); box(3.9, 3.75, 0.8, GREY, 'R3'); box(4.7, 3.75, 1.3, BLUE, 'Z')
for x in (3.1, 3.9, 4.7):
    ax.text(x, 3.33, 'fork', fontsize=8.5, color=RED, ha='center', va='top')
t(6.2, 3.95, 'Start where the position is known (X has one place: p).', 10.5)
t(6.2, 3.55, 'After each step the position moves on with the walk.', 10.5)
t(6.2, 3.15, 'At every fork, judge the options against the guide AT the', 10.5)
t(6.2, 2.85, 'current position, so each R is the occurrence we are at.', 10.5)
ax.plot([0.1, 12.9], [2.35, 2.35], color='#e1e4e8', lw=1.2)
t(0.1, 1.95, 'Why it matters (jill, measured): between two single-place pieces the real route has 2-194 steps (median ~34),', 10, INK)
t(0.1, 1.6, 'with a fork at about half of them. Our window version judges only at X and must align X...Z in one go.', 10, INK)
t(0.1, 1.05, '"Occurs once" is only the starting foothold, not a tuned number: without one known place there is no', 10, MUTED)
t(0.1, 0.7, 'position to carry. A piece with 2 places could start at both; the wrong one should stop matching soon (untested).', 10, MUTED)
fig.savefig('viz/graph_method/carry_position.png', dpi=140, bbox_inches='tight')
