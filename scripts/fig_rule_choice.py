"""The one decision, drawn: may a walk reuse a repeat piece that SPAdes already put inside another contig?"""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREY, INK, MUTED, RED, GREEN = '#257de0', '#f47230', '#9aa0aa', '#1f2328', '#5f6670', '#d64545', '#008a17'
fig, ax = plt.subplots(figsize=(13, 7.6)); ax.set_xlim(0, 13); ax.set_ylim(0, 7.6); ax.axis('off')
def box(x, y, w, c, lab, h=0.42):
    ax.add_patch(Rectangle((x, y - h/2), w, h, facecolor=c, edgecolor='white', lw=1.6, zorder=3))
    ax.text(x + w/2, y, lab, ha='center', va='center', color='white', weight='bold', fontsize=11, zorder=4)
def t(x, y, s, size=10.5, c=INK, w='normal', ha='left'):
    ax.text(x, y, s, fontsize=size, color=c, weight=w, ha=ha, va='center', zorder=5)
def arr(x0, y0, x1, y1, c, ls='-'):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=14, color=c, lw=2, ls=ls, zorder=2))

t(0.2, 7.3, 'The one decision', 14, w='bold')
t(0.2, 6.65, 'True genome', 10.5, MUTED)
box(2.2, 6.65, 1.4, BLUE, 'X'); box(3.6, 6.65, 0.9, GREY, 'R'); box(4.5, 6.65, 1.4, BLUE, 'Z')
t(6.2, 6.65, '. . .', 12, MUTED); box(7.0, 6.65, 1.4, ORANGE, 'Y1'); box(8.4, 6.65, 0.9, GREY, 'R'); box(9.3, 6.65, 1.4, ORANGE, 'Y2')
t(11.0, 6.65, 'R occurs twice', 10, GREY, 'bold')
t(0.2, 5.7, 'SPAdes pieces', 10.5, MUTED)
box(2.2, 5.7, 1.4, BLUE, 'X'); box(4.5, 5.7, 1.4, BLUE, 'Z')
box(7.0, 5.7, 1.4, ORANGE, 'Y1'); box(8.4, 5.7, 0.9, GREY, 'R'); box(9.3, 5.7, 1.4, ORANGE, 'Y2')
t(7.0, 5.2, 'one piece "Y": SPAdes used its only copy of R in here', 9.5, MUTED)
t(2.2, 5.2, 'X and Z: separate pieces', 9.5, MUTED)
ax.plot([0.2, 12.8], [4.7, 4.7], color='#e1e4e8', lw=1.2)

# left: what we ran
t(0.2, 4.2, 'What we just ran:\nno SPAdes piece may be entered in the middle', 11.5, RED, 'bold')
box(0.6, 3.4, 1.4, BLUE, 'X'); box(4.3, 3.4, 1.4, BLUE, 'Z')
box(2.3, 2.5, 0.6, ORANGE, ''); box(2.9, 2.5, 0.8, GREY, 'R'); box(3.7, 2.5, 0.6, ORANGE, '')
arr(2.0, 3.35, 2.9, 2.75, RED, '--'); t(2.15, 3.55, 'X', 1, RED)
ax.text(3.3, 3.75, 'blocked', fontsize=10, color=RED, weight='bold', ha='center')
t(0.6, 1.7, 'X -> R -> Z would go through the middle of Y,\nso X and Z stay apart.', 10)
t(0.6, 0.75, 'Human result: 0-3 joins, 210 kb = SPAdes alone\n(92 of 94 walks stopped exactly like this).', 10, MUTED)

# right: proposal
t(6.9, 4.2, 'Proposed:\nR may be used again (it really occurs twice)', 11.5, GREEN, 'bold')
box(7.2, 3.4, 1.4, BLUE, 'X'); box(8.6, 3.4, 0.9, GREY, 'R'); box(9.5, 3.4, 1.4, BLUE, 'Z')
box(7.8, 2.5, 1.4, ORANGE, 'Y1'); box(9.2, 2.5, 0.9, GREY, 'R'); box(10.1, 2.5, 1.4, ORANGE, 'Y2')
t(11.1, 3.4, 'X, R, Z joined', 10, GREEN, 'bold'); t(11.6, 2.5, 'Y still whole', 10, GREEN, 'bold')
t(7.2, 1.7, 'Pieces that occur once (X, Z, Y1, Y2) are never cut.\nOnly repeat pieces like R can be used a second time.', 10)
t(7.2, 0.75, 'graph_resolve.py already works this way. Human result:\nperfect guide 342 kb, chimp 253 kb (1-2 wrong joins).', 10, MUTED)
fig.savefig('viz/graph_method/rule_choice.png', dpi=140, bbox_inches='tight')
