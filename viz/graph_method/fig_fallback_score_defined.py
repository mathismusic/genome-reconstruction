"""Sketch (no data): how the fallback score of one candidate route is computed in scripts/graph_resolve.py v7
(window_score + the fallback's decision rule)."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch

BLUE, AQUA, ORANGE, PURPLE, GREY, RED, GREEN = '#257de0', '#00b894', '#f47230', '#8e6cc9', '#8a93a6', '#dc3c3d', '#2e9e5b'
TEXT, TEXT2, TRACK, LGREY = '#191919', '#666666', '#eef0f4', '#c9ced8'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def box(ax, x0, x1, y, c, label, h=0.07, tc='white', fs=10.5):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=c, ec='white', lw=1.5))
    ax.text((x0 + x1) / 2, y, label, ha='center', va='center', color=tc, fontweight='bold', fontsize=fs)


def step(ax, y, n, t):
    ax.text(0.0, y, n, fontsize=13, fontweight='bold', color='white', va='center', ha='center',
            bbox=dict(boxstyle='circle,pad=0.25', fc=TEXT, ec='none'))
    ax.text(0.025, y, t, fontsize=11, color=TEXT, va='center')


fig = plt.figure(figsize=(19, 11), dpi=150)
ax = fig.add_axes([0.03, 0.05, 0.62, 0.85]); ax.set_xlim(-0.02, 1); ax.set_ylim(0, 1); ax.axis('off')
fig.text(0.03, 0.95, 'Sketch: the fallback score of one candidate route (from anchor end X to anchor Y)',
         fontsize=18, fontweight='bold', color=TEXT)

step(ax, 0.95, '1', 'In the assembly graph: X ends, the route runs through repeat pieces r1, r2, and enters anchor Y.')
box(ax, 0.03, 0.33, 0.87, BLUE, 'anchor X'); box(ax, 0.33, 0.43, 0.87, GREY, 'r1'); box(ax, 0.43, 0.53, 0.87, GREY, 'r2')
box(ax, 0.53, 0.90, 0.87, AQUA, 'anchor Y')

step(ax, 0.76, '2', "Build the route's WINDOW: last 1,000 letters of X + the route's letters + first 1,000 letters of Y.")
box(ax, 0.13, 0.33, 0.68, BLUE, 'X: last 1,000'); box(ax, 0.33, 0.53, 0.68, GREY, 'route letters')
box(ax, 0.53, 0.73, 0.68, AQUA, 'Y: first 1,000')
ax.plot([0.33, 0.33], [0.62, 0.74], color=RED, lw=2, ls=':'); ax.text(0.33, 0.605, 'branch point', ha='center', fontsize=9.5, color=RED, va='top')
ax.plot([0.53 + 0.04, 0.53 + 0.04], [0.62, 0.74], color=RED, lw=2, ls=':'); ax.text(0.57, 0.605, '200 letters into Y', ha='left', fontsize=9.5, color=RED, va='top')

step(ax, 0.52, '3', "Take the GUIDE STRETCH: the guide's letters from the PLACE where X's end matches the guide, 20,000 letters onward.")
ax.add_patch(Rectangle((0.03, 0.40), 0.95, 0.07, fc=TRACK, ec='none'))
box(ax, 0.03, 0.12, 0.435, BLUE, 'place', fs=9.5); box(ax, 0.12, 0.98, 0.435, LGREY, 'guide letters after the place (20,000)', tc=TEXT2)

step(ax, 0.30, '4', 'Align window to stretch. An alignment COUNTS only if it (a) runs the same direction, (b) covers the')
ax.text(0.025, 0.26, 'branch point, and (c) reaches at least 200 letters into Y. SCORE = matching letters of the best counting', fontsize=11, color=TEXT, va='center')
ax.text(0.025, 0.225, 'alignment (letters equal in window and guide), best over all of X\'s places; 0 if no alignment counts.', fontsize=11, color=TEXT, va='center')
ax.add_patch(Polygon([[0.13, 0.645], [0.73, 0.645], [0.81, 0.47], [0.03, 0.47]], closed=True, fc=GREEN, alpha=0.13, ec='none'))
ax.text(0.42, 0.555, 'alignment', ha='center', fontsize=10, color=GREEN, fontweight='bold')

ax.text(0.0, 0.11, 'Note: X\'s part is the same in every candidate window of this end, and the route letters are repeats that may appear in the guide anyway,\n'
        'so only Y\'s part tells candidates apart, and only 200 of its letters are required.', fontsize=10.5, color=TEXT2, va='center', linespacing=1.4)

ax2 = fig.add_axes([0.70, 0.18, 0.28, 0.6])
cands = [('Y', 3100, AQUA), ('Z', 2400, ORANGE), ('W', 0, PURPLE)]
for i, (n, v, c) in enumerate(cands):
    ax2.bar(i, v, 0.6, color=c, edgecolor='white', lw=1.5); ax2.text(i, v + 60, str(v), ha='center', fontsize=10.5)
ax2.set_xticks(range(3)); ax2.set_xticklabels([f'route to {n}' for n, _, _ in cands])
ax2.set_ylabel('fallback score (matching letters)'); ax2.set_ylim(0, 3800)
for s in ('top', 'right'): ax2.spines[s].set_visible(False)
ax2.text(0, 1.2, 'Step 5, the decision (illustrative numbers)', transform=ax2.transAxes, fontsize=13, fontweight='bold', color=TEXT)
ax2.text(0, 1.17, 'The fallback lists ONE route per reachable anchor (the shortest)\n'
         'and scores each. X picks the top route if its score is above 0 and\n'
         'strictly higher than the second best; otherwise X picks nothing.\n'
         'A join is made only if the anchor X picked also picks X.', transform=ax2.transAxes, fontsize=10.5,
         color=TEXT2, va='top', linespacing=1.4)
fig.savefig('viz/graph_method/fallback_score_defined.png')
print('wrote viz/graph_method/fallback_score_defined.png')
