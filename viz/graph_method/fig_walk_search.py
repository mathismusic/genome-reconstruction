"""Why graph_resolve's candidate search misses true neighbours (human window, all 76 anchor ends with a
true neighbour), and the sketch of the proposed fix: let the guide choose the route, not shortness."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.path import Path
from matplotlib.patches import PathPatch

BLUE, ORANGE, GREY, RED, GREEN = '#257de0', '#f47230', '#8a93a6', '#dc3c3d', '#16a37a'
TEXT, TEXT2, LIGHT = '#191919', '#666666', '#d9dce3'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})
fig = plt.figure(figsize=(20, 7.6), dpi=150)

ax = fig.add_axes([0.02, 0.06, 0.45, 0.74]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
fig.text(0.02, 0.93, 'Sketch: the search keeps only the shortest route', fontsize=15, fontweight='bold', color=TEXT)
fig.text(0.02, 0.915, 'Between anchors A and B the repeats offer many routes. The search offers the shortest (red); the true\n'
         'route (green) is often longer. Proposed: align the guide stretch after A to the graph and take its route.',
         fontsize=11, color=TEXT2, va='top', linespacing=1.35)
def bar(x0, x1, y, c, lab):
    ax.add_patch(Rectangle((x0, y - 0.06), x1 - x0, 0.12, fc=c, ec='white', lw=2))
    ax.text((x0 + x1) / 2, y, lab, ha='center', va='center', color='white', fontweight='bold')
bar(0.0, 0.18, 0.45, BLUE, 'anchor A'); bar(0.82, 1.0, 0.45, BLUE, 'anchor B')
for x, y in [(0.30, 0.45), (0.42, 0.45), (0.54, 0.45), (0.66, 0.45), (0.36, 0.75), (0.50, 0.80), (0.64, 0.75)]:
    ax.add_patch(Rectangle((x - 0.03, y - 0.035), 0.06, 0.07, fc=ORANGE, ec='white', lw=1.5))
def route(pts, c, ls='-'):
    ax.add_patch(PathPatch(Path(pts, [Path.MOVETO] + [Path.CURVE3] * (len(pts) - 1)), fc='none', ec=c, lw=3, ls=ls))
ax.plot([0.18, 0.82], [0.45, 0.45], color=RED, lw=3, zorder=0)
route([(0.18, 0.49), (0.27, 0.80), (0.50, 0.86), (0.73, 0.80), (0.82, 0.49)], GREEN)
ax.text(0.50, 0.34, 'shortest route: offered now, not the truth', ha='center', color=RED)
ax.text(0.50, 0.92, 'true route: longer, through other copies', ha='center', color=GREEN)
ax.add_patch(Rectangle((0.0, 0.10), 1.0, 0.05, fc=LIGHT, ec='none'))
ax.text(0.5, 0.125, 'guide, starting where A aligns: its alignment to the graph follows the green route', ha='center', va='center', color=TEXT2, fontsize=10)

ax = fig.add_axes([0.55, 0.12, 0.43, 0.64])
fig.text(0.55, 0.93, 'Real data: what blocks the true neighbour (perfect guide case)', fontsize=15, fontweight='bold', color=TEXT)
fig.text(0.55, 0.915, 'Human window, all 76 anchor ends that have a true neighbour; true route found by aligning the true\n'
         'sequence to the graph. Not one is blocked by the 20 kb limit or by a one-copy piece.',
         fontsize=11, color=TEXT2, va='top', linespacing=1.35)
rows = [('search offers the true route', [(47, GREEN, '')]),
        ('true neighbour offered,\nby a wrong route', [(11, RED, 'true route longer than shortest'), (9, ORANGE, 'true route crosses a repeat\npiece an anchor ends on'),
                                                       (1, GREY, 'loop'), (1, LIGHT, '?')]),
        ('true neighbour\nnot offered', [(7, ORANGE, '')])]
for i, (lab, segs) in enumerate(rows):
    y, x = 2 - i, 0
    for n, c, sl in segs:
        ax.barh(y, n, left=x, color=c, height=0.55, edgecolor='white', linewidth=2)
        if n >= 7: ax.text(x + n / 2, y, str(n), ha='center', va='center', color='white', fontweight='bold')
        x += n
    ax.text(x + 0.8, y, f'{x}', va='center', color=TEXT)
ax.set_yticks([2, 1, 0]); ax.set_yticklabels([r[0] for r in rows]); ax.set_xlim(0, 56)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.set_xlabel('anchor ends', color=TEXT2)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=RED, label='true route is longer than the shortest one'),
                   Patch(color=ORANGE, label='true route crosses a short repeat piece some anchor ends on'),
                   Patch(color=GREY, label='true route loops (tandem repeat)'), Patch(color=LIGHT, label='unexplained')],
          frameon=False, loc='lower right', fontsize=9.5)
fig.text(0.55, 0.02, 'Letting the search pass through those repeat pieces: 6 of the 7 "not offered" fixed, but only 1 of the 22 wrong routes.',
         fontsize=10.5, color=TEXT)
fig.savefig('viz/graph_method/walk_search.png', facecolor='white')
print('ok')
