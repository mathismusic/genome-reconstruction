"""Held-out D. melanogaster (guide D. simulans): every join of the frozen method, walk length vs true distance.
Data: viz/graph_method/data/dmel_dsim_join_lengths.txt (per-join check against the truth window)."""
import re
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

INK, MUTED, BLUE, GREY, RED, ORANGE, GREEN = '#1f2328', '#5f6670', '#257de0', '#9aa0aa', '#d64545', '#f47230', '#008a17'
rows = []
for l in open('viz/graph_method/data/dmel_dsim_join_lengths.txt'):
    m = re.match(r'(\S+) -> (\S+): decided by (\w\w); walk interior\s+(-?\d+), true distance\s+(\d+)', l)
    rows.append((m[1].replace('NODE_', ''), m[2].replace('NODE_', ''), m[3], int(m[4]), int(m[5])))
rows.sort(key=lambda r: r[4] - r[3])
fig = plt.figure(figsize=(15, 6))
# sketch
ax = fig.add_axes([0.02, 0.1, 0.36, 0.75]); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 6)
ax.text(0, 5.8, 'What goes wrong: a shortcut through a repeat', fontsize=12.5, weight='bold', color=INK)
def bar(x, y, w, c, lab):
    ax.add_patch(Rectangle((x, y), w, 0.5, facecolor=c, edgecolor='white', lw=1.2)); ax.text(x + w / 2, y + 0.25, lab, ha='center', va='center', color='white', weight='bold', fontsize=9.5)
ax.text(0, 4.85, 'truth', fontsize=9.5, color=MUTED)
bar(0.9, 4.6, 1.3, BLUE, 'contig A'); bar(2.2, 4.6, 0.7, GREY, 'end'); bar(2.9, 4.6, 3.6, ORANGE, 'repeat body: 2-11 kb'); bar(6.5, 4.6, 0.7, GREY, 'end'); bar(7.2, 4.6, 1.3, BLUE, 'contig B')
ax.text(0, 3.35, 'graph', fontsize=9.5, color=MUTED)
bar(1.2, 3.1, 1.6, BLUE, 'A'); bar(4.0, 3.1, 0.6, GREY, 'end'); bar(6.3, 3.1, 1.6, BLUE, 'B'); bar(3.8, 1.9, 1.0, ORANGE, 'body')
for (x0, y0), (x1, y1), c, cs in [((2.8, 3.35), (4.0, 3.35), INK, 'arc3'), ((4.6, 3.35), (6.3, 3.35), RED, 'arc3'), ((4.3, 3.1), (4.1, 2.4), INK, 'arc3,rad=0.4'), ((4.5, 2.4), (4.4, 3.1), INK, 'arc3,rad=0.4')]:
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=12, color=c, connectionstyle=cs, lw=1.4))
ax.text(5.45, 3.6, 'shortcut', color=RED, fontsize=9.5, ha='center')
ax.text(0, 1.3, 'The shortcut runs through short multi-copy pieces (2-10x depth,\n'
        '6-21 copies in the truth): likely a transposon end (not proven).\n'
        'Real route: A, end, body, end, B. Shortest: A, end, B (~280 bp).\n'
        'The fallback tries only the shortest route; where the guide also\n'
        'lacks the body, or v7\'s looser rule applies, the short route scores.', fontsize=9, color=INK, va='top')
# real data
ax2 = fig.add_axes([0.5, 0.14, 0.48, 0.68])
y = range(len(rows))
for i, (a, b, src, wl, tl) in enumerate(rows):
    bad = tl - wl > 1000
    ax2.barh(i + 0.18, tl / 1000, height=0.34, color=GREY, zorder=3)
    ax2.barh(i - 0.18, max(wl, 0) / 1000, height=0.34, color=RED if bad else BLUE, zorder=3)
    who = {'GG': 'guide walk', 'FF': 'fallback', 'GF': 'mixed', 'FG': 'mixed'}[src]
    ax2.text(-0.15, i, f'{a} to {b}  ({who})', ha='right', va='center', fontsize=8.8, color=RED if bad else INK)
ax2.set_yticks([]); ax2.set_xlim(0, 12); ax2.set_xlabel('length between the two contigs (kb)', color=MUTED)
ax2.spines[['top', 'right', 'left']].set_visible(False)
ax2.set_title('Real data: all 11 joins (D. melanogaster held-out, guide D. simulans)', loc='left', fontsize=12.5, weight='bold', color=INK, pad=44)
ax2.text(0, 1.02, 'grey = true distance; blue/red = what our walk put there (red: >1 kb too short = a misassembly).\n'
         'Every join has the right neighbour; 6 fill in too little. 4 of the 6 come from the fallback.', transform=ax2.transAxes, fontsize=9, color=MUTED, va='bottom')
fig.savefig('viz/graph_method/dmel_heldout_failure.png', dpi=135, bbox_inches='tight')
