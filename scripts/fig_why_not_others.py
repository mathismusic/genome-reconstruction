"""Why the guide does not help rat, Syn3B and JKD6159 (numbers from v5 logs, the JKD GFA, and the Syn3B debug dump)."""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

INK, MUTED, BLUE, GREY, ORANGE, RED = '#1f2328', '#5f6670', '#257de0', '#9aa0aa', '#f47230', '#d64545'
fig = plt.figure(figsize=(15, 4.6))
def t(ax, x, y, s, size=10, c=INK, w='normal', ha='left'):
    ax.text(x, y, s, fontsize=size, color=c, weight=w, ha=ha, va='center')

# JKD6159: what each of the 432 contig ends runs into
ax = fig.add_axes([0.03, 0.12, 0.29, 0.62]); ax.axis('off'); ax.set_xlim(0, 432); ax.set_ylim(0, 4)
t(ax, 0, 4.35, 'JKD6159: the graph has no fork to choose at', 12, w='bold')
parts = [(399, GREY, '399 dead ends'), (28, BLUE, '28'), (5, ORANGE, '')]
x = 0
for n, c, lab in parts:
    ax.add_patch(Rectangle((x, 2.2), n, 0.9, facecolor=c, edgecolor='white', lw=1.5)); x += n
t(ax, 199, 2.65, '399 dead ends', 11, 'white', 'bold', 'center')
t(ax, 0, 1.55, 'Of 432 contig ends, 399 have NO link out in the assembly graph.', 9.5)
t(ax, 0, 1.1, 'Only 28 (blue) lead to a choice; we join 2 pairs there.', 9.5)
t(ax, 0, 0.5, 'Nothing to pick from, so no graph method can help.', 9.5, MUTED)
t(ax, 0, 0.1, 'Only pasting guide letters closes these (SPAdes+guide: 5x more errors).', 9.5, MUTED)

# Syn3B: a deletion right next to the repeat breaks the alignment
ax = fig.add_axes([0.36, 0.12, 0.33, 0.62]); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 4)
t(ax, 0, 4.35, 'Syn3B: the last junction sits next to a deletion', 12, w='bold')
t(ax, 0, 3.2, 'guide', 9.5, MUTED); t(ax, 0, 2.2, 'Syn3B', 9.5, MUTED)
for x0, w, c, lab in [(1.2, 2.2, BLUE, 'contig 1'), (3.4, 2.4, RED, '4.4 kb gone'), (5.8, 0.4, BLUE, ''), (6.2, 1.4, GREY, 'repeat'), (7.6, 2.0, BLUE, 'contig 2')]:
    ax.add_patch(Rectangle((x0, 2.95), w, 0.5, facecolor=c, edgecolor='white', lw=1.5)); t(ax, x0 + w / 2, 3.2, lab, 9, 'white', 'bold', 'center')
for x0, w, c, lab in [(1.2, 2.2, BLUE, 'contig 1'), (3.4, 0.4, BLUE, ''), (3.8, 1.4, GREY, 'repeat'), (5.2, 2.0, BLUE, 'contig 2')]:
    ax.add_patch(Rectangle((x0, 1.95), w, 0.5, facecolor=c, edgecolor='white', lw=1.5)); t(ax, x0 + w / 2, 2.2, lab, 9, 'white', 'bold', 'center')
t(ax, 0, 1.25, 'Syn3B was made by deleting genes. Here the deletion is 199 bp from the', 9.5)
t(ax, 0, 0.85, 'contig end, so no single alignment runs through the junction.', 9.5)
t(ax, 0, 0.25, 'Fix (proposal): accept 2 pieces in order with a gap only in the guide.', 9.5, MUTED)

# rat: nothing aligns
ax = fig.add_axes([0.72, 0.12, 0.27, 0.62]); ax.axis('off'); ax.set_xlim(0, 10); ax.set_ylim(0, 4)
t(ax, 0, 4.35, 'Rat: the guide is too far away', 12, w='bold')
t(ax, 0, 3.0, '0 of 78', 30, BLUE, 'bold')
t(ax, 0, 2.15, 'contig ends find any place in the rat guide.', 10)
t(ax, 0, 1.55, 'Only 0.66% of the human window aligns to rat at all.', 9.5)
t(ax, 0, 0.95, 'With no place, there is nothing to judge against.', 9.5, MUTED)
t(ax, 0, 0.35, 'GraphAligner finds 3 joins here (NGA50 unchanged).', 9.5, MUTED)
fig.suptitle('Why the guide does not help the other three cases', fontsize=13.5, weight='bold', x=0.03, ha='left', color=INK)
fig.savefig('viz/graph_method/why_not_others.png', dpi=140, bbox_inches='tight')
