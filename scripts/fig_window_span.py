"""Why the scoring window must span the whole repeat: sketch + the real Syn3B branch point.
Alignment blocks are minimap2 -x asm20 of graph_resolve's candidate windows against syn1.0."""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREY, INK, MUTED, LIGHT = '#257de0', '#f47230', '#9aa0aa', '#1f2328', '#6b7280', '#eef0f4'
fig, (a, b) = plt.subplots(2, 1, figsize=(11, 7.6), gridspec_kw={'height_ratios': [1, 1.15]})

# --- sketch -------------------------------------------------------------------------------
a.set_xlim(0, 10); a.set_ylim(0, 4.2); a.axis('off')
a.text(0, 4.1, 'The problem: a repeat R sits in two places, so the graph forks after it', fontsize=12.5, weight='bold', color=INK, va='top')
def seg(ax, x, y, w, lab, c, h=0.36):
    ax.add_patch(Rectangle((x, y - h/2), w, h, facecolor=c, edgecolor='white', lw=1.2))
    ax.text(x + w/2, y, lab, ha='center', va='center', color='white', weight='bold', fontsize=11)
a.text(0, 3.35, 'guide', color=MUTED, fontsize=10, va='center')
for x, w, l, c in [(1.0, 1.1, 'A', BLUE), (2.1, 1.2, 'R', GREY), (3.3, 1.1, 'B', BLUE), (5.2, 1.1, 'D', ORANGE), (6.3, 1.2, 'R', GREY), (7.5, 1.1, 'C', ORANGE)]:
    seg(a, x, 3.35, w, l, c)
a.text(4.75, 3.35, '...', ha='center', va='center', color=MUTED, fontsize=14)
a.text(0, 2.05, 'graph', color=MUTED, fontsize=10, va='center')
seg(a, 1.0, 2.05, 1.1, 'A', BLUE); seg(a, 2.6, 2.05, 1.2, 'R', GREY); seg(a, 4.3, 2.55, 1.1, 'B', BLUE); seg(a, 4.3, 1.55, 1.1, 'C', ORANGE)
for (x0, y0, x1, y1) in [(2.1, 2.05, 2.6, 2.05), (3.8, 2.05, 4.3, 2.55), (3.8, 2.05, 4.3, 1.55)]:
    a.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=12, color=INK, lw=1.2))
a.text(4.0, 2.05, '?', fontsize=15, weight='bold', color=INK, va='center')
a.text(6.0, 2.62, 'short window  (end of R + start of B or C):', fontsize=10, color=INK, va='center')
a.text(6.0, 2.3, 'both match the guide perfectly  ->  tie', fontsize=10, color=ORANGE, va='center', weight='bold')
a.text(6.0, 1.82, 'spanning window  (A + all of R + B or C):', fontsize=10, color=INK, va='center')
a.text(6.0, 1.5, 'only A-R-B matches in one piece  ->  B wins', fontsize=10, color=BLUE, va='center', weight='bold')
a.text(0, 0.55, "jill's graph_resolve.py already uses the spanning window: 1 kb of the contig before the fork, the whole repeat,\n"
       "1 kb of the next contig; one alignment must reach >= 200 bp into BOTH 1 kb ends.", fontsize=9.8, color=MUTED, va='center')

# --- real data ----------------------------------------------------------------------------
L, R, N = 1000, 5867, 6867
b.set_xlim(-1500, N + 200); b.set_ylim(-0.4, 3.3); b.axis('off')
b.text(-1500, 3.25, 'Real: Syn3B, the fork after contig NODE_1 (two candidate walks, each 6,867 bp)', fontsize=12.5, weight='bold', color=INK, va='top')
for x0, x1, lab in [(0, L, 'NODE_1 end (1 kb)'), (L, R, 'repeat, 4.9 kb'), (R, N, 'next contig start (1 kb)')]:
    b.add_patch(Rectangle((x0, -0.25), x1 - x0, 3.0, facecolor=LIGHT if lab.startswith('repeat') else '#f7f8fa', edgecolor='white', lw=2, zorder=0))
    b.text((x0 + x1) / 2, 2.62, lab, ha='center', va='center', fontsize=9.5, color=MUTED)
H = 0.22
def blk(y, q0, q1, c, lab):
    b.add_patch(Rectangle((q0, y - H/2), q1 - q0, H, facecolor=c, edgecolor='white', lw=0.8, zorder=3))
    b.text((q0 + q1) / 2, y + 0.24, lab, ha='center', va='center', fontsize=8.8, color=INK)
y1 = 1.85
b.text(-1450, y1, 'walk to NODE_2\n(picked)', fontsize=10, color=BLUE, weight='bold', va='center')
blk(y1, 418, N, BLUE, 'one piece: guide 91,154-97,604  ->  6,442 matching bases')
blk(y1, 0, 420, GREY, '')
y2 = 0.75
b.text(-1450, y2, 'walk back to\nNODE_1 start', fontsize=10, color=ORANGE, weight='bold', va='center')
blk(y2 + 0.17, 418, 5904, ORANGE, 'guide 92,117-97,604 (copy 1 of R)')
blk(y2 - 0.33, 923, 5989, ORANGE, '')
b.text((923 + 5989) / 2, y2 - 0.63, 'guide 637,180-642,246 (copy 2 of R)', ha='center', va='center', fontsize=8.8, color=INK)
blk(y2 + 0.17, 0, 420, GREY, '')
b.text(6380, y2 - 0.08, 'both stop\n<= 122 bp in\n-> score 0', ha='center', va='center', fontsize=9, color=ORANGE, weight='bold')
b.text(210, 0.1 + 2.0, 'grey: aligns 7 kb away\n(Syn3 deleted genes here)', fontsize=8, color=MUTED, ha='center', va='center')
fig.tight_layout()
fig.savefig('viz/graph_method/window_span.png', dpi=160, bbox_inches='tight')
