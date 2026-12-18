"""One-page picture: what each guide method does, the spec vs what is built, and the failure modes,
each with the measured number from our runs."""
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, FancyBboxPatch

BLUE, ORANGE, RED, GREY, INK, MUTED, GREEN = '#257de0', '#f47230', '#d64545', '#9aa0aa', '#1f2328', '#5f6670', '#008a17'
fig = plt.figure(figsize=(14, 15.5))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 14); ax.set_ylim(0, 15.5); ax.axis('off')

def box(x, y, w, h=0.3, c=BLUE, lab=None, tc='white'):
    ax.add_patch(Rectangle((x, y - h/2), w, h, facecolor=c, edgecolor='white', lw=1.2, zorder=3))
    if lab: ax.text(x + w/2, y, lab, ha='center', va='center', color=tc, fontsize=9.5, weight='bold', zorder=4)
def arrow(x0, y0, x1, y1, c=INK, ls='-'):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=11, color=c, lw=1.3, ls=ls, zorder=2))
def txt(x, y, s, size=9.5, c=INK, w='normal', ha='left'):
    ax.text(x, y, s, fontsize=size, color=c, weight=w, ha=ha, va='top', zorder=5, linespacing=1.35)
def card(x, y, w, h):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.02,rounding_size=0.12', facecolor='#f6f7f9', edgecolor='#e1e4e8', zorder=0))

# ---------------- A: what each method does ----------------
txt(0.3, 15.3, 'A.  Three ways to use the guide on the same SPAdes graph', 14, w='bold')
cols = [(0.3, 'SPAdes + guide  (--untrusted-contigs)'), (4.85, 'GraphAligner  (baseline we built)'), (9.4, 'Ours  (graph_resolve.py)')]
for x, t in cols:
    card(x, 10.75, 4.3, 4.15); txt(x + 0.15, 14.75, t, 11, w='bold')
# SPAdes + guide
x = 0.3
box(x + 0.3, 13.95, 3.7, 0.2, GREY); txt(x + 0.3, 14.3, 'guide, fed to SPAdes as one long read', 8.5, MUTED)
box(x + 0.3, 13.35, 1.3, c=BLUE, lab='A'); box(x + 1.6, 13.35, 1.1, c=RED, lab='guide'); box(x + 2.7, 13.35, 1.3, c=BLUE, lab='B')
txt(x + 0.3, 12.95, 'Fills gaps between pieces with GUIDE letters\n(red), and uses the guide to pick at forks.', 9.5)
txt(x + 0.3, 12.1, 'JKD6159, measured:\n  179 gaps closed, +26.9 kb of sequence\n  errors 5.1 -> 26.3 per 100 kb (x5)\n  misassemblies 2 -> 5,  NGA50 20.7 -> 83.0 kb', 9, MUTED)
# GraphAligner
x = 4.85
box(x + 0.3, 13.95, 3.7, 0.2, GREY); txt(x + 0.3, 14.3, 'guide', 8.5, MUTED)
box(x + 0.3, 13.25, 1.0, lab='A'); box(x + 1.6, 13.25, 0.9, c=GREY, lab='R'); box(x + 2.9, 13.55, 0.9, lab='B'); box(x + 2.9, 12.95, 0.9, c=ORANGE, lab='C')
arrow(x + 1.3, 13.25, x + 1.6, 13.25); arrow(x + 2.5, 13.25, x + 2.9, 13.55); arrow(x + 2.5, 13.25, x + 2.9, 12.95)
ax.plot([x + 0.4, x + 2.0, x + 3.6], [13.78, 13.45, 13.72], color=GREEN, lw=2, ls='--', zorder=4)
txt(x + 0.3, 12.65, 'Aligns the whole guide to the graph at once;\nthe path it takes picks the forks.\nOnly read letters, only existing links.', 9.5)
txt(x + 0.3, 11.65, 'Syn3B: both forks right -> 1 piece, 543 kb\n  (long-read Flye: 543 kb)\nJKD6159: 0 joins (2 votes conflict)', 9, MUTED)
# Ours
x = 9.4
box(x + 0.3, 13.25, 1.0, lab='A'); box(x + 1.6, 13.25, 0.9, c=GREY, lab='R'); box(x + 2.9, 13.55, 0.9, lab='B'); box(x + 2.9, 12.95, 0.9, c=ORANGE, lab='C')
arrow(x + 1.3, 13.25, x + 1.6, 13.25); arrow(x + 2.5, 13.25, x + 2.9, 13.55); arrow(x + 2.5, 13.25, x + 2.9, 12.95)
ax.add_patch(Rectangle((x + 0.95, 13.85), 2.75, 0.14, facecolor=BLUE, alpha=0.35, zorder=2)); txt(x + 0.95, 14.3, 'window: end of A + all of R + start of B', 8.5, MUTED)
txt(x + 0.3, 12.65, 'Each fork judged on its own: align each\nwindow to the guide, best wins, and both\npieces must pick each other.', 9.5)
txt(x + 0.3, 11.65, 'Syn3B: 1 of 2 forks (other missed by 1 bp)\n  -> 321 kb\nJKD6159: 2 joins, both right -> 20.2 kb', 9, MUTED)
txt(0.3, 10.6, 'Only SPAdes + guide writes guide letters into the genome. That is why it looks best on JKD6159, and also why its errors go up x5.', 10, RED, 'bold')

# ---------------- B: your method vs what is built ----------------
txt(0.3, 10.05, "B.  Your method, and the two versions jill built", 14, w='bold')
rows = ['decides at', 'scores a choice by', 'matching', 'repeats / copies', 'checked?']
spec = ['every fork', 'alignment of the sequence\naround the fork to the full guide', 'trie (exact)', 'Eulerian walk', '-']
walk = ['every fork', 'best alignment of >=100 bp before +\n>=100 bp after the fork (up to 20 kb)', 'alignment (minimap2)', 'each unitig used as often\nas read depth says', 'running now; I have NOT\nchecked it yet']
res = ['only where a single-copy\ncontig ends', '1 kb + whole repeat + 1 kb;\nboth ends must agree', 'alignment (minimap2)', 'joins only, no full walk', 'checked: 3 bugs found,\nfixed in v4']
heads = ['your spec', 'graph_walk.py  (literal)', 'graph_resolve.py  (restricted)']
X = [0.3, 2.4, 5.9, 9.8]; y0 = 9.55
for xh, h in zip(X[1:], heads): txt(xh, y0, h, 10.5, w='bold')
for i, r in enumerate(rows):
    y = y0 - 0.42 - i * 0.62
    ax.plot([0.3, 13.7], [y + 0.08, y + 0.08], color='#e1e4e8', lw=1)
    txt(X[0], y, r, 9.5, MUTED, 'bold')
    for xc, col in zip(X[1:], (spec, walk, res)):
        txt(xc, y, col[i], 9.2, RED if (col is spec and i == 2) else INK)
txt(0.3, 6.15, 'Trie fails here: our guides are 96.7-98.7% identical, so a 1 kb stretch almost never matches exactly; both versions align instead.', 9.5, MUTED)

# ---------------- C: failure modes ----------------
txt(0.3, 5.7, 'C.  Failure modes, each measured on our data', 14, w='bold')
P = [(0.3, 5.25), (4.85, 5.25), (9.4, 5.25), (0.3, 2.65), (4.85, 2.65), (9.4, 2.65)]
for (x, y) in P: card(x, y - 2.45, 4.3, 2.4)
def panel(k, title, draw, real, who):
    x, y = P[k]
    txt(x + 0.15, y - 0.1, f'{k + 1}. {title}', 10.5, w='bold'); draw(x, y - 0.85)
    txt(x + 0.15, y - 1.35, real, 9, INK); txt(x + 0.15, y - 2.05, who, 8.5, MUTED)
def d1(x, y):
    box(x + 0.4, y, 1.2, lab='A'); box(x + 2.5, y, 1.2, lab='B'); txt(x + 1.85, y + 0.2, 'no link', 9, RED, 'bold')
panel(0, 'No link to follow', d1, 'JKD6159: 69% of the sequence sits in\npieces with no link at either end.', 'hurts: ours, GraphAligner (they never invent a link)')
def d2(x, y):
    box(x + 0.3, y + 0.25, 3.6, 0.16, GREY); box(x + 1.5, y + 0.25, 0.8, 0.16, RED)
    box(x + 0.3, y - 0.12, 1.2, lab='A'); box(x + 2.3, y - 0.12, 1.6, lab='R + B')
    txt(x + 1.9, y + 0.02, 'extra\ngenes', 8, RED, 'bold', 'center')
panel(1, 'Guide has extra sequence at the fork', d2, 'Syn3B: alignment reaches 199 bp into\nthe far side, 200 needed -> no decision.', 'hurts: ours (fixed threshold)')
def d3(x, y):
    box(x + 0.3, y + 0.2, 3.6, 0.16, GREY); box(x + 0.3, y - 0.15, 1.2, lab='A'); box(x + 2.7, y - 0.15, 1.2, lab='B')
    txt(x + 1.6, y + 0.12, '? ? ?', 10, RED, 'bold')
panel(2, 'Guide too distant', d3, 'rat: 89.5% identical, 0.7% of it aligns\n-> 0 decisions.', 'hurts: every guide method')
def d4(x, y):
    txt(x + 0.3, y + 0.45, 'guide', 8.5, MUTED); box(x + 0.9, y + 0.33, 0.8, 0.22, BLUE, 'A'); box(x + 1.7, y + 0.33, 0.8, 0.22, ORANGE, 'C')
    txt(x + 0.3, y + 0.02, 'truth', 8.5, MUTED); box(x + 0.9, y - 0.1, 0.8, 0.22, BLUE, 'A'); box(x + 1.7, y - 0.1, 0.8, 0.22, BLUE, 'B')
    txt(x + 2.7, y + 0.3, 'follows guide\n-> joins A-C', 8.5, RED, 'bold')
panel(3, 'Guide order differs from truth', d4, 'Wrong joins: chimp 2 of 7, orangutan 1 of 6.\n(cause of each not traced yet)', 'hurts: every guide method; the risk grows with distance')
def d5(x, y):
    for i in range(3): box(x + 0.3 + i * 1.25, y, 1.0, c=GREY, lab='R')
    txt(x + 0.3, y + 0.42, 'depth says 15 copies, genome has 6', 8.5, RED, 'bold')
panel(4, 'Copy count from read depth is wrong', d5, 'JKD6159 NODE_172: depth 320 vs 21 per\ncopy -> 15; real full-length copies: 6.', 'hurts: graph_walk.py (uses depth for copies)')
def d6(x, y):
    box(x + 0.3, y, 1.2, lab='A'); box(x + 2.7, y, 1.2, lab='B')
    arrow(x + 1.55, y + 0.12, x + 2.65, y + 0.12, GREEN); arrow(x + 2.65, y - 0.12, x + 1.55, y - 0.12, RED, '--')
    txt(x + 0.3, y + 0.42, 'A picks B, B does not pick A', 8.5, RED, 'bold')
panel(5, 'The two ends disagree', d6, 'Perfect guide: 77 of 78 ends pick a winner,\nonly 20 pairs agree -> rest dropped.', 'hurts: graph_resolve.py (cause not found yet)')
fig.savefig('viz/graph_method/methods_failures.png', dpi=130)
