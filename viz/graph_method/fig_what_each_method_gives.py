"""What 'sequence' means, what SPAdes / RagTag / ours each output, and where ours loses decisions.
Sketch panels (no data) + real panels from the human 5 Mb window (chimp guide).
Needs the PAFs made by mapping each output to the truth (minimap2 -x asm5 --secondary=no), in PAF_DIR."""
import sys, collections
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

PAF_DIR = sys.argv[1]
BLUE, BLUE2, ORANGE, AQUA, YEL, GREY, RED = '#257de0', '#9cc3f0', '#f47230', '#00b894', '#f2a600', '#8a93a6', '#dc3c3d'
TEXT, TEXT2, TRACK, NFILL = '#191919', '#666666', '#eef0f4', '#d9dce3'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def title(ax, t, sub):
    ax.text(0, 1.13, t, transform=ax.transAxes, fontsize=15, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.11, sub, transform=ax.transAxes, fontsize=11, color=TEXT2, va='top', linespacing=1.35)


def bar(ax, x0, x1, y, c, label=None, h=0.09, hatch=None, tc='white'):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=c, ec='white', lw=1.2, hatch=hatch))
    if label: ax.text((x0 + x1) / 2, y, label, ha='center', va='center', color=tc, fontweight='bold', fontsize=11)


fig = plt.figure(figsize=(18, 15.5), dpi=150)
gs = fig.add_gridspec(3, 2, left=0.08, right=0.97, top=0.92, bottom=0.05, hspace=0.62, wspace=0.16,
                      height_ratios=[1.15, 1.0, 0.85])

# A: sketch, what each method outputs
ax = fig.add_subplot(gs[0, 0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, "Sketch: what 'sequence' means, and what each method gives you",
      'A genome is one long string of letters (A, C, G, T). Assembly tries to recover it. N means\n'
      '"a letter is here, but we don\'t know which". Coloured bar = known letters.')
rows = [0.86, 0.62, 0.38, 0.14]
for y, lab in zip(rows, ['true genome', 'SPAdes', 'RagTag', 'ours']):
    ax.text(-0.01, y, lab, ha='right', va='center', fontsize=12, color=TEXT)
segs = [('A', 0.02, 0.26, BLUE), ('R', 0.26, 0.36, GREY), ('B', 0.36, 0.60, AQUA), ('R', 0.60, 0.70, GREY), ('C', 0.70, 0.94, ORANGE)]
for n, a, b, c in segs: bar(ax, a, b, rows[0], c, n)
ax.text(0.14, rows[0] + 0.085, '…GATTACAGGCTTAC…', ha='center', fontsize=10, family='monospace', color=TEXT2)
for n, a, b, c in segs:
    if n != 'R': bar(ax, a + 0.01, b - 0.01, rows[1], c, n)
ax.text(0.48, rows[1] - 0.09, 'three separate pieces: the repeat R breaks them, and their order is unknown',
        ha='center', fontsize=10, color=TEXT2)
for n, a, b, c in segs:
    if n == 'R': bar(ax, a, b, rows[2], NFILL, 'NNNN', tc=TEXT2)
    else: bar(ax, a, b, rows[2], c, n)
ax.text(0.48, rows[2] - 0.09, 'one piece, right order, but the gaps are N: no new letters', ha='center', fontsize=10, color=TEXT2)
for n, a, b, c in segs[:3]: bar(ax, a, b, rows[3], c, n)
bar(ax, 0.71, 0.95, rows[3], ORANGE, 'C')
ax.text(0.48, rows[3] - 0.09, "A-R-B: real letters from the graph.  C: still separate, guide couldn't decide",
        ha='center', fontsize=10, color=TEXT2)

# D: sketch, the ambiguity
ax = fig.add_subplot(gs[0, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: what a guide cannot tell you: deleted, or wrong turn?',
      'Leaving repeat R there are two exits, Y and Z. Walk X-R-Z matches the guide only if we\n'
      'assume the descendant deleted "Y…R". Sometimes that is true, sometimes it is a wrong turn.')
yg, y1, y2 = 0.78, 0.48, 0.20
ax.add_patch(Rectangle((0.0, yg - 0.05), 1, 0.10, fc=TRACK, ec='none'))
for n, a, b, c in [('X', 0.02, 0.16, BLUE), ('R', 0.16, 0.28, GREY), ('Y', 0.28, 0.42, YEL), ('…', 0.42, 0.58, TRACK),
                   ('R', 0.58, 0.70, GREY), ('Z', 0.70, 0.84, ORANGE)]:
    bar(ax, a, b, yg, c, n, tc=TEXT2 if n == '…' else 'white')
ax.text(-0.01, yg, 'guide', ha='right', va='center', fontsize=12, color=TEXT)
for n, a, b, c in [('X', 0.02, 0.16, BLUE), ('R', 0.16, 0.28, GREY), ('Y', 0.28, 0.42, YEL)]: bar(ax, a, b, y1, c, n)
ax.text(-0.01, y1, 'walk 1', ha='right', va='center', fontsize=12, color=TEXT)
ax.text(0.47, y1, 'matches the guide end to end', va='center', fontsize=11, color=TEXT)
for n, a, b, c in [('X', 0.02, 0.16, BLUE), ('R', 0.16, 0.28, GREY), ('Z', 0.70, 0.84, ORANGE)]: bar(ax, a, b, y2, c, n)
ax.add_patch(FancyArrowPatch((0.28, y2), (0.70, y2), arrowstyle='-', ls='--', color=RED, lw=1.6,
                             connectionstyle='arc3,rad=-0.35'))
ax.text(0.49, y2 - 0.10, 'skips guide sequence "Y…R": a deletion in the descendant? or a wrong turn?',
        ha='center', fontsize=10.5, color=RED)
ax.text(-0.01, y2, 'walk 2', ha='right', va='center', fontsize=12, color=TEXT)
ax.text(0.86, y2, 'matches X-R\nand Z', va='center', fontsize=10.5, color=TEXT2)


# B: real tracks
def blocks(paf, minlen=3000):
    out = collections.defaultdict(list)
    for line in open(paf):
        f = line.split('\t')
        if int(f[11]) >= 20 and int(f[10]) >= minlen:
            out[f[0]].append((int(f[7]), int(f[8])))
    return out


def anchor_pos(paf):
    best = {}
    for line in open(paf):
        f = line.split('\t')
        if int(f[11]) >= 20 and int(f[10]) > best.get(f[0], (0,))[0]:
            best[f[0]] = (int(f[10]), int(f[7]), int(f[8]), f[4])
    strand.update({k: s for k, (_, _, _, s) in best.items()})
    return {k: (a, b) for k, (_, a, b, _) in best.items()}


strand = {}


ax = fig.add_subplot(gs[1, :]); ax.set_xlim(0, 5.0); ax.set_ylim(0, 1)
for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
ax.set_yticks([]); ax.set_xlabel('position in the true human sequence (Mb)', color=TEXT2)
title(ax, 'Real data: human 5 Mb window, chimp guide. Each colour change = a new output piece',
      'RagTag strings the same SPAdes pieces into one, in the right order, with 64 runs of N between them (58 kb, 1.2% of it).\n'
      'Ours joins 7 places with real letters (5 right, 2 wrong) and leaves the other breaks as separate pieces.')
tracks = [(0.80, 'SPAdes', 'spades.paf'), (0.50, 'RagTag', 'ragtag.paf'), (0.20, 'ours', 'ours.paf')]
pal = [BLUE, BLUE2]
for y, lab, fn in tracks:
    ax.text(-0.04, y, lab, ha='right', va='center', fontsize=12, color=TEXT, transform=ax.transData)
    bl = blocks(f'{PAF_DIR}/{fn}')
    order = sorted(bl, key=lambda k: min(a for a, _ in bl[k]))
    for i, k in enumerate(order):
        for a, b in bl[k]:
            ax.add_patch(Rectangle((a / 1e6, y - 0.07), (b - a) / 1e6, 0.14, fc=pal[i % 2], ec='none'))
ctg = anchor_pos(f'{PAF_DIR}/spades.paf')
agp = [l.rstrip('\n').split('\t') for l in open(sys.argv[2]) if not l.startswith('#')]
ngaps = 0
for prev, gap, nxt in zip(agp, agp[1:], agp[2:]):
    if gap[4] in 'NU' and prev[5] in ctg and nxt[5] in ctg:
        (a1, b1), (a2, b2) = ctg[prev[5]], ctg[nxt[5]]
        x = (b1 + a2) / 2 if b1 <= a2 else (b2 + a1) / 2
        ax.plot([x / 1e6] * 2, [0.50 - 0.11, 0.50 + 0.11], color=TEXT, lw=0.9); ngaps += 1
pos = anchor_pos(f'{PAF_DIR}/ours_anchors.paf')
order = sorted(pos, key=lambda k: pos[k][0]); rank = {k: i for i, k in enumerate(order)}
seen, good, bad = set(), 0, 0
for line in open(sys.argv[3]):
    a, ao, b, bo = line.split('\t')[:4]
    key = frozenset([a, b])
    if key in seen: continue
    seen.add(key)
    d = 1 if (ao == '+') == (strand[a] == '+') else -1  # direction the walk travels along the truth
    ok = rank[b] == rank[a] + d and ((bo == '+') == (strand[b] == '+')) == (d == 1)
    good += ok; bad += not ok
    (a1, b1), (a2, b2) = pos[a], pos[b]
    x = (b1 + a2) / 2 if b1 <= a2 else (b2 + a1) / 2
    if ok:
        ax.plot(x / 1e6, 0.20 + 0.13, marker='v', color=TEXT, ms=8)
    else:
        for p in ((a1 + b1) / 2, (a2 + b2) / 2):
            ax.plot(p / 1e6, 0.20 + 0.13, marker='v', color=RED, ms=8)
ax.text(5.0, 0.80 + 0.12, '48 pieces', ha='right', fontsize=10, color=TEXT2)
ax.text(5.0, 0.50 + 0.14, f'| = run of N ({ngaps} drawn)', ha='right', fontsize=10, color=TEXT2)
ax.text(5.0, 0.02, f'▼ black = a right join ({good})    ▼ red = the two pieces of a wrong join ({bad})',
        ha='right', fontsize=10, color=TEXT2)
print('joins right/wrong', good, bad, 'N runs drawn', ngaps)

# C: funnel
ax = fig.add_subplot(gs[2, :])
title(ax, 'Real data: where our decisions get lost (human, 39 anchor contigs = 78 ends)',
      'Almost every end finds a winner, but a join needs BOTH ends to pick each other. That mutual check keeps\n'
      'only 14 (chimp) or 20 (perfect guide) of the ends. Whether the one-sided picks are right is not yet measured.')
stages = ['contig ends', 'have a path\nto another anchor', 'pick a clear winner', 'mutual: both ends\npick each other']
data = {'rat': [78, 77, 0, 0], 'chimp': [78, 77, 67, 14], 'perfect guide': [78, 77, 77, 20]}
cols = {'rat': GREY, 'chimp': ORANGE, 'perfect guide': BLUE}
w = 0.26
for j, (g, vals) in enumerate(data.items()):
    xs = [i + (j - 1) * w for i in range(len(stages))]
    ax.bar(xs, vals, w * 0.92, color=cols[g], label=g)
    for x, v in zip(xs, vals): ax.text(x, v + 1.5, str(v), ha='center', fontsize=10, color=TEXT)
ax.set_xticks(range(len(stages))); ax.set_xticklabels(stages, fontsize=11)
ax.set_ylim(0, 92); ax.set_ylabel('contig ends', color=TEXT2)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.grid(axis='y', color='#eeeeee'); ax.set_axisbelow(True)
ax.legend(frameon=False, loc='upper right')
fig.savefig('viz/graph_method/what_each_method_gives.png', facecolor='white')
print('wrote viz/graph_method/what_each_method_gives.png')
