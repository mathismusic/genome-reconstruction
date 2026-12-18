"""Figure: how JCVI-syn1.0 resolves the collapsed rRNA operon in a short-read
assembly of Syn3B. Every number here is measured; see claude_log/2026-12-09.html
turns 13-15 for provenance."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

A_COL, B_COL, R_COL = '#257de0', '#f47230', '#00b894'   # validated slots 1,2,3
INK, SUB, GRID = '#191919', '#666666', '#d8d8d8'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'text.color': INK,
                     'axes.edgecolor': GRID, 'axes.labelcolor': INK,
                     'xtick.color': SUB, 'ytick.color': SUB})

# ---- measured values -------------------------------------------------------
A_LEN, B_LEN, R_LEN = 283008, 251953, 4945
SYN3A = 543379
OP1 = (52417, 57285)
OP2 = (340221, 345089)
INSERT = 1166
SYN1 = 1078809
# syn1.0 intervals, from minimap2 of the contigs against syn1.0 alone
SYN1_BLOCKS = [(0, 92231, B_COL, 'B'), (92154, 97099, R_COL, 'operon copy 1'),
               (97022, 632731, A_COL, 'A  (reverse-complemented)'),
               (637302, 642246, R_COL, 'operon copy 2'),
               (642169, SYN1, B_COL, 'B  (continues; spans the origin)')]
DEPTHS = [('A  283,008 bp', 22.06, A_COL), ('B  251,953 bp', 22.31, B_COL),
          ('operon frag  1,592 bp', 42.93, R_COL), ('operon frag  1,508 bp', 39.24, R_COL),
          ('operon frag  791 bp', 45.29, R_COL), ('operon frag  616 bp', 40.51, R_COL)]
ONE_COPY = 22.31

fig = plt.figure(figsize=(15.5, 11.2))
gs = fig.add_gridspec(3, 2, height_ratios=[1.02, 0.62, 1.12],
                      hspace=0.40, wspace=0.22,
                      left=0.045, right=0.965, top=0.915, bottom=0.085)


def arc(ax, cx, cy, r, t0, t1, color, lw=7, z=3, ls='-'):
    t = np.linspace(np.radians(t0), np.radians(t1), 400)
    ax.plot(cx + r * np.cos(t), cy + r * np.sin(t), color=color, lw=lw,
            solid_capstyle='butt', zorder=z, linestyle=ls)


def blank(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)


def panel_title(ax, n, text, y=1.0):
    ax.text(0, y, r'$\bf{' + n + r'}$' + '     ' + text, transform=ax.transAxes,
            fontsize=13.5, va='bottom', ha='left', color=INK)


# ============ PANEL A: the ambiguity ========================================
axA = fig.add_subplot(gs[0, :]); blank(axA)
axA.set_xlim(0, 100); axA.set_ylim(0, 30)
panel_title(axA, 'A', 'What the short reads give you: a repeat seen twice, and two ways to read it')

# the graph, left third
axA.text(2, 25.2, 'assembly graph', fontsize=11, color=SUB, style='italic')
axA.add_patch(FancyBboxPatch((8.6, 11.8), 7.6, 4.2, boxstyle='round,pad=0.25',
                             fc=R_COL, ec='white', lw=2, zorder=4))
axA.text(12.4, 14.8, 'R', color='white', fontsize=13, fontweight='bold',
         ha='center', va='center', zorder=5)
axA.text(12.4, 12.8, '4,945 bp  ·  ×2', color='white', fontsize=9.5,
         ha='center', va='center', zorder=5)
arc(axA, 12.4, 16.0, 5.6, 18, 162, A_COL, lw=6)
arc(axA, 12.4, 11.8, 5.6, 198, 342, B_COL, lw=6)
axA.text(12.4, 22.2, 'A   283,008 bp', color=A_COL, fontsize=10.5, ha='center', fontweight='bold')
axA.text(12.4, 4.6, 'B   251,953 bp', color=B_COL, fontsize=10.5, ha='center', fontweight='bold')

# reading 1, middle
cx = 45
arc(axA, cx, 15, 7.6, 95, 265, A_COL, lw=7)
arc(axA, cx, 15, 7.6, -85, 85, B_COL, lw=7)
arc(axA, cx, 15, 7.6, 85, 95, R_COL, lw=7)
arc(axA, cx, 15, 7.6, 265, 275, R_COL, lw=7)
axA.text(cx, 24.4, 'reading 1   one circle', fontsize=11.5, ha='center', fontweight='bold')
axA.text(cx - 9.4, 15, 'A', color=A_COL, fontsize=12, fontweight='bold', ha='center', va='center')
axA.text(cx + 9.4, 15, 'B', color=B_COL, fontsize=12, fontweight='bold', ha='center', va='center')
axA.text(cx, 23.0, 'R', color=R_COL, fontsize=10, ha='center', fontweight='bold')
axA.text(cx, 5.6, 'R', color=R_COL, fontsize=10, ha='center', fontweight='bold')
axA.text(cx, 3.1, '543,379 bp  —  correct', fontsize=9.5, color=SUB, ha='center')

# reading 2, right
for dx, col, lab, n in ((72, A_COL, 'A', 'A·R'), (89, B_COL, 'B', 'B·R')):
    arc(axA, dx, 15, 5.6, 100, 440, col, lw=7)
    arc(axA, dx, 15, 5.6, 80, 100, R_COL, lw=7)
    axA.text(dx, 15, lab, color=col, fontsize=12, fontweight='bold', ha='center', va='center')
    axA.text(dx, 21.6, 'R', color=R_COL, fontsize=10, ha='center', fontweight='bold')
axA.text(80.5, 24.4, 'reading 2   two separate circles', fontsize=11.5, ha='center', fontweight='bold')
axA.text(80.5, 3.1, 'two replicons  —  wrong', fontsize=9.5, color=SUB, ha='center')

axA.annotate('', xy=(34, 15), xytext=(20.5, 15),
             arrowprops=dict(arrowstyle='-|>', color=SUB, lw=1.4))
axA.text(27, 16.4, 'reads are\nconsistent with', fontsize=9, color=SUB, ha='center', va='bottom')
axA.text(50, 1.0, 'Both readings traverse R exactly twice and match every read and every coverage value. '
                     'The reads leave exactly 1 bit undetermined.',
         fontsize=11, ha='center', va='top', color=INK)

# ============ PANEL B: the ancestor =========================================
axB = fig.add_subplot(gs[1, :]); blank(axB)
axB.set_xlim(-0.035 * SYN1, 1.035 * SYN1); axB.set_ylim(-1.75, 1.5)
panel_title(axB, 'B', 'What the ancestor shows: contigs aligned to JCVI-syn1.0 alone — Syn3A never used', y=0.93)
axB.plot([0, SYN1], [0, 0], color=GRID, lw=11, solid_capstyle='butt', zorder=1)
for s, e, c, lab in SYN1_BLOCKS:
    axB.plot([s, e], [0, 0], color=c, lw=11, solid_capstyle='butt', zorder=3)
    if 'operon' in lab:
        axB.annotate(lab, xy=((s + e) / 2, 0.30), xytext=((s + e) / 2, 1.04),
                     ha='center', fontsize=10, fontweight='bold', color=R_COL,
                     arrowprops=dict(arrowstyle='-', color=R_COL, lw=1.1))
    else:
        axB.text((s + e) / 2, -0.46, lab, ha='center', va='top', fontsize=10.5,
                 fontweight='bold', color=c)
axB.text(SYN1 / 2, 0.52, 'blocks are syn1.0 coordinates: each contains many small deletions, so a block is wider than its contig',
         ha='center', fontsize=9, color=SUB, style='italic')
for x in (0, SYN1):
    axB.text(x, -0.17, f'{x:,}', ha='center', va='top', fontsize=8.5, color=SUB)
axB.text(SYN1 / 2, -1.08,
         "B's two ends sit on the FAR side of copy 1 and the FAR side of copy 2.  A sits BETWEEN the copies.\n"
         'Reading 2 would need one segment to leave and re-enter the same copy — the ancestor forbids it. '
         'Only  B · R · A · R  survives.',
         ha='center', va='top', fontsize=11, color=INK)

# ============ PANEL C: resolved genome ======================================
axC = fig.add_subplot(gs[2, 0]); blank(axC)
axC.set_xlim(-1.70, 1.70); axC.set_ylim(-1.72, 1.52); axC.set_aspect('equal')
panel_title(axC, 'C', 'The resolved genome, then checked', y=0.96)
deg = lambda p: 90 - 360 * p / SYN3A
for s, e, c in ((OP1[1], OP2[0], A_COL), (OP2[1], SYN3A + OP1[0], B_COL),
                (OP1[0], OP1[1], R_COL), (OP2[0], OP2[1], R_COL)):
    arc(axC, 0, 0, 1.0, deg(e), deg(s), c, lw=14)
axC.text(1.27, 0.10, 'A', color=A_COL, fontsize=15, fontweight='bold', ha='center', va='center')
axC.text(-1.27, -0.10, 'B', color=B_COL, fontsize=15, fontweight='bold', ha='center', va='center')
for (s, e), lab in ((OP1, 'operon 1\n52,417–57,285'), (OP2, 'operon 2\n340,221–345,089')):
    a = np.radians(deg((s + e) / 2))
    axC.annotate(lab, xy=(1.09 * np.cos(a), 1.09 * np.sin(a)),
                 xytext=(1.46 * np.cos(a), 1.46 * np.sin(a)),
                 ha='center' if abs(np.cos(a)) < 0.4 else ('left' if np.cos(a) > 0 else 'right'),
                 va='center', fontsize=9.5, fontweight='bold', color=R_COL,
                 arrowprops=dict(arrowstyle='-', color=R_COL, lw=1.1))
a = np.radians(deg(SYN3A - 0.5 * INSERT))
arc(axC, 0, 0, 1.0, deg(SYN3A) - 1.2, deg(SYN3A - INSERT) + 1.2, '#8a8a8a', lw=14, z=5)
axC.text(0, 0.13, 'Syn3B', fontsize=13, fontweight='bold', ha='center')
axC.text(0, -0.13, '543,379 bp', fontsize=10, color=SUB, ha='center')
axC.text(0, -1.42, 'Predicted from syn1.0 alone.  Syn3A then agrees exactly.',
         fontsize=10.5, ha='center', va='top', color=INK)
axC.text(0, -1.60, 'Grey tick at 12 o\u2019clock: the 1,166 bp engineered insert, which has no ancestor.',
         fontsize=9, ha='center', va='top', color=SUB)

# ============ PANEL D: depth evidence =======================================
axD = fig.add_subplot(gs[2, 1])
panel_title(axD, 'D', 'The collapse is directly visible in read depth', y=1.015)
y = np.arange(len(DEPTHS))[::-1]
for yi, (lab, dp, c) in zip(y, DEPTHS):
    axD.barh(yi, dp, height=0.58, color=c, edgecolor='white', lw=1.6, zorder=3)
    axD.text(dp + 0.9, yi, f'{dp:.1f}', va='center', fontsize=10.5, color=INK, fontweight='bold')
axD.axvline(ONE_COPY, color=SUB, lw=1.2, ls='--', zorder=2)
axD.axvline(2 * ONE_COPY, color=SUB, lw=1.2, ls='--', zorder=2)
axD.text(ONE_COPY, len(DEPTHS) - 0.25, ' 1× = 22.3', fontsize=9.5, color=SUB, ha='left')
axD.text(2 * ONE_COPY, len(DEPTHS) - 0.25, ' 2× = 44.6', fontsize=9.5, color=SUB, ha='left')
axD.set_yticks(y); axD.set_yticklabels([d[0] for d in DEPTHS], fontsize=10.5)
axD.set_xlabel('mean read depth', fontsize=11)
axD.set_xlim(0, 62); axD.set_ylim(-0.75, len(DEPTHS) - 0.1)
axD.grid(axis='x', color=GRID, lw=0.8, zorder=0); axD.set_axisbelow(True)
for s in ('top', 'right', 'left'): axD.spines[s].set_visible(False)
axD.text(0, -0.175, 'A sequence present twice in the genome but assembled once collects twice the reads.\n'
                     'Omitted: a 432 bp operon fragment at depth 27.4, below the 500 bp reporting threshold.',
         transform=axD.transAxes, fontsize=9.3, color=SUB, va='top', ha='left')

fig.suptitle('Resolving a collapsed repeat with an ancestral genome   ·   JCVI-Syn3B short reads, guided by JCVI-syn1.0',
             fontsize=16.5, fontweight='bold', y=0.975)
for ext in ('png', 'svg'):
    fig.savefig(f'viz/ancestral/syn3b_ancestral_resolution.{ext}', dpi=200,
                facecolor='white', bbox_inches='tight')
print('wrote viz/ancestral/syn3b_ancestral_resolution.{png,svg}')
