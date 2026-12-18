"""Real data behind the two remaining failures.
Syn3B: syn3A truth 335-350 kb aligned to the syn1.0 guide (mappy asm5, saved in viz/graph_method/data/syn3b_junction.json
by the snippet in claude_log/2026-12-18.html); our window at the open junction.
JKD6159: read depth (minimap2 -x sr of ill50 reads, bench/jkd6159/out/coverage) and contigs (asm5) on the truth."""
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

INK, MUTED, BLUE, GREY, RED, GREEN = '#1f2328', '#5f6670', '#257de0', '#9aa0aa', '#d64545', '#008a17'
fig = plt.figure(figsize=(15, 10.5))

# ---------- Syn3B ----------
D = json.load(open('viz/graph_method/data/syn3b_junction.json'))
q0, q1, r_st, r_en, segs, (gap,) = D['q0'], D['q1'], D['r_st'], D['r_en'], D['segs'], D['gaps']
c1_end, rep_end = 340296, 345090  # contig 1 (NODE_1, reversed) ends / contig 2 (NODE_2) starts, from asm5 of contigs to syn3A
ax = fig.add_axes([0.04, 0.56, 0.92, 0.36]); ax.set_xlim(-0.5, 20.5); ax.set_ylim(-0.2, 4.4); ax.axis('off')
X = lambda q: (q - q0) / 1000 + 2.5      # Syn3B kb -> plot x
G = lambda r: (r - r_st) / 1000 + 0.3  # guide kb -> plot x
def bar(x0, x1, y, c, lab=''):
    ax.add_patch(Rectangle((x0, y), x1 - x0, 0.42, facecolor=c, edgecolor='white', lw=1.2))
    if lab: ax.text((x0 + x1) / 2, y + 0.21, lab, ha='center', va='center', color='white', weight='bold', fontsize=10)
ax.text(-0.5, 4.25, 'Syn3B: the junction our method cannot close (real alignment of Syn3B to its guide)', fontsize=13, weight='bold', color=INK)
ax.text(-0.5, 3.0, 'Syn3B', fontsize=10, color=MUTED, va='center')
bar(X(q0), X(c1_end), 2.8, BLUE, 'contig 1'); bar(X(c1_end), X(rep_end), 2.8, GREY, 'repeat'); bar(X(rep_end), X(q1), 2.8, BLUE, 'contig 2')
ax.text(-0.5, 0.71, 'guide\n(syn1.0)', fontsize=10, color=MUTED, va='center')
bar(G(r_st), G(gap[1]), 0.5, BLUE); bar(G(gap[1]), G(gap[2]), 0.5, RED, f'{gap[2] - gap[1]:,} bp only in the guide'); bar(G(gap[2]), G(r_en), 0.5, BLUE)
for (a0, b0), (a1, b1) in segs:
    ax.add_patch(Polygon([(X(a0), 2.8), (X(a1), 2.8), (G(b1), 0.92), (G(b0), 0.92)], facecolor='#c9dcf3', edgecolor='none', alpha=0.8))
# our window
w0, w1 = X(c1_end - 1000), X(rep_end + 1000)
ax.annotate('', xy=(w0, 3.45), xytext=(w1, 3.45), arrowprops=dict(arrowstyle='<->', color=GREEN, lw=1.8))
ax.text((w0 + w1) / 2, 3.68, 'our window: last 1 kb of contig 1 + repeat + first 1 kb of contig 2', ha='center', color=GREEN, fontsize=10, weight='bold')
ax.annotate(f'the gap falls {c1_end - gap[0]} bp\ninside contig 1', xy=(X(gap[0]), 2.78), xytext=(X(gap[0]) - 3.6, 1.95),
            fontsize=9.5, color=RED, arrowprops=dict(arrowstyle='->', color=RED))
ax.text(13.2, 1.95, 'We need ONE alignment of the window that crosses the junction.\n'
        f'The {gap[2] - gap[1]:,} bp sits inside the window, so it splits into 2 pieces:\n'
        f'{1000 - (c1_end - gap[0])} bp of contig 1 on one side, the rest on the other.\n'
        'The aligner won\'t pay a 4.4 kb gap for so few bases, so no score.', fontsize=9.5, color=INK, va='center')
ax.text(-0.5, -0.15, 'Syn3B was made from syn1.0 by deleting genes; this deletion happens to sit right next to the repeat. '
        'With 5 kb on each side (as drawn) the aligner does bridge it in one piece.', fontsize=9.5, color=MUTED)

# ---------- JKD6159 ----------
J = 'bench/jkd6159/out/coverage'
depth = np.load(f'{J}/jkd_depth.npy')
tj = ''.join(l.strip() for l in open('bench/jkd6159/ref/chromosome.fa') if not l.startswith('>')).upper()
a, b = 77700, 82900
ctgs = []
for line in open(f'{J}/jkd_ctg.paf'):
    f = line.split('\t'); s, e = int(f[7]), int(f[8])
    if e > a and s < b and int(f[10]) > 500: ctgs.append((max(s, a), min(e, b), f[0].split('_length')[0].replace('NODE_', 'contig ')))
ax1 = fig.add_axes([0.05, 0.08, 0.5, 0.33])
x = np.arange(a, b) / 1000
ax1.fill_between(x, depth[a:b], color='#9cc3ef', lw=0, step='mid'); ax1.plot(x, depth[a:b], color='#1f5fae', lw=0.8)
for s, e, lab in ctgs:
    ax1.add_patch(Rectangle((s / 1000, 128), (e - s) / 1000, 12, facecolor=BLUE, edgecolor='white', lw=1.2, clip_on=False))
    ax1.text((s + e) / 2000, 134, lab, ha='center', va='center', color='white', fontsize=9, weight='bold')
ctgs.sort()
for (_, e0, _), (s1, _, _) in zip(ctgs, ctgs[1:]):  # the hole between two neighbouring contigs
    g = (tj[e0:s1].count('G') + tj[e0:s1].count('C')) / max(1, s1 - e0)
    ax1.annotate(f'dead end: {s1 - e0} bp in no contig,\n{int(depth[e0:s1].min())} reads, {g:.0%} GC',
                 xy=((e0 + s1) / 2000, 1), xytext=((e0 + s1) / 2000, 112), fontsize=9, color=RED, ha='center',
                 arrowprops=dict(arrowstyle='->', color=RED))
ax1.set_xlim(a / 1000, b / 1000); ax1.set_ylim(0, 145); ax1.set_ylabel('reads covering each base', color=MUTED)
ax1.set_xlabel('position on the JKD6159 chromosome (kb)', color=MUTED); ax1.spines[['top', 'right']].set_visible(False)
ax1.set_title('JKD6159: contigs stop where the reads stop (real example)', loc='left', fontsize=13, weight='bold', color=INK, pad=26)

ax2 = fig.add_axes([0.63, 0.08, 0.34, 0.33])
bins = [(0, .15), (.15, .2), (.2, .25), (.25, .3), (.3, .35), (.35, .4), (.4, .5), (.5, 1)]
w = [((tj[i:i + 100].count('G') + tj[i:i + 100].count('C')) / 100, depth[i:i + 100].mean()) for i in range(0, len(tj) - 100, 100)]
means = [np.mean([d for g, d in w if lo <= g < hi]) for lo, hi in bins]
labs = ['<15', '15-20', '20-25', '25-30', '30-35', '35-40', '40-50', '>50']
ax2.bar(range(len(bins)), means, color=['#d64545' if m < 10 else '#1f5fae' for m in means], width=0.75, zorder=3)
for i, m in enumerate(means): ax2.text(i, m + 2, f'{m:.0f}', ha='center', fontsize=9, color=INK)
ax2.set_xticks(range(len(bins))); ax2.set_xticklabels(labs, fontsize=9); ax2.set_xlabel('GC content of 100 bp stretch (%)', color=MUTED)
ax2.set_ylabel('average reads per base', color=MUTED); ax2.spines[['top', 'right']].set_visible(False)
ax2.set_title('Why: AT-rich DNA gets almost no reads', loc='left', fontsize=13, weight='bold', color=INK, pad=26)
ax2.text(0.02, 0.97, 'S. aureus is 33% GC; its AT-richest\nstretches drop out (known Illumina bias).\n379 of 390 dead ends sit at such a hole:\nthe sequence is missing, so no link exists.',
         transform=ax2.transAxes, fontsize=9, color=MUTED, va='top')
fig.savefig('viz/graph_method/syn_jkd_problems.png', dpi=130, bbox_inches='tight')
