"""The two QUAST metrics as diagrams, redrawn in the paper style from jack's explainers of 2026-12-17
(viz/ancestral/misassemblies.png, top-left panel; viz/ancestral/assembly_tracks.png). Toy genomes, names only.
Written to results/figs/metric_{misassembly,nga50}.{pdf,png}.
usage: python bench/final/metric_figs.py   (cs466 env, from the repo root)"""
import os, sys
sys.path.insert(0, 'viz')
from paper_style import plt, COLOR
from matplotlib.patches import FancyBboxPatch, Polygon

BLUE, BLUE_D, GREY, GREY_D, INK = COLOR['SPADES'], '#3f7fc4', '#d4d4d4', '#8a8a8a', '#222222'
OUT = 'results/figs'


def canvas(h):
    fig, ax = plt.subplots(figsize=(5.5, h))
    ax.set_xlim(0, 100); ax.set_ylim(0, 10); ax.axis('off')
    return fig, ax


def box(ax, x0, x1, y, h, fc, z=2):
    ax.add_patch(FancyBboxPatch((x0, y - h / 2), x1 - x0, h, boxstyle='round,pad=0,rounding_size=0.25', fc=fc, ec='white', lw=0.6, zorder=z))


def ribbon(ax, top, bottom, y_top, y_bottom, color):
    (a0, a1), (b0, b1) = top, bottom
    ax.add_patch(Polygon([(a0, y_top), (a1, y_top), (b1, y_bottom), (b0, y_bottom)], fc=color, alpha=0.45, lw=0, zorder=1))


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.tight_layout(pad=0.2)
    fig.savefig(f'{OUT}/{name}.pdf'); fig.savefig(f'{OUT}/{name}.png', dpi=300); plt.close(fig)


def misassembly():
    fig, ax = canvas(1.45)
    H, yt, yb = 1.2, 8.2, 2.6
    slot = {k: (24 + 17 * i, 41 + 17 * i) for i, k in enumerate('1234')}
    order = '1243'
    for k in '1234':
        box(ax, *slot[k], yt, H, GREY_D)
        ax.text(sum(slot[k]) / 2, yt, k, fontsize=7, color='white', ha='center', va='center', zorder=3)
    for i, k in enumerate(order):
        box(ax, *slot['1234'[i]], yb, H, BLUE)
        ax.text(sum(slot['1234'[i]]) / 2, yb, k, fontsize=7, color='white', ha='center', va='center', zorder=3)
        ribbon(ax, slot[k], slot['1234'[i]], yt - H / 2, yb + H / 2, GREY)
    ax.text(22, yt, 'true genome', fontsize=7, ha='right', va='center')
    ax.text(22, yb, 'assembly', fontsize=7, ha='right', va='center')
    marks = (slot['3'][0], slot['4'][0])
    for x in marks: ax.plot([x, x], [yb - H / 2 - 0.5, yb + H / 2 + 0.5], color=INK, lw=1.4, zorder=4)
    ax.text(sum(marks) / 2, 0.35, 'misassembly', fontsize=7, ha='center', va='center')
    for x in marks: ax.plot([sum(marks) / 2 + (x - sum(marks) / 2) * 0.35, x], [0.9, yb - H / 2 - 0.6], color=INK, lw=0.5)
    save(fig, 'metric_misassembly')


def nga50():
    fig, ax = canvas(1.6)
    H, yt, yb, x0, s = 1.0, 8.2, 2.9, 22, 0.76  # genome of 100 units drawn from x0, s units of x per unit
    genome_order = [11, 26, 7, 14, 3, 18, 9, 5]  # aligned blocks along the true genome, one unit of gap between
    ranked = sorted(genome_order, reverse=True)
    half_block = next(i for i in range(len(ranked)) if sum(ranked[:i + 1]) >= 50)
    X = lambda u: x0 + u * s
    for y in (yt, yb): box(ax, X(0), X(100), y, H * 0.45, GREY, z=1.5)
    top, pos = {}, 0
    for i, L in enumerate(genome_order):
        top[i] = (X(pos), X(pos + L)); pos += L + 1
    rank_of = {i: r for r, i in enumerate(sorted(range(len(genome_order)), key=lambda i: -genome_order[i]))}
    for i, L in enumerate(genome_order):
        r = rank_of[i]; c0 = sum(ranked[:r])
        bottom = (X(c0), X(c0 + L)); hi = r == half_block
        box(ax, *top[i], yt, H, BLUE_D if hi else BLUE)
        box(ax, *bottom, yb, H, BLUE_D if hi else BLUE)
        ribbon(ax, top[i], bottom, yt - H / 2, yb + H / 2, BLUE if hi else GREY)
        if hi: nb = bottom
    ax.text(x0 - 2, yt, 'true genome', fontsize=7, ha='right', va='center')
    ax.text(x0 - 2, yb, 'aligned blocks', fontsize=7, ha='right', va='center')
    ax.plot([X(50), X(50)], [0.6, yb + H / 2 + 0.4], color=INK, lw=0.6, ls='--', zorder=4)
    ax.text(X(50), 0.1, '50%', fontsize=6.5, ha='center', va='center')
    ax.annotate('', (nb[1], 1.55), (nb[0], 1.55), arrowprops=dict(arrowstyle='<->', color=BLUE_D, lw=0.8, shrinkA=0, shrinkB=0))
    ax.text(nb[1] + 1, 1.55, 'NGA50', fontsize=7, color=BLUE_D, ha='left', va='center')
    save(fig, 'metric_nga50')


misassembly(); nga50()
print('wrote', ', '.join(sorted(n for n in os.listdir(OUT) if n.startswith('metric_'))))
