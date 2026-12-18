"""One labelled diagram per paragraph of paper/method.tex, all from one running example (human chr2 window, held-out,
chimp guide; numbers from results/method_example.json). Written to results/figs/method_<n>_<name>.{pdf,png}.
Text in a figure only names what is drawn; numbers and explanations belong in the caption (Krishna).
Colours follow the results figures: SPAdes blue = the assembler's contigs, purple = what our method decides,
GraphAligner green = the guide aligned to the graph; the guide genome is salmon.
usage: python bench/final/method_figs.py   (cs466 env, from the repo root)"""
import json, os, sys
sys.path.insert(0, 'viz')
from paper_style import plt, COLOR
from matplotlib.patches import FancyBboxPatch

D = json.load(open('results/method_example.json'))
M = D['main']
BLUE, GUIDE, GA, OURS = COLOR['SPADES'], COLOR['RAGTAG'], COLOR['GRAPHALIGNER'], COLOR['OURS']
BLUE_D, GUIDE_D, GA_D, OURS_D, GREY, GREY_D, INK = '#3f7fc4', '#d0643f', '#2f9563', '#8e57c2', '#d4d4d4', '#8a8a8a', '#222222'
OUT = 'results/figs'


def canvas(h, xmax=100, ymax=10):
    fig, ax = plt.subplots(figsize=(5.5, h))
    ax.set_xlim(0, xmax); ax.set_ylim(0, ymax); ax.axis('off')
    return fig, ax


def box(ax, x0, x1, y, h, fc, ec='none', lw=0.6, ls='-', z=2):
    ax.add_patch(FancyBboxPatch((x0, y - h / 2), x1 - x0, h, boxstyle='round,pad=0,rounding_size=0.25', fc=fc, ec=ec, lw=lw, ls=ls, zorder=z))


def text(ax, x, y, s, size=7, color=INK, ha='center', va='center', **kw):
    ax.text(x, y, s, fontsize=size, color=color, ha=ha, va=va, **kw)


def arrow(ax, x0, y0, x1, y1, color=INK, lw=0.8, style='->', ls='-', rad=0.0, z=3):
    ax.annotate('', (x1, y1), (x0, y0), arrowprops=dict(arrowstyle=style, color=color, lw=lw, ls=ls, shrinkA=0, shrinkB=0,
                                                         connectionstyle=f'arc3,rad={rad}'), zorder=z)


def contig(ax, x0, x1, y, label, sub=None, h=0.9, fc=BLUE, cuts=(), rev=False):
    box(ax, x0, x1, y, h, fc)
    for c in cuts: ax.plot([c, c], [y - h / 2, y + h / 2], color='white', lw=0.8, zorder=3)
    n = max(2, int((x1 - x0) / 5))
    for i in range(1, n):  # direction chevrons
        xc = x0 + (x1 - x0) * i / n
        text(ax, xc, y, '<' if rev else '>', size=5, color='white', zorder=4)
    text(ax, (x0 + x1) / 2, y + h / 2 + 0.55, label, size=7)
    if sub: text(ax, (x0 + x1) / 2, y - h / 2 - 0.55, sub, size=6, color=GREY_D)


def tangle(ax, x0, x1, y, units, outdeg=None, w=None, h=0.55, z=2):
    """Repeat unitigs as small boxes, darker for higher depth; a stub where the unitig links to other copies."""
    n = len(units); step = (x1 - x0) / n; w = w or step * 0.72; xs = []
    for i, u in enumerate(units):
        xc = x0 + step * (i + 0.5); xs.append(xc)
        shade = max(0.35, 0.85 - 0.03 * u['depth'])
        box(ax, xc - w / 2, xc + w / 2, y, h, str(shade), z=z)
        if outdeg and outdeg[i] > 1:
            ax.plot([xc + w / 2, xc + step * 0.55], [y - h / 2, y - h / 2 - 0.7], color=GREY_D, lw=0.5, zorder=1)
    for a, b in zip(xs, xs[1:]):
        ax.plot([a + w / 2, b - w / 2], [y, y], color=GREY_D, lw=0.6, zorder=1)
    return xs


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.tight_layout(pad=0.2)
    fig.savefig(f'{OUT}/{name}.pdf'); fig.savefig(f'{OUT}/{name}.png', dpi=300); plt.close(fig)


def f1_setting():
    fig, ax = canvas(1.35)
    contig(ax, 1, 27, 5.6, f'contig {M["a"]}', cuts=(9, 14))
    xs = tangle(ax, 30, 70, 5.6, M['walk'], M['outdeg'])
    contig(ax, 73, 99, 5.6, f'contig {M["b"]}')
    ax.plot([27, 29.6], [5.6, 5.6], color=GREY_D, lw=0.6); ax.plot([70.4, 73], [5.6, 5.6], color=GREY_D, lw=0.6)
    text(ax, 50, 7.2, 'repeat', size=7)
    text(ax, xs[10], 3.4, 'unitig', size=6, color=GREY_D); arrow(ax, xs[10], 3.9, xs[10], 5.15, GREY_D, 0.5)
    text(ax, 28.3, 3.4, 'link', size=6, color=GREY_D); arrow(ax, 28.3, 3.9, 28.3, 5.45, GREY_D, 0.5)
    ax.plot([1, 99], [1.4, 1.4], color=GUIDE, lw=3, solid_capstyle='round')
    text(ax, 50, 0.35, 'guide', size=7, color=GUIDE_D)
    save(fig, 'method_1_setting')


def f2_anchors():
    fig, (a, b) = plt.subplots(1, 2, figsize=(5.5, 1.6), gridspec_kw=dict(width_ratios=[1, 1.35]))
    cs = D['contigs_1kb']; thr = 1.5 * D['contig_median_cov']
    for i, (n, L, cov, anc) in enumerate(cs):
        a.plot(i, cov, 'o', ms=3.2, mew=0, color=BLUE if anc else GREY_D, zorder=3)
    a.axhline(thr, color=INK, lw=0.6, ls='--'); a.text(0, thr + 1.2, '1.5 × median', fontsize=6)
    a.text(len(cs) - 2.2, cs[-1][2], cs[-1][0], fontsize=6, color=GREY_D, ha='right', va='center')
    a.text(2, 12, 'anchors', fontsize=6.5, color=BLUE_D)
    a.set_ylim(10, 38); a.set_xticks([]); a.set_xlabel('contigs', fontsize=7, labelpad=2)
    a.set_ylabel('coverage', fontsize=7, labelpad=2); a.spines[['top', 'right']].set_visible(False); a.grid(False)
    b.set_xlim(0, 100); b.set_ylim(0, 10); b.axis('off')
    contig(b, 16, 46, 6.0, M['a'])
    contig(b, 68, 96, 6.0, M['b'], rev=True)
    arrow(b, 16, 6.0, 4, 6.0, BLUE_D, 0.9); text(b, 7, 4.8, f'({M["a"]}, −)', size=6, color=BLUE_D)
    arrow(b, 46, 6.0, 56, 6.0, BLUE_D, 0.9); text(b, 51, 7.2, f'({M["a"]}, +)', size=6, color=BLUE_D)
    b.plot([46, 68], [3.6, 3.6], color=OURS, lw=2.4, solid_capstyle='butt')
    text(b, 57, 2.4, 'walk', size=6.5, color=OURS_D)
    save(fig, 'method_2_anchors_ends')


def f3_places():
    fig, ax = canvas(1.55)
    (ctg, g0, g1), (_, h0, h1) = M['place'], M['back_place']
    X = lambda g: 50 + (g - (h1 + g0) / 2) / 1000 * 9  # layout only: 9 units per kb around the junction
    ax.plot([1, 99], [4.4, 4.4], color=GUIDE, lw=3, solid_capstyle='round')
    text(ax, 1, 3.5, 'guide', size=6.5, color=GUIDE_D, ha='left')
    contig(ax, X(g0), 99, 6.5, M['a'], rev=True, h=0.8)
    box(ax, X(g0), X(g1), 6.5, 0.8, BLUE_D)
    contig(ax, 1, X(h1), 6.5, M['b'], h=0.8)
    box(ax, X(h0), X(h1), 6.5, 0.8, BLUE_D)
    for x in (X(g0), X(g1), X(h0), X(h1)): ax.plot([x, x], [6.1, 4.6], color=BLUE_D, lw=0.5)
    text(ax, (X(g0) + X(g1)) / 2, 7.75, 'flank', size=6, color=BLUE_D)
    text(ax, (X(h0) + X(h1)) / 2, 7.75, 'flank', size=6, color=BLUE_D)
    arrow(ax, X(h1), 3.2, X(g0), 3.2, INK, 0.6, '<->'); text(ax, (X(h1) + X(g0)) / 2, 2.5, '$d$', size=7)
    text(ax, X(g0) + 0.4, 5.35, '$x_p$', size=6.5, ha='left')
    s1 = X(g1); s0 = max(1, X(g1 - M['stretch_len']))
    arrow(ax, s1, 1.0, s0, 1.0, GUIDE_D, 1.0)
    text(ax, (s0 + s1) / 2, 0.25, 'guide stretch $S_p$', size=6.5, color=GUIDE_D)
    save(fig, 'method_3_places')


def f4_guide_walk():
    fig, ax = canvas(1.55)
    contig(ax, 1, 20, 6.6, M['a'], h=0.8)
    contig(ax, 80, 99, 6.6, M['b'], rev=True, h=0.8)
    xs = tangle(ax, 23, 77, 6.6, M['walk'], M['outdeg'])
    ax.plot([16, 84], [6.6, 6.6], color=GA, lw=4.5, alpha=0.75, zorder=1.5, solid_capstyle='round')
    sx = tangle(ax, xs[2] + 6, xs[-1] - 6, 3.4, M['short'][3:-1], w=1.8)
    ax.plot([xs[2], sx[0] - 0.9], [6.3, 3.4], color=GREY_D, lw=0.6, ls='--')
    ax.plot([sx[-1] + 0.9, xs[-1]], [3.4, 6.3], color=GREY_D, lw=0.6, ls='--')
    text(ax, 50, 8.4, 'guide walk', size=7, color=GA_D)
    text(ax, 50, 2.1, 'shortest route', size=6.5, color=GREY_D)
    text(ax, 89.5, 5.4, 'entry unitig', size=6, color=BLUE_D)
    save(fig, 'method_4_guide_walk')


def f5_score():
    fig, ax = canvas(1.6)
    u = 70 / 2540
    def window(y, interior, color, label):
        x0 = 17; xa = x0 + 1000 * u; xb = xa + interior * u; x1 = xb + 1000 * u
        box(ax, x0, xa, y, 0.8, BLUE); box(ax, xa, xb, y, 0.8, color); box(ax, xb, x1, y, 0.8, BLUE)
        ax.add_patch(plt.Rectangle((x0, y + 0.45), x1 - x0, 1.0, fc=GUIDE, alpha=0.35, lw=0, zorder=1))
        text(ax, x0 - 1, y, label, size=6.5, ha='right', color=INK if color != GREY else GREY_D)
        return x0, xa, xb, x1
    ax.plot([5, 92], [8.6, 8.6], color=GUIDE, lw=3, solid_capstyle='round')
    text(ax, 5, 9.5, 'guide stretch $S_p$', size=6.5, color=GUIDE_D, ha='left')
    x0, xa, xb, x1 = window(6.2, M['interior'], OURS, 'guide walk')
    text(ax, (x0 + xa) / 2, 4.95, 'flank', size=6, color=BLUE_D); text(ax, (xb + x1) / 2, 4.95, 'flank', size=6, color=BLUE_D)
    text(ax, (xa + xb) / 2, 4.95, 'interior', size=6, color=OURS_D)
    text(ax, x1 + 1.5, 7.15, 'alignment', size=6, ha='left', color=GUIDE_D)
    text(ax, x1 + 1.5, 6.2, 'window', size=6, ha='left', color=INK)
    ax.plot([xa, xa], [5.6, 7.7], color=INK, lw=0.5, ls=':'); text(ax, xa, 8.0, 'branch point', size=6)
    m = xb + 200 * u; ax.plot([m, m], [5.6, 7.7], color=INK, lw=0.5, ls=':'); text(ax, m + 0.5, 8.0, '$\\ell_{\\min}$', size=6.5, ha='left')
    window(2.4, M['short_interior'], GREY, 'shortest route')
    save(fig, 'method_5_score')


def f6_decision():
    T = D['decision']; c = T['cands']
    fig, ax = plt.subplots(figsize=(5.5, 1.5))
    for i, (s, e) in enumerate(c):
        ax.bar(i, max(s, 60), 0.7, color=OURS if e == T['chosen'] else GREY, lw=0, zorder=2)
    ax.set_xlim(-0.8, len(c) - 0.2); ax.set_ylim(0, 5000); ax.set_xticks([])
    ax.set_ylabel('score', fontsize=7, labelpad=2); ax.spines[['top', 'right']].set_visible(False); ax.grid(axis='x', visible=False)
    k = sum(1 for _, e in c if e == T['chosen'])
    ax.text(k / 2 - 0.5, 4550, T['chosen'], fontsize=6.5, ha='center', color=OURS_D)
    ax.text((k + len(c)) / 2, 500, ', '.join(sorted({e for _, e in c if e != T['chosen']})), fontsize=6.5, ha='center', color=GREY_D)
    ax.set_xlabel(f'candidates of {T["end"]}', fontsize=7, labelpad=2)
    save(fig, 'method_6_decision')


def f7_fallback():
    F = D['fallback']
    fig, (a, b) = plt.subplots(1, 2, figsize=(5.5, 1.6), gridspec_kw=dict(width_ratios=[1, 1.3]))
    top = F['scored'][:5]
    for i, (s, e) in enumerate(top):
        a.bar(i, max(s, 60), 0.65, color=OURS if i == 0 else GREY, lw=0, zorder=2)
    a.set_xticks(range(len(top))); a.set_xticklabels([e for _, e in top], fontsize=5.5, rotation=30, ha='right')
    a.set_ylim(0, 4300); a.set_ylabel('score', fontsize=7, labelpad=2); a.spines[['top', 'right']].set_visible(False); a.grid(axis='x', visible=False)
    a.set_title(F['end'], fontsize=7, pad=3)
    b.set_xlim(0, 100); b.set_ylim(0, 10); b.axis('off')
    contig(b, 2, 18, 5.0, F['end'][:-1], h=0.8, rev=True); contig(b, 82, 98, 5.0, F['target'][:-1], h=0.8)
    b.plot([18, 82], [5.0, 5.0], color=OURS, lw=2.4, solid_capstyle='butt')
    text(b, 50, 6.0, 'length-matched walk', size=6.5, color=OURS_D)
    b.annotate('', (82, 4.6), (18, 4.6), arrowprops=dict(arrowstyle='-', color=GREY_D, lw=0.8, ls='--', connectionstyle='arc3,rad=0.25'))
    text(b, 50, 2.0, 'shortest walk', size=6.5, color=GREY_D)
    arrow(b, 18, 8.4, 82, 8.4, GUIDE_D, 0.6, '<->'); text(b, 50, 9.2, '$d$', size=7, color=GUIDE_D)
    save(fig, 'method_7_fallback')


def f8_joins():
    T = D['decision']
    fig, ax = canvas(1.2)
    contig(ax, 2, 18, 5.0, M['a'], h=0.8); contig(ax, 32, 48, 5.0, M['b'], h=0.8, rev=True)
    arrow(ax, 18, 5.8, 32, 5.8, OURS_D, 1.0, rad=-0.35); arrow(ax, 32, 4.2, 18, 4.2, OURS_D, 1.0, rad=-0.35)
    text(ax, 25, 0.9, 'join', size=7)
    a, b, c = T['end'][:-1], T['chosen'][:-1], T['facing_choice'][:-1]
    contig(ax, 54, 66, 5.0, a, h=0.8); contig(ax, 72, 84, 5.0, b, h=0.8, rev=True); contig(ax, 90, 99, 5.0, c, h=0.8, rev=True)
    arrow(ax, 66, 5.8, 72, 5.8, GREY_D, 1.0, rad=-0.5); arrow(ax, 84, 4.2, 90, 4.2, GREY_D, 1.0, rad=0.5)
    text(ax, 76, 0.9, 'no join', size=7)
    save(fig, 'method_8_joins')


def f9_output():
    O = D['output']
    fig, ax = canvas(1.0)
    total = sum(L for _, L in O['anchors']); u = 96 / total; x = 2; walks = []
    for i, (n, L) in enumerate(O['anchors']):
        x1 = x + L * u
        contig(ax, x, x1, 5.2, '', h=0.9, rev=n.endswith('-'))
        low = L * u <= 6  # too short for a label above without touching its neighbour's
        text(ax, (x + x1) / 2, 3.9 if low else 6.3, n[:-1], size=6, va='top' if low else 'bottom')
        x = x1
        if i < len(O['walk_interiors']):
            box(ax, x - 0.35, x + 0.35, 5.2, 1.5, OURS, z=4); walks.append(x)
    text(ax, walks[-1] + 2, 3.9, 'walk', size=6, color=OURS_D, ha='left', va='top')
    text(ax, 50, 9.0, 'output', size=7)
    save(fig, 'method_9_output')


for f in (f1_setting, f2_anchors, f3_places, f4_guide_walk, f5_score, f6_decision, f7_fallback, f8_joins, f9_output): f()
print('wrote', ', '.join(sorted(n for n in os.listdir(OUT) if n.startswith('method_') and n.endswith('.pdf'))))
