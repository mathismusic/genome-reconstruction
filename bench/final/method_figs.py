"""One labelled diagram per paragraph of paper/method.tex, all from one running example (human chr2 window, held-out,
chimp guide; numbers from results/method_example.json). Written to results/figs/method_<n>_<name>.{pdf,png}.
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
kb = lambda n: f'{n / 1000:.1f} kb'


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
    fig, ax = canvas(1.75)
    contig(ax, 1, 27, 6.2, f'contig {M["a"]} · {kb(M["a_len"])}', f'{M["a_units"]} unitigs', cuts=(9, 14))
    xs = tangle(ax, 30, 70, 6.2, M['walk'], M['outdeg'])
    contig(ax, 73, 99, 6.2, f'contig {M["b"]} · {kb(M["b_len"])}', '1 unitig')
    ax.plot([27, 29.6], [6.2, 6.2], color=GREY_D, lw=0.6); ax.plot([70.4, 73], [6.2, 6.2], color=GREY_D, lw=0.6)
    depth = max(u['depth'] for u in M['walk'])
    text(ax, 50, 8.6, f'repeat: {len(M["walk"])} unitigs, up to {depth:.0f}× the typical depth', size=7)
    text(ax, 50, 7.7, 'collapsed copies: links lead in and out to other copies (darker = more copies)', size=6, color=GREY_D)
    text(ax, xs[10], 4.3, 'unitig', size=6, color=GREY_D); arrow(ax, xs[10], 4.7, xs[10], 5.75, GREY_D, 0.5)
    text(ax, 28.3, 4.3, 'link (77-bp overlap)', size=6, color=GREY_D, ha='left'); arrow(ax, 28.3, 4.7, 28.3, 6.05, GREY_D, 0.5)
    text(ax, 27, 3.2, 'SPAdes stops here: which way out of the repeat?', size=6, color=BLUE_D, ha='left')
    ax.plot([1, 99], [1.2, 1.2], color=GUIDE, lw=3, solid_capstyle='round')
    text(ax, 50, 0.25, 'guide: chimp genome, used only to decide (no guide bases in the output)', size=6.5, color=GUIDE_D)
    save(fig, 'method_1_setting')


def f2_anchors():
    fig, (a, b) = plt.subplots(1, 2, figsize=(5.5, 1.75), gridspec_kw=dict(width_ratios=[1, 1.35]))
    cs = D['contigs_1kb']; thr = 1.5 * D['contig_median_cov']
    for i, (n, L, cov, anc) in enumerate(cs):
        a.plot(i, cov, 'o', ms=3.2, mew=0, color=BLUE if anc else GREY_D, zorder=3)
    a.axhline(thr, color=INK, lw=0.6, ls='--'); a.text(0, thr + 1.2, f'1.5 × median = {thr:.1f}×', fontsize=6)
    a.annotate(f'{cs[-1][0]}: repeat', (len(cs) - 1, cs[-1][2]), (len(cs) - 13, cs[-1][2] - 2), fontsize=6, color=GREY_D,
               arrowprops=dict(arrowstyle='-', color=GREY_D, lw=0.5))
    a.text(2, 12, f'{D["anchors"]} anchors', fontsize=6.5, color=BLUE_D)
    a.set_ylim(10, 38); a.set_xticks([]); a.set_xlabel(f'{len(cs)} contigs ≥ 1 kb', fontsize=7, labelpad=2)
    a.set_ylabel('coverage', fontsize=7, labelpad=2); a.spines[['top', 'right']].set_visible(False); a.grid(False)
    b.set_xlim(0, 100); b.set_ylim(0, 10); b.axis('off')
    contig(b, 16, 46, 6.5, M['a'])
    contig(b, 68, 96, 6.5, f'{M["b"]} (reversed)', rev=True)
    arrow(b, 16, 6.5, 4, 6.5, BLUE_D, 0.9); text(b, 5, 7.6, f'({M["a"]}, −)', size=6, color=BLUE_D)
    arrow(b, 46, 6.5, 56, 6.5, BLUE_D, 0.9); text(b, 51, 7.6, f'({M["a"]}, +)', size=6, color=BLUE_D)
    b.plot([46, 68], [4.6, 4.6], color=OURS, lw=2.4, solid_capstyle='butt')
    text(b, 57, 3.6, f'walk: interior {M["interior"]} bp', size=6.5, color=OURS_D)
    text(b, 57, 1.3, 'ends: where we ask what comes next', size=6, color=GREY_D)
    save(fig, 'method_2_anchors_ends')


def f3_places():
    fig, ax = canvas(1.8)
    (ctg, g0, g1), (_, h0, h1) = M['place'], M['back_place']
    X = lambda g: 50 + (g - (h1 + g0) / 2) / 1000 * 9  # 9 units per kb around the junction
    ax.plot([1, 99], [4.2, 4.2], color=GUIDE, lw=3, solid_capstyle='round')
    text(ax, 1, 3.3, f'chimp {ctg}', size=6, color=GUIDE_D, ha='left')
    contig(ax, X(g0), 99, 6.3, f'{M["a"]} (reversed on the guide)', rev=True, h=0.8)
    box(ax, X(g0), X(g1), 6.3, 0.8, BLUE_D)
    contig(ax, 1, X(h1), 6.3, M['b'], h=0.8)
    box(ax, X(h0), X(h1), 6.3, 0.8, BLUE_D)
    for x in (X(g0), X(g1), X(h0), X(h1)): ax.plot([x, x], [5.9, 4.4], color=BLUE_D, lw=0.5)
    text(ax, (X(g0) + X(g1)) / 2, 7.55, 'flank 1 kb', size=6, color=BLUE_D)
    text(ax, (X(h0) + X(h1)) / 2, 7.55, 'flank 1 kb', size=6, color=BLUE_D)
    arrow(ax, X(h1), 3.1, X(g0), 3.1, INK, 0.6, '<->'); text(ax, (X(h1) + X(g0)) / 2, 2.4, f'd = {M["guide_distance"]} bp', size=6.5)
    text(ax, X(g0), 5.2, f'$x_p$ = {g0:,}', size=5.5, ha='left'); text(ax, X(h1), 5.2, f'{h1:,}', size=5.5, ha='right')
    s1 = X(g1); s0 = max(1, X(g1 - M['stretch_len']))
    ax.plot([s0, s1], [1.0, 1.0], color=GUIDE_D, lw=1.2)
    arrow(ax, s1, 1.0, s0, 1.0, GUIDE_D, 1.0)
    text(ax, (s0 + s1) / 2, 0.25, f'guide stretch $S_p$ of {M["a"]}+: {M["stretch_len"] // 1000} kb onward (continues past the frame)', size=6, color=GUIDE_D)
    text(ax, 99, 8.9, 'place = where the flank aligns; $\\delta_p$ = the direction one walks out', size=6, color=GREY_D, ha='right')
    save(fig, 'method_3_places')


def f4_guide_walk():
    fig, ax = canvas(1.85)
    contig(ax, 1, 20, 6.4, M['a'], h=0.8)
    contig(ax, 80, 99, 6.4, f'{M["b"]} (reversed)', rev=True, h=0.8)
    xs = tangle(ax, 23, 77, 6.4, M['walk'], M['outdeg'])
    ax.plot([16, 84], [6.4, 6.4], color=GA, lw=4.5, alpha=0.75, zorder=1.5, solid_capstyle='round')
    shared0, shared1 = 3, 1
    sx = tangle(ax, xs[shared0 - 1] + 6, xs[-shared1] - 6, 3.4, M['short'][shared0:-shared1], w=1.8)
    ax.plot([xs[shared0 - 1], sx[0] - 0.9], [6.1, 3.4], color=GREY_D, lw=0.6, ls='--')
    ax.plot([sx[-1] + 0.9, xs[-shared1]], [3.4, 6.1], color=GREY_D, lw=0.6, ls='--')
    text(ax, 50, 2.2, f'shortest route: {M["short_interior"]} bp, never taken because the guide does not run there', size=6, color=GREY_D)
    text(ax, 50, 8.5, f'guide walk: GraphAligner path of $S_p$ through {len(M["walk"])} repeat unitigs, interior {M["interior"]} bp', size=7, color=GA_D)
    text(ax, 50, 7.6, 'short or deep unitigs never stop it; it stops at the first single-copy unitig', size=6, color=GREY_D)
    text(ax, 89.5, 5.3, f'entry unitig\n{M["entry_unitig"]}−', size=5.5, color=BLUE_D)
    text(ax, 50, 0.6, f'truth: interior {M["truth"]["interior"]} bp, identity {float(M["truth"]["fill_interior_identity"]):.0%}', size=6, color=INK)
    save(fig, 'method_4_guide_walk')


def f5_score():
    fig, ax = canvas(1.75)
    def window(y, interior, w, s, color, label):
        L = 1000 + interior + 1000; u = 70 / 2540
        x0 = 15; xa = x0 + 1000 * u; xb = xa + interior * u; x1 = xb + 1000 * u
        box(ax, x0, xa, y, 0.8, BLUE); box(ax, xa, xb, y, 0.8, color); box(ax, xb, x1, y, 0.8, BLUE)
        ax.add_patch(plt.Rectangle((x0, y + 0.45), x1 - x0, 1.0, fc=GUIDE, alpha=0.35, lw=0, zorder=1))
        text(ax, x1 + 1.5, y + 0.3, f'score {s:,}', size=7, ha='left', color=INK if color != GREY else GREY_D)
        text(ax, x1 + 1.5, y - 0.6, f'window {w:,} bp', size=5.5, ha='left', color=GREY_D)
        text(ax, x0 - 1, y, label, size=6, ha='right', color=INK if color != GREY else GREY_D)
        return x0, xa, xb, x1
    ax.plot([5, 92], [8.4, 8.4], color=GUIDE, lw=3, solid_capstyle='round')
    text(ax, 5, 9.3, f'guide stretch $S_p$ ({M["stretch_len"] // 1000} kb)', size=6, color=GUIDE_D, ha='left')
    x0, xa, xb, x1 = window(6.2, M['interior'], M['window'], M['score'], OURS, 'guide walk')
    text(ax, (x0 + xa) / 2, 4.95, f'flank {M["a"]}', size=5.5, color=BLUE_D); text(ax, (xb + x1) / 2, 4.95, f'flank {M["b"]}', size=5.5, color=BLUE_D)
    text(ax, (xa + xb) / 2, 4.95, f'{M["interior"]} bp', size=5.5, color=OURS_D)
    ax.plot([xa, xa], [5.6, 7.6], color=INK, lw=0.5, ls=':'); text(ax, xa, 7.95, 'branch point', size=5.5)
    m = xb + 200 * 70 / 2540; ax.plot([m, m], [5.6, 7.6], color=INK, lw=0.5, ls=':'); text(ax, m + 0.5, 7.95, '≥ 200 bp in', size=5.5, ha='left')
    window(2.4, M['short_interior'], M['short_window'], M['short_score'], GREY, 'shortest route\n(for comparison)')
    text(ax, 50, 0.4, 'score = matching bases of the window aligned to $S_p$ across the branch point', size=6, color=GREY_D)
    save(fig, 'method_5_score')


def f6_decision():
    T = D['decision']; c = T['cands']
    fig, ax = plt.subplots(figsize=(5.5, 1.6))
    for i, (s, e) in enumerate(c):
        top = e == T['chosen']
        ax.bar(i, max(s, 60), 0.7, color=OURS if top else GREY, lw=0, zorder=2)
    ax.set_xlim(-0.8, len(c) - 0.2); ax.set_ylim(0, 5600); ax.set_xticks([])
    ax.set_ylabel('score', fontsize=7, labelpad=2); ax.spines[['top', 'right']].set_visible(False); ax.grid(axis='x', visible=False)
    k = sum(1 for _, e in c if e == T['chosen'])
    ax.text(k / 2 - 0.5, 4650, f'{k} guide walks reach {T["chosen"]}', fontsize=6.5, ha='center', color=OURS_D)
    others = sorted({e for _, e in c if e != T['chosen']})
    ax.text((k + len(c)) / 2, 700, f'{len(c) - k} reach {", ".join(others)}: score 0', fontsize=6.5, ha='center', color=GREY_D)
    ax.set_xlabel(f'candidates of {T["end"]} (from its {T["places"]} places), sorted', fontsize=7, labelpad=2)
    ax.text(len(c) - 0.5, 5300, f'top two reach the same end → {T["end"]} chooses {T["chosen"]}\n'
            'a tie between two different ends → no choice', fontsize=6, ha='right', va='top', color=INK)
    save(fig, 'method_6_decision')


def f7_fallback():
    F = D['fallback']
    fig, (a, b) = plt.subplots(1, 2, figsize=(5.5, 1.75), gridspec_kw=dict(width_ratios=[1, 1.3]))
    top = F['scored'][:5]
    for i, (s, e) in enumerate(top):
        a.bar(i, max(s, 60), 0.65, color=OURS if i == 0 else GREY, lw=0, zorder=2)
        a.text(i, max(s, 60) + 120, f'{s:,}', fontsize=5.5, ha='center')
    a.set_xticks(range(len(top))); a.set_xticklabels([e for _, e in top], fontsize=5.5, rotation=30, ha='right')
    a.set_ylim(0, 4700); a.set_ylabel('best score', fontsize=7, labelpad=2); a.spines[['top', 'right']].set_visible(False); a.grid(axis='x', visible=False)
    a.set_title(f'{F["end"]}: graph search reaches {F["reached"]} ends', fontsize=7, pad=3)
    b.set_xlim(0, 100); b.set_ylim(0, 10); b.axis('off')
    contig(b, 2, 18, 5.0, F['end'][:-1], h=0.8, rev=True); contig(b, 82, 98, 5.0, F['target'][:-1], h=0.8)
    (ws, wm) = sorted(F['walks'], key=lambda w: w['interior'])
    b.plot([18, 82], [5.0, 5.0], color=OURS, lw=2.4, solid_capstyle='butt')
    text(b, 50, 6.0, f'length-matched walk: {wm["interior"]:,} bp, score {wm["score"]:,}', size=6, color=OURS_D)
    b.annotate('', (82, 4.6), (18, 4.6), arrowprops=dict(arrowstyle='-', color=GREY_D, lw=0.8, ls='--', connectionstyle='arc3,rad=0.25'))
    text(b, 50, 2.0, f'shortest walk: {ws["interior"]:,} bp, score {ws["score"]}', size=6, color=GREY_D)
    text(b, 50, 8.6, f'guide distance d = {F["guide_distance"]:,} bp · truth {int(F["truth"]["interior"]):,} bp', size=6.5, color=GUIDE_D)
    text(b, 50, 0.5, 'chooses the best end if it strictly beats every other', size=6, color=GREY_D)
    save(fig, 'method_7_fallback')


def f8_joins():
    T = D['decision']
    fig, ax = canvas(1.45)
    contig(ax, 2, 18, 5.5, M['a'], h=0.8); contig(ax, 32, 48, 5.5, M['b'], h=0.8, rev=True)
    arrow(ax, 18, 6.3, 32, 6.3, OURS_D, 1.0, rad=-0.35); text(ax, 25, 8.6, f'{M["a"]}+ chooses {M["b"]} ({M["score"]:,})', size=5.5, color=OURS_D)
    arrow(ax, 32, 4.7, 18, 4.7, OURS_D, 1.0, rad=-0.35); text(ax, 25, 2.4, f'{M["b"]} chooses {M["a"]} ({M["back_score"]:,})', size=5.5, color=OURS_D)
    text(ax, 25, 0.7, 'each chooses the other → joined', size=6.5, color=INK)
    a, b, c = T['end'][:-1], T['chosen'][:-1], T['facing_choice'][:-1]
    contig(ax, 54, 66, 5.5, a, h=0.8); contig(ax, 72, 84, 5.5, b, h=0.8, rev=True); contig(ax, 90, 99, 5.5, c, h=0.8, rev=True)
    arrow(ax, 66, 6.3, 72, 6.3, GREY_D, 1.0, rad=-0.5); text(ax, 69, 8.6, f'{T["end"]} chooses {T["chosen"]} ({T["cands"][0][0]:,})', size=5.5, color=GREY_D)
    arrow(ax, 84, 4.7, 90, 4.7, GREY_D, 1.0, rad=0.5); text(ax, 87, 2.4, f'{T["facing"]} chooses {T["facing_choice"]} ({T["facing_score"]:,})', size=5.5, color=GREY_D)
    text(ax, 76, 0.7, 'a one-sided choice → no join', size=6.5, color=INK)
    save(fig, 'method_8_joins')


def f9_output():
    O = D['output']
    fig, ax = canvas(1.35)
    total = sum(L for _, L in O['anchors']); u = 96 / total; x = 2; gaps = O['walk_interiors']
    for i, (n, L) in enumerate(O['anchors']):
        x1 = x + L * u
        contig(ax, x, x1, 5.6, '', h=0.9, rev=n.endswith('-'))
        low = L * u <= 6  # too short to hold a label above without touching its neighbour's
        text(ax, (x + x1) / 2, 4.55 if low else 6.65, f'{n[:-1]}\n{kb(L)}', size=6, va='top' if low else 'bottom')
        x = x1
        if i < len(gaps):
            box(ax, x - 0.35, x + 0.35, 5.6, 1.5, OURS, z=4)
    text(ax, 50, 8.6, f'one output sequence: {len(O["anchors"])} contigs + {len(gaps)} walks ({", ".join(str(g) for g in gaps)} bp) = {kb(O["length"])}', size=6.5)
    text(ax, 50, 2.6, 'every base from a contig or a unitig: no guide bases, no N', size=6, color=OURS_D)
    text(ax, 50, 1.3, 'contigs spelled inside a walk are not written again; all others are written unchanged', size=6, color=GREY_D)
    save(fig, 'method_9_output')


for f in (f1_setting, f2_anchors, f3_places, f4_guide_walk, f5_score, f6_decision, f7_fallback, f8_joins, f9_output): f()
print('wrote', ', '.join(sorted(n for n in os.listdir(OUT) if n.startswith('method_') and n.endswith('.png'))))
