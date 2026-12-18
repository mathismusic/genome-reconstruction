"""Held-out regions: every join of v8 and of GraphAligner, by outcome (score_graph_joins_v2.py output)."""
import os, csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
GREEN, ORANGE, RED, GREY = '#2e9e5b', '#f47230', '#dc3c3d', '#8a93a6'
BLUE, AQUA = '#257de0', '#00b894'
TEXT, TEXT2 = '#191919', '#666666'
CASES = [('Human chr2 window', 'bench/heldout_chr2/out', ['rat', 'orangutan', 'chimp', 'oracle'], 'v8_{g}/graph', 'ga_{g}'),
         ('Human chr11 window', 'bench/heldout_chr11/out', ['rat', 'orangutan', 'chimp', 'oracle'], 'v8_{g}/graph', 'ga_{g}'),
         ('Fly window (new region)', 'bench/drosophila2/out', ['dyak', 'dsim', 'oracle'], 'ours_{g}/graph', 'ga_{g}')]
NAMES = {'rat': 'rat', 'orangutan': 'orangutan', 'chimp': 'chimp', 'oracle': 'true genome\n(upper bound)',
         'dyak': 'D. yakuba', 'dsim': 'D. simulans'}


def outcome(prefix):
    """(right, right order but wrong length, wrong partner, not guide-backed) or None if not run yet."""
    tsv = os.path.join(ROOT, prefix + '.score_v2.tsv')
    if not os.path.exists(tsv):
        return (0, 0, 0, 0) if os.path.exists(os.path.join(ROOT, prefix + '.joins.tsv')) and \
            os.path.getsize(os.path.join(ROOT, prefix + '.joins.tsv')) == 0 else None
    rows = list(csv.DictReader(open(tsv), delimiter='\t'))
    ok = sum(r['verdict'] == 'correct' and r['fill'] == 'ok' for r in rows)
    length = sum(r['verdict'] == 'correct' and r['fill'] != 'ok' for r in rows)
    wrong = sum(r['verdict'] != 'correct' for r in rows)
    return ok, length, wrong, sum(r['evidence'] == 'none' for r in rows)


fig = plt.figure(figsize=(17, 7.2))
gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 1, 1, 1], wspace=0.42, left=0.02, right=0.985, top=0.78, bottom=0.08)
fig.text(0.02, 0.985, 'Held-out regions: on human, v8 makes far more fully right joins than GraphAligner; on fly, fewer',
         fontsize=15.5, fontweight='bold', color=TEXT, va='top')
fig.text(0.02, 0.935, 'Each bar: one method with one guide species; each join checked against the true genome. Orange hits both methods and almost '
         'vanishes with the true genome as guide, so it comes from the guide species.\nGrey (n): joins the guide does not back (no guide alignment covers both contig ends, '
         'and the ends do not each match the guide in exactly one place).', fontsize=11, color=TEXT2, va='top', linespacing=1.4)

ax = fig.add_subplot(gs[0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
ax.text(0, 1.04, 'What each colour means', fontsize=12.5, fontweight='bold', color=TEXT)
for y, col, title, fill_txt, xb in [(0.80, GREEN, 'right', 'filled stretch matches the truth', 0.62),
                                    (0.50, ORANGE, 'right order, wrong length', 'filled stretch too short / long', 0.62),
                                    (0.20, RED, 'wrong partner', 'joined to a contig that is\nnot its true neighbour', 0.62)]:
    ax.add_patch(Rectangle((0.02, y), 0.22, 0.07, fc=BLUE, ec='white')); ax.text(0.13, y + 0.035, 'A', ha='center', va='center', color='white', fontweight='bold')
    ax.add_patch(Rectangle((xb, y), 0.22, 0.07, fc=GREY if col == RED else AQUA, ec='white'))
    ax.text(xb + 0.11, y + 0.035, 'C' if col == RED else 'B', ha='center', va='center', color='white', fontweight='bold')
    if col == ORANGE:
        ax.add_patch(Rectangle((0.24, y + 0.02), 0.16, 0.03, fc=col, ec='none'))
        ax.annotate('', xy=(xb, y + 0.035), xytext=(0.40, y + 0.035), arrowprops=dict(arrowstyle='-', color=TEXT2, ls=':', lw=1.5))
    else:
        ax.add_patch(Rectangle((0.24, y + 0.02), xb - 0.24, 0.03, fc=col, ec='none'))
    ax.text(0.02, y + 0.12, title, fontsize=11.5, fontweight='bold', color=col)
    ax.text(0.02, y - 0.05, fill_txt, fontsize=9.5, color=TEXT2, va='top')

for k, (title, base, guides, v8p, gap) in enumerate(CASES):
    ax = fig.add_subplot(gs[k + 1])
    ys, labels, y = [], [], 0.6
    for g in guides:
        ax.text(0, y - 0.75, NAMES[g].replace('\n', ' '), fontsize=10.5, fontweight='bold', color=TEXT, va='center')
        for meth, p in (('v8 (ours)', v8p), ('GraphAligner', gap)):
            o = outcome(os.path.join(base, p.format(g=g)))
            if o is None:
                ax.text(0.3, y, 'still running', va='center', fontsize=9.5, color=TEXT2, style='italic')
            else:
                left = 0
                for v, col in zip(o[:3], (GREEN, ORANGE, RED)):
                    if v: ax.barh(y, v, 0.7, left=left, color=col, edgecolor='white', linewidth=1.5)
                    left += v
                tot = sum(o[:3])
                ax.text(left + 0.6, y, str(tot), va='center', fontsize=9.5, color=TEXT)
                if o[3]: ax.text(left + 0.6 + 0.9 * len(str(tot)) + 0.5, y, f'({o[3]})', va='center', fontsize=9.5, color=GREY)
            ys.append(y); labels.append(meth); y += 1
        y += 1.0
    ax.set_yticks(ys); ax.set_yticklabels(labels, fontsize=9.5, color=TEXT2)
    ax.tick_params(axis='y', length=0)
    ax.set_ylim(y - 0.6, -0.6)
    ax.set_xlim(0, 42)
    for side in ('top', 'right', 'left'): ax.spines[side].set_visible(False)
    ax.spines['bottom'].set_color(GREY); ax.tick_params(axis='x', colors=TEXT2, labelsize=9)
    ax.set_xlabel('joins', fontsize=10, color=TEXT2)
    ax.set_title(title, loc='left', fontsize=12.5, fontweight='bold', color=TEXT, pad=10)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'heldout_joins.png')
fig.savefig(out, dpi=150)
print(out)
