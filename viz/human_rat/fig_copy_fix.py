"""Figure: the copy-rule fix in scripts/ancestral_scaffold.py. Left: sketch of the rule.
Right: before/after on every case, read from bench/human_rat/out/fix_regress/summary.txt."""
import re, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

BLUE, ORANGE, GREY, RED = '#257de0', '#f47230', '#8a93a6', '#dc3c3d'
TEXT, TEXT2, TRACK = '#191919', '#666666', '#eef0f4'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})

S = {}
for line in open('bench/human_rat/out/fix_regress/summary.txt'):
    case, ver = line.split()[:2]
    S[(case, ver)] = {k: float(v) for k, v in re.findall(r'(misasm|wrong|NGA50)=(\d+)', line)}


def title(ax, t, sub):
    ax.text(0, 1.13, t, transform=ax.transAxes, fontsize=15, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.11, sub, transform=ax.transAxes, fontsize=11, color=TEXT2, va='top', linespacing=1.35)


def bar(ax, x0, x1, y, c, label=None, hatch=None, h=0.09):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=c, ec=TEXT2 if hatch else 'white',
                           lw=0.8 if hatch else 1.2, hatch=hatch))
    if label: ax.text((x0 + x1) / 2, y, label, ha='center', va='center', color='white', fontweight='bold', fontsize=12)


def ribbon(ax, a0, a1, ya, b0, b1, yb, c, alpha=0.35):
    ax.add_patch(Polygon([(a0, ya), (a1, ya), (b1, yb), (b0, yb)], fc=c, ec='none', alpha=alpha))


fig = plt.figure(figsize=(17, 6.6), dpi=160)
gs = fig.add_gridspec(1, 3, left=0.07, right=0.98, top=0.78, bottom=0.12, wspace=0.42, width_ratios=[1.5, 1, 1])

ax = fig.add_subplot(gs[0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: the rule that changed',
      'Contig Z has a repeat inside it (hatched) that also matches far away in the guide.\n'
      'Contig R is a whole repeat (like Syn3B\'s rRNA genes) that really occurs twice.')
yg, yb, ya = 0.86, 0.50, 0.12
ax.add_patch(Rectangle((0, yg - 0.045), 1, 0.09, fc=TRACK, ec='none'))
bar(ax, 0.02, 0.22, yg, BLUE, 'Z'); bar(ax, 0.14, 0.18, yg, 'white', hatch='////', h=0.05)
bar(ax, 0.30, 0.40, yg, ORANGE, 'R'); bar(ax, 0.55, 0.65, yg, ORANGE, 'R'); bar(ax, 0.84, 0.88, yg, 'white', hatch='////')
for y, lab in ((yg, 'guide'), (yb, 'before'), (ya, 'after')):
    ax.text(-0.02, y, lab, ha='right', va='center', fontsize=12, color=TEXT)
for y in (yb, ya):
    bar(ax, 0.02, 0.22, y, BLUE, 'Z'); bar(ax, 0.14, 0.18, y, 'white', hatch='////', h=0.05)
    bar(ax, 0.30, 0.40, y, ORANGE, 'R'); bar(ax, 0.55, 0.65, y, ORANGE, 'R')
    for a in (0.30, 0.55): ribbon(ax, a, a + 0.1, yg - 0.045, a, a + 0.1, y + 0.045, ORANGE, alpha=0.18)
bar(ax, 0.76, 0.96, yb, BLUE, 'Z'); bar(ax, 0.88, 0.92, yb, 'white', hatch='////', h=0.05)
ribbon(ax, 0.84, 0.88, yg - 0.045, 0.88, 0.92, yb + 0.045, BLUE, alpha=0.45)
ax.plot([0.755, 0.755], [yb - 0.065, yb + 0.065], color=RED, lw=2.5)
ax.text(0.86, yb - 0.12, 'whole Z copied: wrong join', ha='center', color=RED, fontsize=10.5)
ax.text(0.86, ya, 'no copy here: only the\nrepeat part of Z matched', ha='center', va='center', color=TEXT2, fontsize=10.5)
ax.text(0.475, ya - 0.11, 'R still placed twice: the whole contig matches (≥ 90%)', ha='center', color=TEXT2, fontsize=10.5)


def pairs(ax, cases, metric, ttl, sub):
    w = 0.36
    for i, (c, lab) in enumerate(cases):
        for dx, v, col, name in ((-w / 2, 'old', GREY, 'before'), (w / 2, 'new', BLUE, 'after')):
            val = S[(c, v)][metric]
            ax.bar(i + dx, val, w * 0.94, color=col, label=name if i == 0 else None)
            ax.text(i + dx, val, f'{val:.0f}', ha='center', va='bottom', fontsize=10.5, color=TEXT)
    ax.set_xticks(range(len(cases))); ax.set_xticklabels([l for _, l in cases]); ax.tick_params(axis='x', length=0)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.spines['left'].set_color('#cccccc'); ax.spines['bottom'].set_color('#cccccc')
    ax.grid(axis='y', color='#eeeeee'); ax.set_axisbelow(True); ax.set_ylim(0, ax.get_ylim()[1] * 1.12)
    ax.legend(frameon=False, loc='upper right'); title(ax, ttl, sub)


pairs(fig.add_subplot(gs[1]), [('syn3b', 'Syn3B'), ('jkd', 'JKD6159')], 'misasm',
      'Bacteria: misassemblies', 'The method\'s real use. Lower is better.\nSyn3B unchanged; JKD6159 loses 2.')
pairs(fig.add_subplot(gs[2]), [('hs_orangutan', 'orangutan'), ('hs_chimp', 'chimp')], 'wrong',
      'Human 5 Mb test: wrong joins', 'Guide = ape chromosome. Lower is better.\n40–47% fewer; RagTag makes ≤ 5.')
fig.savefig('viz/human_rat/copy_fix.png', facecolor='white')
print('wrote viz/human_rat/copy_fix.png')
