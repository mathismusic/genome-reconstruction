"""Would a beam (several routes per anchor) beat the shortest route in the fallback? Sketch + the ends the
fallback handles, classified against the truth (bench/graph_method/out/fallback_vs_truth/{chimp,orangutan}.tsv)."""
import collections
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

O = 'bench/graph_method/out/fallback_vs_truth'
BLUE, AQUA, ORANGE, GREY, RED = '#257de0', '#00b894', '#f47230', '#8a93a6', '#dc3c3d'
TEXT, TEXT2, TRACK, LGREY = '#191919', '#666666', '#eef0f4', '#c9ced8'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def title(ax, t, sub):
    ax.text(0, 1.16, t, transform=ax.transAxes, fontsize=14.5, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.14, sub, transform=ax.transAxes, fontsize=10.5, color=TEXT2, va='top', linespacing=1.35)


def box(ax, x0, x1, y, c, label, h=0.08, fs=11):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=c, ec='white', lw=1.5))
    ax.text((x0 + x1) / 2, y, label, ha='center', va='center', color='white', fontweight='bold', fontsize=fs)


def arrow(ax, p, q, c, ls='-', lw=2.2, rad=0.0):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=13, color=c, lw=lw, ls=ls,
                                 connectionstyle=f'arc3,rad={rad}'))


fig = plt.figure(figsize=(19, 8.2), dpi=150)
gs = fig.add_gridspec(1, 2, left=0.03, right=0.98, top=0.76, bottom=0.1, wspace=0.12, width_ratios=[0.8, 1.2])

ax = fig.add_subplot(gs[0, 0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Shortest route vs. a beam (the fallback only)',
      'The fallback lists routes before looking at the guide. Shortest: one route per\n'
      'anchor. A beam would keep the k best routes per anchor, so a longer true route\n'
      '(X-b-c-Y here) gets onto the list. The guide walk needs no list at all.')
box(ax, 0.02, 0.22, 0.5, BLUE, 'X'); box(ax, 0.78, 0.98, 0.5, AQUA, 'Y')
box(ax, 0.44, 0.56, 0.8, GREY, 'a', h=0.07); box(ax, 0.32, 0.44, 0.2, GREY, 'b', h=0.07); box(ax, 0.56, 0.68, 0.2, GREY, 'c', h=0.07)
arrow(ax, (0.22, 0.53), (0.44, 0.79), TEXT); arrow(ax, (0.56, 0.79), (0.78, 0.53), TEXT)
arrow(ax, (0.22, 0.47), (0.32, 0.22), ORANGE, ls='--'); arrow(ax, (0.44, 0.2), (0.56, 0.2), ORANGE, ls='--')
arrow(ax, (0.68, 0.22), (0.78, 0.47), ORANGE, ls='--')
ax.text(0.5, 0.92, 'shortest: X-a-Y (the only route listed)', ha='center', color=TEXT, fontsize=10.5)
ax.text(0.5, 0.06, 'beam adds X-b-c-Y (true route, longer)', ha='center', color=ORANGE, fontsize=10.5)

ax = fig.add_subplot(gs[0, 1])
title(ax, 'Real data: the ends the fallback handles, checked against the true genome',
      'A beam can help only the orange ends: the true route is longer than the shortest. In red ends the true\n'
      'route WAS on the list and the score still picked a wrong anchor: a scoring problem a beam cannot fix.\n'
      'Wrong picks become lost joins, not wrong joins, because the other end does not pick back.')
CATS = [(('shortest route is the true route', 'yes'), 'true route listed, picked right', AQUA),
        (('shortest route is the true route', 'no'), 'true route listed, picked a WRONG anchor', RED),
        (('shortest route is the true route', '-'), 'true route listed, undecided', LGREY),
        (('true route longer than shortest', None), 'true route longer: a beam could help', ORANGE),
        (('other', None), 'true neighbour blocked, unreachable, or none', GREY)]
for yi, g in enumerate(('orangutan', 'chimp')):
    c = collections.Counter()
    for l in list(open(f'{O}/{g}.tsv'))[1:]:
        e, st, cls, ok = l.rstrip('\n').split('\t')
        if cls == 'shortest route is the true route': c[(cls, ok)] += 1
        elif cls == 'true route longer than shortest': c[(cls, None)] += 1
        else: c[('other', None)] += 1
    x = 0
    for key, lab, col in CATS:
        v = c[key]
        ax.barh(yi, v, 0.55, left=x, color=col, edgecolor='white', lw=1.5, label=lab if yi == 0 else None)
        if v: ax.text(x + v / 2, yi, str(v), ha='center', va='center', fontweight='bold',
                      color='white' if col not in (LGREY,) else TEXT)
        x += v
    ax.text(x + 0.8, yi, f'{x} ends with no guide walk', va='center', fontsize=10, color=TEXT2)
ax.set_yticks([0, 1]); ax.set_yticklabels(['orangutan guide', 'chimp guide'])
ax.set_xlim(0, 82); ax.set_ylim(-0.5, 2.3); ax.set_xlabel('anchor ends')
ax.legend(frameon=False, fontsize=9.5, loc='upper center', ncol=3)
for s in ('top', 'right'): ax.spines[s].set_visible(False)

fig.text(0.03, 0.95, 'Is the true route always the shortest? No, but in the fallback the bigger problem is the score',
         fontsize=17.5, fontweight='bold', color=TEXT)
fig.savefig('viz/graph_method/beam_question.png')
print('wrote viz/graph_method/beam_question.png')
