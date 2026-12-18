"""Sketch of the planned graph-level method (no data): at a repeat, pick the walk whose
sequence around the branch aligns best to the guide."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Polygon

BLUE, ORANGE, AQUA, YEL, GREY, RED = '#257de0', '#f47230', '#00b894', '#f2a600', '#8a93a6', '#dc3c3d'
TEXT, TEXT2, TRACK = '#191919', '#666666', '#eef0f4'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def title(ax, t, sub):
    ax.text(0, 1.10, t, transform=ax.transAxes, fontsize=15, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.08, sub, transform=ax.transAxes, fontsize=11, color=TEXT2, va='top', linespacing=1.35)


def bar(ax, x0, x1, y, c, label=None, h=0.08):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=c, ec='white', lw=1.2))
    if label: ax.text((x0 + x1) / 2, y, label, ha='center', va='center', color='white', fontweight='bold', fontsize=12)


def arrow(ax, a, b, c=GREY, lw=1.8):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=14, color=c, lw=lw))


fig = plt.figure(figsize=(17, 6.4), dpi=160)
gs = fig.add_gridspec(1, 2, left=0.06, right=0.98, top=0.80, bottom=0.06, wspace=0.18)

ax = fig.add_subplot(gs[0]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: the decision at a branch',
      'SPAdes collapses the two copies of repeat R into one node. Entering from X, the walk\n'
      'can leave to Y or to Z. Score each choice by aligning X…R…Y and X…R…Z to the guide.')
y0 = 0.80
bar(ax, 0.02, 0.18, y0 + 0.10, BLUE, 'X'); bar(ax, 0.02, 0.18, y0 - 0.10, AQUA, 'W')
bar(ax, 0.38, 0.58, y0, GREY, 'R')
bar(ax, 0.78, 0.94, y0 + 0.10, ORANGE, 'Y'); bar(ax, 0.78, 0.94, y0 - 0.10, YEL, 'Z')
for a, b in (((0.18, y0 + 0.10), (0.38, y0 + 0.02)), ((0.18, y0 - 0.10), (0.38, y0 - 0.02)),
             ((0.58, y0 + 0.02), (0.78, y0 + 0.10)), ((0.58, y0 - 0.02), (0.78, y0 - 0.10))):
    arrow(ax, a, b)
ax.text(-0.01, y0, 'graph', ha='right', va='center', fontsize=12, color=TEXT)

ya, yb, yg = 0.46, 0.30, 0.10
for y, last, c, lab in ((ya, 'Y', ORANGE, 'walk 1'), (yb, 'Z', YEL, 'walk 2')):
    bar(ax, 0.10, 0.30, y, BLUE, 'X'); bar(ax, 0.30, 0.55, y, GREY, 'R'); bar(ax, 0.55, 0.75, y, c, last)
    ax.add_patch(Rectangle((0.20, y - 0.06), 0.45, 0.12, fc='none', ec=TEXT, lw=1.2, ls='--'))
    ax.text(0.08, y, lab, ha='right', va='center', fontsize=12, color=TEXT)
ax.text(0.425, ya + 0.085, 'window = end of X + all of R + start of next', ha='center', fontsize=10, color=TEXT2)
ax.add_patch(Rectangle((0.0, yg - 0.04), 1, 0.08, fc=TRACK, ec='none'))
bar(ax, 0.10, 0.30, yg, BLUE, 'X'); bar(ax, 0.30, 0.55, yg, GREY, 'R'); bar(ax, 0.55, 0.75, yg, ORANGE, 'Y')
ax.text(-0.01, yg, 'guide', ha='right', va='center', fontsize=12, color=TEXT)
ax.add_patch(Polygon([(0.20, yb - 0.06), (0.65, yb - 0.06), (0.65, yg + 0.04), (0.20, yg + 0.04)], fc=BLUE, alpha=0.12, ec='none'))
ax.text(0.80, ya, 'aligns end to end:\nhigh score → take it', va='center', fontsize=10.5, color=TEXT)
ax.text(0.80, yb, 'only X…R aligns:\nlower score', va='center', fontsize=10.5, color=TEXT2)

ax = fig.add_subplot(gs[1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
title(ax, 'Sketch: why the window must span the whole repeat',
      'A window covering only the end of R plus the next piece finds a match for BOTH choices,\n'
      'because the guide has both copies of R. Only the unique piece before R tells them apart.')
yg, y1, y2 = 0.80, 0.50, 0.22
ax.add_patch(Rectangle((0.0, yg - 0.04), 1, 0.08, fc=TRACK, ec='none'))
for x0, a, c, b in ((0.02, 'X', ORANGE, 'Y'), (0.52, 'W', YEL, 'Z')):
    bar(ax, x0, x0 + 0.12, yg, BLUE if a == 'X' else AQUA, a); bar(ax, x0 + 0.12, x0 + 0.30, yg, GREY, 'R')
    bar(ax, x0 + 0.30, x0 + 0.44, yg, c, b)
ax.text(-0.01, yg, 'guide', ha='right', va='center', fontsize=12, color=TEXT)
for y, lab, w0, w1, verdict, col in ((y1, 'short window', 0.30, 0.48, 'R+Y and R+Z both found: a tie', RED),
                                    (y2, 'spanning window', 0.08, 0.48, 'X+R+Y found, X+R+Z not: decided', TEXT)):
    bar(ax, 0.02, 0.14, y, BLUE, 'X'); bar(ax, 0.14, 0.32, y, GREY, 'R'); bar(ax, 0.32, 0.46, y, ORANGE, 'Y')
    ax.add_patch(Rectangle((w0, y - 0.065), w1 - w0, 0.13, fc='none', ec=TEXT, lw=1.2, ls='--'))
    ax.text(-0.01, y, lab, ha='right', va='center', fontsize=12, color=TEXT)
    ax.text(0.52, y, verdict, va='center', fontsize=11, color=col)
fig.savefig('viz/graph_method/graph_method_sketch.png', facecolor='white')
print('wrote viz/graph_method/graph_method_sketch.png')
