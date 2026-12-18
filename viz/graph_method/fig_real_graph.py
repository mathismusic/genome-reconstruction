"""The real human-window SPAdes graph (Bandage render, coloured by piece type) and one real junction:
the true route from contig NODE_15 to contig NODE_23, traced in the graph against the true genome."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

BLUE, ORANGE, GREY = '#257de0', '#f47230', '#b8bdc9'
TEXT, TEXT2 = '#191919', '#666666'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})
R = json.load(open('viz/graph_method/real_graph/route_example.json'))

fig = plt.figure(figsize=(22, 10), dpi=150)
axg = fig.add_axes([0.01, 0.04, 0.37, 0.80]); axg.axis('off')
axg.imshow(plt.imread('viz/graph_method/real_graph/whole.png'))
fig.text(0.01, 0.95, 'Real data: the whole SPAdes graph of the human 5 Mb window (Bandage)', fontsize=15, fontweight='bold', color=TEXT)
fig.text(0.01, 0.935, 'Each line or box is one piece; longer sequence is drawn longer. 167 long one-copy pieces (blue)\n'
         'all plug into one knot of 974 short pieces that occur several times (orange). Grey: short one-copy pieces.',
         fontsize=11, color=TEXT2, va='top', linespacing=1.35)

ax = fig.add_axes([0.41, 0.04, 0.58, 0.80]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
fig.text(0.41, 0.95, 'Real data: one junction, the true route from contig NODE_15 to contig NODE_23', fontsize=15, fontweight='bold', color=TEXT)
fig.text(0.41, 0.935, 'Traced in the graph against the true genome: 13 short pieces (726 bp) between two long contigs. The walk faces a\n'
         'fork at 7 of the 14 steps (grey stubs). Most pieces are also part of other contigs: they occur several times, so this route uses another copy.',
         fontsize=11, color=TEXT2, va='top', linespacing=1.35)
items = [(f'NODE_15\n({R["start"]["contig_len"] // 1000} kb)', None, None, [], BLUE, 1)] + \
        [(f'×{s["copies"]}' if s['copies'] > 1 else '×1', s['copies'], s['len'], [c.replace('NODE_', 'N') for c in s['contigs']],
          BLUE if s['one_copy_long'] else ORANGE if s['copies'] > 1 else GREY, s['exits_before']) for s in R['steps']]
items[-1] = (f'NODE_23\n({R["end_contig_len"] // 1000} kb)', None, None, [], BLUE, R['steps'][-1]['exits_before'])
rows = [items[:8], items[8:]]
w, gap = 0.085, 0.032
for r, row in enumerate(rows):
    y = 0.70 - r * 0.42
    for i, (lab, cp, ln, cts, col, ex) in enumerate(row):
        x = 0.02 + i * (w + gap) if r == 0 else 0.02 + (7 - len(row) + 1 + i) * (w + gap) - (0 if i else 0)
        if r == 1: x = 0.02 + i * (w + gap)
        big = col == BLUE and cp is None
        ax.add_patch(Rectangle((x, y - 0.05), w, 0.10, fc=col, ec='white', lw=2))
        ax.text(x + w / 2, y, lab, ha='center', va='center', color='white' if col != GREY else TEXT, fontweight='bold', fontsize=10 if big else 12)
        if ln: ax.text(x + w / 2, y + 0.065, f'{ln} bp', ha='center', fontsize=9, color=TEXT2)
        if cts and col != BLUE:
            ax.text(x + w / 2, y - 0.07, 'also in\n' + '\n'.join(', '.join(cts[k:k + 2]) for k in range(0, len(cts), 2)) if cp and cp > 1 else 'own tiny\ncontig ' + cts[0],
                    ha='center', va='top', fontsize=8.5, color=TEXT2, linespacing=1.2)
        if i + 1 < len(row):
            ax.add_patch(FancyArrowPatch((x + w, y), (x + w + gap, y), arrowstyle='-|>', mutation_scale=11, color=TEXT2, lw=1.4))
        nxt_ex = row[i + 1][5] if i + 1 < len(row) else (rows[1][0][5] if r == 0 else 1)
        if nxt_ex > 1:
            ax.add_patch(FancyArrowPatch((x + w, y + 0.02), (x + w + gap * 0.8, y + 0.11), arrowstyle='-|>', mutation_scale=9, color=GREY, lw=1.3))
    if r == 0:
        xe = 0.02 + 7 * (w + gap) + w
        ax.add_patch(FancyArrowPatch((xe, y), (xe + 0.02, y), arrowstyle='-', color=TEXT2, lw=1.4))
        ax.text(xe + 0.025, y, '→ continues\nbelow', va='center', fontsize=9, color=TEXT2)
ax.text(0.02, 0.02, '×n = copies from read depth. Orange: piece occurs several times in the genome. Grey stub: another exit the graph offers at that step.',
        fontsize=10, color=TEXT2)
fig.savefig('viz/graph_method/real_graph.png', facecolor='white')
print('ok')
