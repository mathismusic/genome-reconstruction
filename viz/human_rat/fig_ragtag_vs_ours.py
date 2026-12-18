"""Figure: RagTag vs our scaffolder on CHM13 chr6:96-101 Mb. Top row: two labelled sketches of
the idea. Bottom row: real outputs (orangutan guide) and the QUAST NGA50 summary.
Inputs are the files written by bench/human_rat/run_guided.sh and run_ours_traced.sh."""
import subprocess, re, csv, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon
from matplotlib.colors import LinearSegmentedColormap

B = 'bench/human_rat/'
MM2 = '/home/kagaram2/miniconda3/envs/cs466-guide/bin/minimap2'
TRUTH_LEN = 5_000_000
BLUE, ORANGE, GREY, RED = '#257de0', '#f47230', '#8a93a6', '#dc3c3d'
TEXT, TEXT2, TRACK = '#191919', '#666666', '#eef0f4'
CMAP = LinearSegmentedColormap.from_list('pos', ['#84b9f3', '#0e3d7e'])
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11})


def clen(name): return int(name.split('_')[3])


paf = subprocess.run([MM2, '-x', 'asm5', '--secondary=no', '-t', '8', B + 'ref/hs6_96_101.fa',
                      B + 'out/spades/contigs.fasta'], capture_output=True, text=True, check=True).stdout
best = {}
for line in paf.splitlines():
    f = line.split('\t')
    if f[0] not in best or int(f[10]) > best[f[0]][3]:
        best[f[0]] = (int(f[7]), int(f[8]), f[4], int(f[10]), int(f[11]))
truth = {q: (a, b, s) for q, (a, b, s, blk, mq) in best.items() if mq >= 20}


def title(ax, t, sub):
    ax.text(0, 1.13, t, transform=ax.transAxes, fontsize=15, fontweight='bold', color=TEXT, va='bottom')
    ax.text(0, 1.11, sub, transform=ax.transAxes, fontsize=11, color=TEXT2, va='top', linespacing=1.35)


def bar(ax, x0, x1, y, color, h=0.09, label=None, hatch=None, lc='white'):
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=color, ec=TEXT2 if hatch else 'white',
                           lw=0.8 if hatch else 1.2, hatch=hatch))
    if label: ax.text((x0 + x1) / 2, y, label, ha='center', va='center', color=lc, fontweight='bold', fontsize=12)


def ribbon(ax, a0, a1, ya, b0, b1, yb, color, flip=False, alpha=0.32):
    pts = [(a0, ya), (a1, ya), (b0, yb), (b1, yb)] if flip else [(a0, ya), (a1, ya), (b1, yb), (b0, yb)]
    ax.add_patch(Polygon(pts, fc=color, ec='none', alpha=alpha))


def rowlabel(ax, y, text, sub=None):
    ax.text(-0.02, y + (0.03 if sub else 0), text, ha='right', va='center', fontsize=12, color=TEXT)
    if sub: ax.text(-0.02, y - 0.05, sub, ha='right', va='center', fontsize=9.5, color=TEXT2)


def blank(ax):
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')


fig = plt.figure(figsize=(17, 11.5), dpi=160)
gs = fig.add_gridspec(2, 2, left=0.10, right=0.98, top=0.90, bottom=0.08, wspace=0.40, hspace=0.45)

# --- A: sketch, what placing contigs on a guide means -----------------------------------
ax = fig.add_subplot(gs[0, 0]); blank(ax)
title(ax, 'Sketch: what a scaffolder does',
      'SPAdes hands back pieces (contigs) in no particular order. The scaffolder finds where each\n'
      'piece matches the guide genome and lays the pieces out in the guide\'s order.')
cols = {1: GREY, 2: BLUE, 3: ORANGE, 4: '#00b894'}
yc, yg, ys = 0.86, 0.50, 0.12
for x0, k in zip([0.02, 0.27, 0.52, 0.77], [3, 1, 4, 2]): bar(ax, x0, x0 + 0.2, yc, cols[k], label=str(k))
ax.add_patch(Rectangle((0, yg - 0.045), 1, 0.09, fc=TRACK, ec='none'))
gpos = {1: (0.04, 0.24), 2: (0.29, 0.49), 3: (0.53, 0.73), 4: (0.77, 0.97)}
for k, (a, b) in gpos.items(): bar(ax, a, b, yg, cols[k], label=str(k))
for x0, k in zip([0.02, 0.27, 0.52, 0.77], [3, 1, 4, 2]):
    ribbon(ax, x0, x0 + 0.2, yc - 0.045, *gpos[k], yg + 0.045, cols[k])
for k, (a, b) in gpos.items():
    bar(ax, a, b, ys, cols[k], label=str(k)); ribbon(ax, a, b, yg - 0.045, a, b, ys + 0.045, cols[k], alpha=0.18)
rowlabel(ax, yc, 'contigs', 'unordered'); rowlabel(ax, yg, 'guide genome', 'e.g. chimp')
rowlabel(ax, ys, 'scaffold', 'guide order')

# --- B: sketch, why ours copies a contig ------------------------------------------------
ax = fig.add_subplot(gs[0, 1]); blank(ax)
title(ax, 'Sketch: why ours goes wrong on human',
      'Contig 2 contains a repeat (hatched). Human L1 repeats have thousands\n'
      'of copies. RagTag puts contig 2 where it matches best, once.\n'
      'Ours puts a copy wherever any part of it matches.')
yg, yr, yo = 0.86, 0.50, 0.12
ax.add_patch(Rectangle((0, yg - 0.045), 1, 0.09, fc=TRACK, ec='none'))
C1, C2, C3 = (0.02, GREY, '1'), (0.19, BLUE, '2'), (0.36, ORANGE, '3')
REP = (0.09, 0.13)   # repeat position inside contig 2, as offsets from its left end
def contig(row, x0, c, k):
    bar(ax, x0, x0 + 0.15, row, c, label=k)
    if k == '2': bar(ax, x0 + REP[0], x0 + REP[1], row, 'white', hatch='////', h=0.05)
for x0, c, k in (C1, C2, C3): contig(yg, x0, c, k)
reps = (0.64, 0.86)
for a in reps: bar(ax, a, a + 0.04, yg, 'white', hatch='////')
rowlabel(ax, yg, 'guide genome'); rowlabel(ax, yr, 'RagTag'); rowlabel(ax, yo, 'ours')
for x0, c, k in (C1, C2, C3): contig(yr, x0, c, k); contig(yo, x0, c, k)
ribbon(ax, 0.19, 0.34, yg - 0.045, 0.19, 0.34, yr + 0.045, BLUE)
for a, x0 in zip(reps, (0.55, 0.72)):
    contig(yo, x0, BLUE, '2')
    ribbon(ax, a, a + 0.04, yg - 0.045, x0 + REP[0], x0 + REP[1], yo + 0.045, BLUE, alpha=0.45)
for x in (0.53, 0.705):
    ax.plot([x, x], [yo - 0.065, yo + 0.065], color=RED, lw=2.5)
ax.text(0.55, yo - 0.13, 'contig 2 copied where only its repeat matches → wrong neighbours',
        ha='center', color=RED, fontsize=10.5)

# --- C: real data, orangutan guide ------------------------------------------------------
sub = gs[1, 0].subgridspec(2, 1, hspace=0.55)


def track(ax, blocks, total, lab, lab2):
    blank(ax)
    yt, yb, h = 0.82, 0.18, 0.13
    for i in range(400):
        ax.add_patch(Rectangle((i / 400, yt - h / 2), 1 / 400 + 1e-4, h, fc=CMAP(i / 400), ec='none'))
    for y, a, b in ((yt, 'real human', '5.0 Mb'), (yb, lab, lab2)):
        ax.text(-0.02, y, f'{a}\n{b}', ha='right', va='center', fontsize=11, color=TEXT, linespacing=1.15)
    ax.add_patch(Rectangle((0, yb - h / 2), 1, h, fc=TRACK, ec='none'))
    for x0, x1, q, o in blocks:
        if q not in truth: continue
        t0, t1, s = truth[q]
        c = ORANGE if q == HL else CMAP(((t0 + t1) / 2) / TRUTH_LEN)
        ax.add_patch(Rectangle((x0 / total, yb - h / 2), max((x1 - x0) / total, 0.0015), h, fc=c, ec='none'))
        ribbon(ax, x0 / total, x1 / total, yb + h / 2, t0 / TRUTH_LEN, t1 / TRUTH_LEN, yt - h / 2, c,
               flip=(s == '+') != (o == '+'), alpha=0.28)


HL = None
rt = [l.rstrip('\n').split('\t') for l in open(B + 'out/ragtag_orangutan_default/ragtag.scaffold.agp') if not l.startswith('#')]
sizes = {}
for f in rt: sizes[f[0]] = max(sizes.get(f[0], 0), int(f[2]))
main = max(sizes, key=sizes.get)
rblocks = [(int(f[1]), int(f[2]), f[5], f[8]) for f in rt if f[0] == main and f[4] == 'W']
ax = fig.add_subplot(sub[0])
track(ax, rblocks, sizes[main], 'RagTag', f'{sizes[main] / 1e6:.1f} Mb')
ax.text(0, 1.32, 'Real output, orangutan as the guide', transform=ax.transAxes, fontsize=15, fontweight='bold', color=TEXT)
ax.text(0, 1.10, 'Colour = where the piece really sits in human. A correct scaffold fades smoothly light → dark.\n'
        f'RagTag: {len(rblocks)} pieces, ribbons all parallel.', transform=ax.transAxes, fontsize=11, color=TEXT2,
        va='center', linespacing=1.35)

order = [l.split('\t') for l in open(B + 'out/ourst_orangutan/ours.agp')]
import collections
cnt = collections.Counter(f[5] for f in order); HL, ncopy = cnt.most_common(1)[0]
gap, x, oblocks = 20_000, 0, []
for f in order:
    L = clen(f[5]); oblocks.append((x, x + L, f[5], f[8].strip())); x += L + gap
seq = ''.join(l.strip() for l in open(B + 'out/ourst_orangutan/ours.fasta').read().split('>')[1].splitlines()[1:])
seq_bp = len(seq) - seq.upper().count('N')
ax = fig.add_subplot(sub[1])
track(ax, oblocks, x, 'ours', f'{seq_bp / 1e6:.1f} Mb')
ax.text(0, 1.16, f'Ours: {len(oblocks)} pieces from {len(cnt)} contigs = {seq_bp / 1e6:.1f} Mb of sequence for a 5.0 Mb region\n'
        f'(N-gaps not drawn). Orange = one {clen(HL) / 1e3:.0f} kb contig, copied {ncopy}×.', transform=ax.transAxes,
        fontsize=11, color=TEXT2, va='center', linespacing=1.35)

# --- D: real data, NGA50 summary --------------------------------------------------------
ax = fig.add_subplot(gs[1, 1])
rep = {r[0]: r for r in csv.reader(open(B + 'out/quast_ragtag_vs_ours/transposed_report.tsv'), delimiter='\t')}
hdr = rep['Assembly']; col = hdr.index('NGA50')
nga = lambda a: int(rep[a][col]) / 1e6
wrong = {}
for fn in ('out/joins.txt', 'out/joins_ours_traced.txt'):
    for line in open(B + fn):
        m = re.match(r'(\S+).*?joins=(\d+) correct=\d+ wrong=(\d+)', line)
        wrong[m.group(1).replace('ourst_', 'ours_')] = (int(m.group(3)), int(m.group(2)))
guides = [('rat', 'rat'), ('orangutan', 'orangutan'), ('chimp', 'chimp'), ('oracle', 'human (perfect)')]
w = 0.36
for i, (g, lab) in enumerate(guides):
    for dx, key, c, name in ((-w / 2, f'ragtag_{g}_default', BLUE, 'RagTag'), (w / 2, f'ours_{g}', ORANGE, 'ours')):
        v = nga(key); ax.bar(i + dx, v, w * 0.94, color=c, label=name if i == 0 else None)
        wr, tot = wrong[key]
        ax.text(i + dx, v + 0.08, f'{v:.2f}', ha='center', va='bottom', fontsize=10, color=TEXT)
        ax.text(i + dx, -0.32, f'{wr}/{tot}', ha='center', va='top', fontsize=10, color=RED if wr > 5 else TEXT2)
base = nga('spades')
ax.axhline(base, color=TEXT2, ls='--', lw=1.2, label=f'no guide: {base:.2f}')
ax.set_xticks(range(4)); ax.set_xticklabels([l for _, l in guides]); ax.tick_params(axis='x', pad=26, length=0)
ax.annotate('wrong joins', xy=(-0.01, -0.32), xycoords=('axes fraction', 'data'), ha='right', va='top', fontsize=10, color=TEXT2)
ax.set_ylabel('NGA50 (Mb)', color=TEXT2); ax.set_ylim(0, 5.6); ax.set_xlim(-0.75, 3.65)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
ax.spines['left'].set_color('#cccccc'); ax.spines['bottom'].set_color('#cccccc')
ax.grid(axis='y', color='#eeeeee'); ax.set_axisbelow(True)
ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(0.0, 0.82), fontsize=11)
title(ax, 'Real result, all four guides',
      'NGA50 = length of the correct pieces. Higher is better;\n'
      '5.0 = the whole region in one piece. Under each bar: wrong joins /\n'
      'all joins, checked against the real human sequence.')

fig.savefig('viz/human_rat/ragtag_vs_ours.png', facecolor='white')
print('wrote viz/human_rat/ragtag_vs_ours.png')
