"""The whole pipeline on Syn3B, one row per stage, each piece keeping its colour."""
import subprocess, re, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import Rectangle, Polygon

BLUE, ORANGE, GREEN, GREY, INK, MUTED, BG = '#257de0', '#f47230', '#00b894', '#b9bfca', '#1f2328', '#5c6370', '#eef0f4'
CTG = 'out/spades50/contigs.fasta'
GUIDE, TRUE = 'ref/syn1.0.fa', 'ref/syn3A.fa'
SCAF = '/tmp/claude-2079/s/089640475527/scratchpad/syn3b_ngap.fasta'
GFA = 'out/spades50/assembly_graph_after_simplification.gfa'
S = '/tmp/claude-2079/s/089640475527/scratchpad'
colour = lambda n: BLUE if n.startswith('NODE_1_') else ORANGE if n.startswith('NODE_2_') else \
                   GREEN if re.match(r'NODE_[3-7]_', n) else None
flen = lambda f: sum(len(l.strip()) for l in open(f) if l[0] != '>')

def blocks_split(target, query, min_del=300):
    out = subprocess.run(['minimap2', '-x', 'asm20', '-c', '-t', '16', '-N', '10', '-p', '0.5', target, query],
                         capture_output=True, text=True).stdout
    res = []
    for l in out.splitlines():
        f = l.split('\t')
        if int(f[10]) < 400: continue
        cg = next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))
        t = int(f[7]); start = t
        for n, op in re.findall(r'(\d+)([MIDNX=])', cg):
            n = int(n)
            if op in 'M=X': t += n
            elif op in 'DN':
                if n >= min_del:
                    res.append((f[0], start, t)); start = t + n
                t += n
        res.append((f[0], start, t))
    return res

def paf(target, query, extra=()):
    out = subprocess.run(['minimap2', '-x', 'asm5', '-c', '-t', '16', *extra, target, query],
                         capture_output=True, text=True).stdout
    return [l.split('\t') for l in out.splitlines()]

# ---- Bandage image of the SPAdes graph, segments coloured by the piece they belong to
seg2c = {}
lines = open('out/spades50/contigs.paths').read().split('\n')
for name, path in zip(lines[0::2], lines[1::2]):
    if name.endswith("'") or not colour(name): continue
    for s in re.split('[,;]', path):
        if s: seg2c.setdefault(s[:-1], colour(name))
for s in re.split('[,;]', lines[1]):
    pass
with open(f'{S}/syn3b_coloured.gfa', 'w') as fh:
    for l in open(GFA):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'S':
            fh.write('\t'.join(f + [f'CL:z:{seg2c.get(f[1], GREY)}']) + '\n')
        else:
            fh.write(l)
subprocess.run(f'QT_QPA_PLATFORM=offscreen Bandage image {S}/syn3b_coloured.gfa {S}/syn3b_graph.png '
               '--height 900 --colour custom --nodewidth 12 --edgewidth 2 --outline 0', shell=True, check=True)

fig = plt.figure(figsize=(15, 15.5))
gs = fig.add_gridspec(4, 1, height_ratios=[3.0, 1.25, 1.25, 2.3], hspace=0.42)

def title(ax, n, who, text, sub=None, y=1.0):
    ax.text(0.0, y + 0.02, f'{n}.  ', transform=ax.transAxes, fontsize=15, weight='bold', color=INK, va='bottom')
    ax.text(0.03, y + 0.02, who, transform=ax.transAxes, fontsize=15, weight='bold',
            color=BLUE if who == 'OURS' else MUTED, va='bottom')
    ax.text(0.03 + 0.012 * len(who) + 0.012, y + 0.02, text, transform=ax.transAxes, fontsize=14, color=INK, va='bottom')
    if sub: ax.text(0.03, y - 0.06, sub, transform=ax.transAxes, fontsize=11, color=MUTED, va='top')

# ---- row 1: SPAdes graph
ax = fig.add_subplot(gs[0]); ax.axis('off')
title(ax, 1, 'SPAdes', '(existing tool):  short reads  →  pieces.   Its graph of Syn3B:')
img = mpimg.imread(f'{S}/syn3b_graph.png')
ax.imshow(img, extent=(0.0, 0.62, 0.0, 0.62 * img.shape[0] / img.shape[1] * 15 / (15.5 * 3.0 / 7.8) ), aspect='auto')
ax.set_xlim(0, 1); ax.set_ylim(0, 1)
for i, (c, t) in enumerate([(BLUE, 'piece 1   (283 kb)'), (ORANGE, 'piece 2   (252 kb)'),
                            (GREEN, '5 small pieces of a region the genome has twice'),
                            (GREY, 'tiny leftovers')]):
    y = 0.72 - i * 0.12
    ax.add_patch(Rectangle((0.66, y - 0.03), 0.025, 0.06, color=c, transform=ax.transAxes))
    ax.text(0.695, y, t, transform=ax.transAxes, va='center', fontsize=12, color=INK)
ax.text(0.66, 0.16, 'SPAdes can\'t tell how these pieces connect,\nso it stops here: pieces, not one genome.',
        transform=ax.transAxes, fontsize=11.5, color=MUTED, va='center')

def bar(ax, y, L, h=0.32):
    ax.add_patch(Rectangle((0, y - h/2), L, h, facecolor=BG, edgecolor='none'))

# ---- row 2: pieces on the guide
ax = fig.add_subplot(gs[1]); ax.axis('off')
GL = flen(GUIDE)
title(ax, 2, 'OURS', 'step 1:  find where each piece lies on the guide genome (syn1.0, Syn3\'s ancestor)',
      'grey = genes the ancestor has but Syn3 lost (Syn3 was built by deleting them).   green pieces land in 2 places each.', y=1.05)
bar(ax, 0, GL)
for q, a, b in blocks_split(GUIDE, CTG):
    c = colour(q)
    if c: ax.add_patch(Rectangle((a, -0.16), max(b - a, 800), 0.32, color=c, lw=0))
ax.text(-GL * 0.01, 0, 'guide\nsyn1.0', ha='right', va='center', fontsize=11.5, color=INK)
ax.text(GL, -0.3, f'{GL/1e6:.2f} Mb', ha='right', va='top', fontsize=10, color=MUTED)
ax.set_xlim(-GL * 0.08, GL * 1.01); ax.set_ylim(-0.6, 0.75)

# ---- row 3: the scaffold
ax = fig.add_subplot(gs[2]); ax.axis('off')
SL = flen(SCAF.replace('.fasta', '.fasta'))
scaf_seq = ''.join(l.strip() for l in open(SCAF) if l[0] != '>' )
first = open(SCAF).read().split('>')[1]; scaf_main = ''.join(first.split('\n')[1:]); SL = len(scaf_main)
with open(f'{S}/scaf_main.fa', 'w') as fh: fh.write('>s\n' + scaf_main + '\n')
title(ax, 3, 'OURS', 'step 2:  glue the pieces together in that order  →  the scaffold',
      'one sequence, every letter from our own reads.   short runs of N mark small unknown gaps (4.9 kb total).', y=1.05)
bar(ax, 0, SL)
for f in paf(f'{S}/scaf_main.fa', CTG, ('-N', '10', '-p', '0.5')):
    c = colour(f[0])
    if c and int(f[10]) >= 0.8 * min(int(f[1]), 2000):
        ax.add_patch(Rectangle((int(f[7]), -0.16), max(int(f[8]) - int(f[7]), 1500), 0.32, color=c))
ax.text(-GL * 0.01, 0, 'our\nscaffold', ha='right', va='center', fontsize=11.5, color=INK)
ax.text(SL, -0.3, f'{SL/1e3:.0f} kb', ha='right', va='top', fontsize=10, color=MUTED)
ax.set_xlim(-GL * 0.08, GL * 1.01); ax.set_ylim(-0.6, 0.75)

# ---- row 4: QUAST
ax = fig.add_subplot(gs[3]); ax.axis('off')
TL = flen(TRUE)
title(ax, 4, 'QUAST', '(existing tool):  line the scaffold up against the true genome, then score it',
      'straight bands = our scaffold matches the real genome (a circle, so drawn from where our scaffold starts).', y=1.08)
hits = [(int(f[2]), int(f[3]), int(f[7]), int(f[8]), f[4]) for f in paf(TRUE, f'{S}/scaf_main.fa') if int(f[10]) >= 1000]
off = min(hits, key=lambda h: h[0])
off = off[2] - off[0]
YT, YB, H = 0.80, 0.30, 0.10
ax.add_patch(Rectangle((0, YT - H/2), TL, H, facecolor=BG, edgecolor='none'))
ax.add_patch(Rectangle((0, YB - H/2), SL, H, facecolor=BG, edgecolor='none'))
pieces = [(q, a, b) for q, a, b in [(f[0], int(f[7]), int(f[8])) for f in paf(f'{S}/scaf_main.fa', CTG, ('-N', '10', '-p', '0.5'))
           if colour(f[0]) and int(f[10]) >= 0.8 * min(int(f[1]), 2000)]]
for qs, qe, ts, te, st in hits:
    a = (ts - off) % TL
    parts = [(qs, qe, a, a + (te - ts))]
    if a + (te - ts) > TL:
        cut = TL - a
        parts = [(qs, qs + cut, a, TL), (qs + cut, qe, 0, te - ts - cut)]
    for q0, q1, t0, t1 in parts:
        ax.add_patch(Rectangle((t0, YT - H/2), t1 - t0, H, color='#8a94a6', lw=0))
        ax.add_patch(Polygon([(t0, YT - H/2), (t1, YT - H/2), (q1, YB + H/2), (q0, YB + H/2)],
                             facecolor='#8a94a6', alpha=0.25, edgecolor='none'))
for q, a, b in pieces:
    ax.add_patch(Rectangle((a, YB - H/2), max(b - a, 1500), H, color=colour(q), lw=0))
ax.text(-GL * 0.01, YT, 'true\ngenome', ha='right', va='center', fontsize=11.5, color=INK)
ax.text(-GL * 0.01, YB, 'our\nscaffold', ha='right', va='center', fontsize=11.5, color=INK)
ax.set_xlim(-GL * 0.08, GL * 1.01); ax.set_ylim(-0.75, 1.05)

rows = [('', 'SPAdes pieces', 'our scaffold'),
        ('pieces', '6', '1'),
        ('% of true genome present', '99.04 %', '99.94 %'),
        ('NGA50: half the genome sits in correct stretches at least this long', '283 kb', '543 kb'),
        ('misassemblies: wrong joins', '1', '1'),
        ('(that 1 is a 1.2 kb insert engineered into Syn3B, which the true-genome file lacks)', '', '')]
for i, (a, b, c) in enumerate(rows):
    y = 0.05 - i * 0.16
    w = 'bold' if i == 0 else 'normal'
    ax.text(0.0, y, a, fontsize=11.5 if i < 5 else 10, color=INK if i < 5 else MUTED, va='center', weight=w)
    ax.text(GL * 0.60, y, b, fontsize=11.5, color=INK, va='center', ha='right', weight=w)
    ax.text(GL * 0.66, y, c, fontsize=11.5, color=BLUE if i else INK, va='center', weight='bold')
ax.text(-GL * 0.01, -0.27, 'scores', ha='right', va='center', fontsize=11.5, color=INK)

plt.savefig('viz/ancestral/pipeline_syn3b.png', dpi=150, facecolor='white', bbox_inches='tight')
print('wrote viz/ancestral/pipeline_syn3b.png')
