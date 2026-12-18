"""Three assemblies of JKD6159 drawn against the finished chromosome."""
import subprocess, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

REF = 'bench/jkd6159/ref/chromosome.fa'
RLEN = 2818670
O = 'bench/jkd6159/out/ancestral'
TRACKS = [
    ('SPAdes short reads alone',         'bench/jkd6159/out/spades50/contigs.fasta', '#8a94a6',
     '2 misassemblies     NGA50  20,672'),
    ('+ guide, contigs butted together', f'{O}/sample_aureus__NZ_AP024738.1.fasta',  '#f47230',
     '19 misassemblies     NGA50  263,483'),
    ('+ guide, gaps declared as N',      f'{O}/ngap_best.fasta',                     '#257de0',
     '6 misassemblies     NGA50  2,203,689'),
]

def blocks(fa):
    paf = subprocess.run(['minimap2', '-x', 'asm5', '-c', '-t', '16', REF, fa],
                         capture_output=True, text=True).stdout
    out = []
    for line in paf.splitlines():
        f = line.split('\t')
        if int(f[10]) < 1000: continue
        out.append((int(f[7]), int(f[8]), f[0]))
    return sorted(out)

fig, ax = plt.subplots(figsize=(13, 4.6))
H, PAD = 0.46, 1.0
for i, (label, fa, colour, note) in enumerate(TRACKS):
    y = -i * PAD
    bs = blocks(fa)
    ax.add_patch(Rectangle((0, y - H/2), RLEN, H, facecolor='#eef0f4', edgecolor='none', zorder=1))
    for j, (s, e, q) in enumerate(bs):
        ax.add_patch(Rectangle((s, y - H/2), max(e - s, 1200), H,
                               facecolor=colour, edgecolor='white', linewidth=0.5,
                               alpha=1.0 if j % 2 == 0 else 0.72, zorder=2))
    ax.text(0, y + H/2 + 0.12, label, fontsize=11.5, color='#1f2328')
    ax.text(RLEN, y + H/2 + 0.12, note, fontsize=10.5, color='#5c6370', ha='right')

ax.set_xlim(-30000, RLEN + 30000)
ax.set_ylim(-(len(TRACKS) - 1) * PAD - 0.62, 0.62)
ax.set_yticks([])
ax.set_xticks([0, 500000, 1000000, 1500000, 2000000, 2500000])
ax.set_xticklabels(['0', '0.5', '1.0', '1.5', '2.0', '2.5'])
ax.set_xlabel('position on the finished JKD6159 chromosome (Mb)', fontsize=11, color='#5c6370')
for sp in ('top', 'right', 'left'): ax.spines[sp].set_visible(False)
ax.spines['bottom'].set_color('#c9ced6')
ax.tick_params(colors='#5c6370', length=3)
plt.tight_layout()
plt.savefig('viz/ancestral/assembly_tracks.png', dpi=190, facecolor='white')
print('wrote viz/ancestral/assembly_tracks.png')
