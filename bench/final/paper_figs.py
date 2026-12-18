"""Paper figures in Krishna's house style (viz/paper_style.py), written to results/figs/ as pdf and 300-dpi png.

contiguity   NGA50 (log) and misassemblies per case x real guide (rat excluded), one dot per method
joins        what each join of ours and of GraphAligner is: right partner with ok fill, right partner with another
             fill, wrong partner
backing      guide-backed breaks joined by ours (results/guide_backing.tsv)

usage: python bench/final/paper_figs.py   (cs466 env, from the repo root)
"""
import csv, os, sys
sys.path.insert(0, 'viz')
from paper_style import plt, METHODS, COLOR, style_axes, legend_below
from matplotlib.patches import Patch
from matplotlib.transforms import blended_transform_factory

R = list(csv.DictReader(open('results/summary.tsv'), delimiter='\t'))
ROW = {(r['case'], r['guide'], r['method']): r for r in R}
SPADES = {r['case']: r for r in R if r['method'] == 'spades'}
# (case, guide in summary.tsv, group label, column label, held-out)
COLS = [('syn3b', 'syn1.0', 'Syn3B', 'syn1.0', False), ('jkd6159', 'S. aureus AP024738', 'JKD6159', 'AP024738', False),
        ('human_chr6', 'chimp', 'chr6', 'chimp', False), ('human_chr6', 'orangutan', 'chr6', 'orang.', False),
        ('human_chr2', 'chimp', 'chr2', 'chimp', True), ('human_chr2', 'orangutan', 'chr2', 'orang.', True),
        ('human_chr11', 'chimp', 'chr11', 'chimp', True), ('human_chr11', 'orangutan', 'chr11', 'orang.', True),
        ('fly1', 'D. simulans', 'fly 1', 'D. sim.', False), ('fly1', 'D. yakuba', 'fly 1', 'D. yak.', False),
        ('fly2', 'D. simulans', 'fly 2', 'D. sim.', True), ('fly2', 'D. yakuba', 'fly 2', 'D. yak.', True)]
KEY = {'spades': 'SPADES', 'ragtag_default': 'RAGTAG', 'graphaligner': 'GRAPHALIGNER', 'v8': 'OURS'}
OUT = 'results/figs'


def row(case, guide, m):
    return SPADES[case] if m == 'spades' else ROW[(case, guide, m)]


def columns(ax, label_y):
    """Held-out shading, group separators, column ticks and group labels under them."""
    groups = []
    for i, (_, _, grp, _, held) in enumerate(COLS):
        if groups and groups[-1][0] == grp: groups[-1][2] = i
        else: groups.append([grp, i, i, held])
    tr = blended_transform_factory(ax.transData, ax.transAxes)
    for grp, a, b, held in groups:
        if held: ax.axvspan(a - 0.5, b + 0.5, color='#f3f3f3', zorder=0, lw=0)
        if a: ax.axvline(a - 0.5, color='#cccccc', lw=0.5, zorder=0)
        if label_y is not None:
            ax.text((a + b) / 2, label_y, grp + (' (held-out)' if held else ''), transform=tr, ha='center', va='top', fontsize=7.5)
    ax.set_xticks(range(len(COLS))); ax.set_xticklabels([c[3] for c in COLS], fontsize=6.5)
    ax.set_xlim(-0.5, len(COLS) - 0.5)


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(f'{OUT}/{name}.pdf'); fig.savefig(f'{OUT}/{name}.png', dpi=300); plt.close(fig)


def contiguity():
    methods = ['spades', 'ragtag_default', 'graphaligner', 'v8']
    off = dict(zip(methods, (-0.27, -0.09, 0.09, 0.27)))
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(5.5, 3.9), sharex=True)
    for m in methods:
        xs, n50, mis = [], [], []
        for i, (case, g, *_) in enumerate(COLS):
            r = row(case, g, m)
            if r['status'] != 'ok': continue
            xs.append(i + off[m]); n50.append(int(r['NGA50']) / 1000); mis.append(int(r['misassemblies']))
        for ax, ys in ((a1, n50), (a2, mis)):
            ax.plot(xs, ys, 'o', color=COLOR[KEY[m]], ms=3.6, mew=0, zorder=3)
        if m == 'v8':
            for x, y in zip(xs, n50):
                case, g = COLS[round(x - off[m])][:2]
                others = [int(row(case, g, o)['NGA50']) / 1000 for o in methods if o != m and row(case, g, o)['status'] == 'ok']
                below = any(y < o <= 1.8 * y for o in others)  # a dot just above would sit under the label
                a1.annotate(f'{y:,.0f}', (x, y), xytext=(0, -3.5 if below else 3.5), textcoords='offset points', ha='center',
                            va='top' if below else 'bottom', fontsize=5.5, color='#222222')
    a1.set_yscale('log'); a1.set_ylim(10, 9000)
    style_axes(a1, 'Contiguity', 'NGA50 (kb)'); style_axes(a2, 'Errors', 'misassemblies')
    columns(a1, None); columns(a2, -0.2)
    a2.set_ylim(-0.6, 13); a2.set_yticks([0, 4, 8, 12])
    legend_below(fig, methods=[(k, [(t + ('$^\\dagger$' if k == 'RAGTAG' else ''), s) for t, s in p], c) for k, p, c in METHODS])
    fig.tight_layout(rect=[0, 0.06, 1, 1]); fig.subplots_adjust(hspace=0.35)
    save(fig, 'contiguity')


def joins():
    fig, ax = plt.subplots(figsize=(5.5, 2.9))
    for m, dx in (('v8', 0.19), ('graphaligner', -0.19)):
        col = COLOR[KEY[m]]
        for i, (case, g, *_) in enumerate(COLS):
            r = ROW[(case, g, m)]
            ok, right, wrong = int(r['fill_ok']), int(r['joins_right_partner']), int(r['joins_wrong_partner'])
            bottom = 0
            for v, kw in ((ok, dict(color=col)), (right - ok, dict(color=col, alpha=0.4)), (wrong, dict(color='#444444'))):
                if v: ax.bar(i + dx, v, 0.34, bottom=bottom, lw=0, zorder=2, **kw)
                bottom += v
    style_axes(ax, 'Joins and whether they are right', 'joins')
    columns(ax, -0.2)
    fig.legend(handles=[Patch(color=COLOR['GRAPHALIGNER'], label='GraphAligner: right, fill ok'),
                       Patch(color=COLOR['GRAPHALIGNER'], alpha=0.4, label='GraphAligner: right, other fill'),
                       Patch(color='#444444', label='wrong partner'),
                       Patch(color=COLOR['OURS'], label='Ours: right, fill ok'),
                       Patch(color=COLOR['OURS'], alpha=0.4, label='Ours: right, other fill')],
              loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=3, frameon=False, fontsize=7, handlelength=1.2, columnspacing=1.2)
    fig.tight_layout(rect=[0, 0.15, 1, 1])
    save(fig, 'joins')


def backing():
    rows = {r['case_guide']: r for r in csv.DictReader(open('results/guide_backing.tsv'), delimiter='\t')}
    order = [('hs6_chimp', 'chr6, chimp'), ('chr2_chimp', 'chr2, chimp*'), ('chr11_chimp', 'chr11, chimp*'),
             ('hs6_orangutan', 'chr6, orangutan'), ('chr2_orangutan', 'chr2, orangutan*'), ('chr11_orangutan', 'chr11, orangutan*'),
             ('fly_dsim', 'fly 1, D. simulans'), ('fly2_dsim', 'fly 2, D. simulans*'), ('fly_dyak', 'fly 1, D. yakuba'), ('fly2_dyak', 'fly 2, D. yakuba*')]
    segs = [('joined', COLOR['OURS'], {}), ('backed', 'white', dict(edgecolor=COLOR['OURS'], lw=0.8)), ('none', '#dddddd', {})]
    fig, ax = plt.subplots(figsize=(5.5, 2.5))
    for i, (k, _) in enumerate(order):
        r = rows[k]; j, nb = map(int, r['v8_joined_of_backed'].split('/'))
        left = 0
        for v, (_, c, kw) in zip((j, nb - j, int(r['guide_none'])), segs):
            if v:
                ax.barh(i, v, 0.7, left=left, color=c, zorder=2, **({'lw': 0} | kw))
                ax.text(left + v / 2, i, str(v), ha='center', va='center', fontsize=6.5, color='#222222', zorder=3)
            left += v
    ax.set_yticks(range(len(order))); ax.set_yticklabels([l for _, l in order], fontsize=7)
    ax.set_ylim(len(order) - 0.4, -0.6); ax.set_xlim(0, 38)
    for y in (2.5, 5.5): ax.axhline(y, color='#cccccc', lw=0.5)
    style_axes(ax, 'Breaks the guide backs, and whether ours joins them', '')
    ax.grid(axis='y', visible=False); ax.set_xlabel('breaks the graph can resolve', fontsize=8)
    fig.legend(handles=[Patch(color=COLOR['OURS'], label='guide backs it, ours joins it'),
                       Patch(facecolor='white', edgecolor=COLOR['OURS'], label='guide backs it, ours does not'),
                       Patch(color='#dddddd', label='guide does not back it')],
              loc='lower center', bbox_to_anchor=(0.5, 0.0), ncol=3, frameon=False, fontsize=7, handlelength=1.2)
    fig.tight_layout(rect=[0, 0.07, 1, 1])
    save(fig, 'backing')


contiguity(); joins(); backing()
print('wrote', ', '.join(sorted(os.listdir(OUT))))
