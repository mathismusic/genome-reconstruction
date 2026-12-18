"""What a misassembly is, and the 6 in the guided JKD6159 scaffold (guide NZ_AP024738.1).
Coordinates are copied from QUAST's all_alignments tables."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon

BLUE, ORANGE, GREEN, GREY, RED, INK, MUTED = '#257de0', '#f47230', '#00b894', '#8a94a6', '#d63a3a', '#1f2328', '#5c6370'
YT, YB, H = 1.0, 0.0, 0.16

def mapper(windows):
    def f(p):
        for lo, hi, x0, x1 in windows:
            if lo <= p <= hi: return x0 + (p - lo) / (hi - lo) * (x1 - x0)
        raise ValueError(p)
    return f

def track(ax, y, windows, label, sub=None):
    for lo, hi, x0, x1 in windows:
        ax.add_patch(Rectangle((x0, y - H/2), x1 - x0, H, facecolor='#eef0f4', edgecolor='none', zorder=1))
    ax.text(windows[0][2] - 0.02, y, label, ha='right', va='center', fontsize=10.5, color=INK)
    if sub: ax.text(windows[0][2] - 0.02, y - 0.13, sub, ha='right', va='center', fontsize=8.5, color=MUTED)
    for a, b in zip(windows, windows[1:]):
        xm = (a[3] + b[2]) / 2
        ax.text(xm, y, '//', ha='center', va='center', fontsize=11, color=MUTED)

def block(ax, f, y, lo, hi, c):
    ax.add_patch(Rectangle((f(lo), y - H/2), f(hi) - f(lo), H, facecolor=c, edgecolor='white', lw=0.8, zorder=3))

def ngap(ax, f, lo, hi, text=None):
    ax.add_patch(Rectangle((f(lo), YB - H/2), f(hi) - f(lo), H, facecolor='white', edgecolor=GREY,
                           hatch='////', lw=0.8, zorder=3))
    if text: ax.text((f(lo) + f(hi)) / 2, YB - H/2 - 0.1, text, ha='center', va='top', fontsize=9, color=MUTED)

def ribbon(ax, ft, fb, t, b, c, flip=False):
    t0, t1 = ft(t[0]), ft(t[1]); b0, b1 = fb(b[0]), fb(b[1])
    if flip: b0, b1 = b1, b0
    ax.add_patch(Polygon([(t0, YT - H/2), (t1, YT - H/2), (b1, YB + H/2), (b0, YB + H/2)],
                         closed=True, facecolor=c, alpha=0.28, edgecolor='none', zorder=2))

def mark(ax, x, n):
    ax.plot([x, x], [YB - H/2 - 0.02, YB + H/2 + 0.02], color=RED, lw=2.2, zorder=5)
    ax.text(x, YB + H/2 + 0.09, str(n), ha='center', va='center', fontsize=10, color='white', weight='bold',
            zorder=6, bbox=dict(boxstyle='circle,pad=0.25', fc=RED, ec='none'))

def frame(ax, title, sub):
    ax.set_xlim(-0.32, 1.04); ax.set_ylim(-0.42, 1.50); ax.axis('off')
    ax.text(-0.32, 1.46, title, fontsize=12.5, color=INK, weight='bold', va='top')
    ax.text(-0.32, 1.33, sub, fontsize=9.8, color=MUTED, va='top')

fig, axs = plt.subplots(2, 2, figsize=(16, 8.6))

# ---- concept --------------------------------------------------------------
ax = axs[0, 0]
frame(ax, 'What a misassembly is',
      'Two pieces glued together that are not neighbours in the real genome\n'
      '(or are neighbours, but placed more than 1 kb too far apart).')
W = [(0, 4, 0.0, 1.0)]; f = mapper(W)
track(ax, YT, W, 'real genome'); track(ax, YB, W, 'an assembly')
cols = [GREY, BLUE, ORANGE, GREEN]
for i, c in enumerate(cols):
    block(ax, f, YT, i, i + 1, c); ax.text(f(i + 0.5), YT, str(i + 1), ha='center', va='center', color='white', weight='bold', zorder=4)
order = [0, 1, 3, 2]
for pos, i in enumerate(order):
    block(ax, f, YB, pos, pos + 1, cols[i]); ax.text(f(pos + 0.5), YB, str(i + 1), ha='center', va='center', color='white', weight='bold', zorder=4)
    ribbon(ax, f, f, (i, i + 1), (pos, pos + 1), cols[i])
for x in (2, 3):
    ax.plot([f(x)] * 2, [YB - H/2 - 0.02, YB + H/2 + 0.02], color=RED, lw=2.2, zorder=5)
ax.text(f(2.5), YB - H/2 - 0.12, 'red lines: joins where 2→4 and 4→3 are glued together,\nbut in the real genome 2 is followed by 3.  2 misassemblies.',
        ha='center', va='top', fontsize=9.5, color=MUTED)

# ---- #1, #6 : inherited from SPAdes ---------------------------------------
ax = axs[0, 1]
frame(ax, '#1, #6 — SPAdes\' own errors, carried through',
      'Each of these two SPAdes contigs is already broken inside: its halves land in the\n'
      'wrong order on the real chromosome. SPAdes alone has exactly these 2.')
Wt = [(1_883_000, 1_899_500, 0.0, 1.0)]; ft = mapper(Wt)
Wb = [(0, 9847, 0.0, 0.597), (0, 4527, 0.70, 0.974)]
fb99 = mapper([Wb[0]]); fb155 = mapper([Wb[1]])
track(ax, YT, Wt, 'real chromosome', '1.883 – 1.900 Mb')
for lo, hi, x0, x1 in Wb:
    ax.add_patch(Rectangle((x0, YB - H/2), x1 - x0, H, facecolor='#eef0f4', edgecolor='none', zorder=1))
ax.text(-0.02, YB, 'SPAdes contigs', ha='right', va='center', fontsize=10.5, color=INK)
ax.text(0.30, YB - H/2 - 0.08, 'NODE_99 (9.8 kb)', ha='center', va='top', fontsize=9, color=MUTED)
ax.text(0.837, YB - H/2 - 0.08, 'NODE_155 (4.5 kb)', ha='center', va='top', fontsize=9, color=MUTED)
for (t, b, c, fb) in [((1_883_990, 1_891_393), (1, 7404), GREY, fb99),
                      ((1_896_389, 1_898_831), (7405, 9847), BLUE, fb99),
                      ((1_895_160, 1_896_041), (1, 882), ORANGE, fb155),
                      ((1_891_490, 1_895_134), (883, 4527), GREEN, fb155)]:
    block(ax, ft, YT, *t, c); block(ax, fb, YB, *b, c); ribbon(ax, ft, fb, t, b, c)
mark(ax, fb99(7404.5), 6); mark(ax, fb155(882.5), 1)

# ---- #2, #3 : a spurious extra copy (old version; removed by the copy-count fix) ---
DARK = '#3d4552'
ax = axs[1, 0]
frame(ax, '#2, #3 — the guide\'s one real mistake (now fixed)',
      'The old version copied a 0.4 kb piece (dark) into this spot because the guide has a partial match\n'
      'here. The real genome has it only once, 1.4 Mb away. New rule: a copy must cover 90% of the piece.')
Wt = [(534_200, 539_400, 0.0, 0.33), (1_954_500, 1_964_500, 0.36, 1.0)]; ft = mapper(Wt)
Wb = [(64_000, 74_000, 0.36, 1.0)]; fb = mapper(Wb)
track(ax, YT, Wt, 'real chromosome', 'its real home, 0.53 Mb  //  1.955 – 1.965 Mb')
track(ax, YB, Wb, 'old scaffold', '64 – 74 kb')
for t, bb, c in [((1_955_000, 1_956_301), (64_872, 66_173), GREY),
                 ((1_956_835, 1_959_769), (66_721, 69_606), ORANGE),
                 ((1_960_236, 1_961_674), (70_087, 71_501), GREEN),
                 ((1_962_086, 1_964_149), (71_937, 74_000), GREY)]:
    block(ax, ft, YT, *t, c); block(ax, fb, YB, *bb, c); ribbon(ax, ft, fb, t, bb, c)
for t, c in [((534_476, 535_914), GREEN), ((536_167, 539_101), ORANGE)]:
    ax.add_patch(Rectangle((ft(t[0]), YT - H/2), ft(t[1]) - ft(t[0]), H, facecolor=c, alpha=0.3,
                           edgecolor='white', lw=0.8, zorder=3))
block(ax, ft, YT, 535_837, 536_244, DARK); block(ax, fb, YB, 69_751, 70_087, DARK)
ribbon(ax, ft, fb, (535_837, 536_244), (69_751, 70_087), DARK)
for lo, hi in [(66_174, 66_707), (69_642, 69_751), (71_525, 71_936)]:
    ngap(ax, fb, lo, hi)
mark(ax, fb(66_440), 2); mark(ax, fb(71_730), 3)

# ---- #4, #5 : oversized N gaps --------------------------------------------
ax = axs[1, 1]
frame(ax, '#4, #5 — right order, gaps too long',
      'Order is correct, but the N-gaps copied from the guide are 12.8 kb and 54.7 kb\n'
      'where the pieces actually touch. Caused by the N-gap line I added.')
s = 1.0 / 197_000
Wb = [(2_326_000, 2_523_000, 0.0, 1.0)]; fb = mapper(Wb)
off = fb(2_331_858)
Wt = [(1_375_000, 1_505_000, off - (1_380_413 - 1_375_000) * s, off + (1_505_000 - 1_380_413) * s)]; ft = mapper(Wt)
track(ax, YT, Wt, 'real chromosome', '1.38 – 1.50 Mb')
track(ax, YB, Wb, 'our scaffold', '2.33 – 2.52 Mb')
for t, b, c in [((1_380_413, 1_416_410), (2_331_858, 2_368_053), GREY),
                ((1_416_412, 1_473_763), (2_380_885, 2_438_236), BLUE),
                ((1_473_761, 1_498_740), (2_492_935, 2_517_914), GREEN)]:
    block(ax, ft, YT, *t, c); block(ax, fb, YB, *b, c); ribbon(ax, ft, fb, t, b, c)
ngap(ax, fb, 2_368_053, 2_380_885, '12.8 kb of N'); ngap(ax, fb, 2_438_236, 2_492_935, '54.7 kb of N')
mark(ax, fb(2_374_469), 4); mark(ax, fb(2_465_585), 5)

plt.tight_layout(h_pad=2.2, w_pad=3)
plt.savefig('viz/ancestral/misassemblies.png', dpi=170, facecolor='white')
print('wrote viz/ancestral/misassemblies.png')
