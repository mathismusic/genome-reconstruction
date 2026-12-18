"""Clean closeness proxies for guide vs target: gap-compressed divergence (so
large deletions do not masquerade as sequence divergence) and union coverage of
the target (so repeats are not double-counted)."""
import subprocess, sys, glob, os

def proxy(guide, target, tlen):
    paf = subprocess.run(['minimap2', '-x', 'asm20', '-c', '-t', '8', guide, target],
                         capture_output=True, text=True).stdout
    iv, wsum, wlen = [], 0.0, 0
    for line in paf.splitlines():
        f = line.split('\t')
        if len(f) < 12 or int(f[10]) < 1000: continue
        de = next((float(x[5:]) for x in f[12:] if x.startswith('de:f:')), None)
        if de is None: continue
        bl = int(f[10]); wsum += de * bl; wlen += bl
        iv.append((int(f[2]), int(f[3])))
    if not wlen: return 0.0, 0.0
    iv.sort(); merged = []
    for a, b in iv:
        if merged and a <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], b)
        else: merged.append([a, b])
    return sum(b - a for a, b in merged) / tlen, 1.0 - wsum / wlen

if sys.argv[1] == 'syn':
    c, i = proxy('ref/syn1.0.fa', 'ref/syn3A.fa', 543379)
    print(f'syn1.0\t{c:.4f}\t{i:.4f}')
else:
    print('genome\tcoverage\tidentity')
    for g in sorted(glob.glob('bench/jkd6159/ancestors/split/*.fa')):
        c, i = proxy(g, 'bench/jkd6159/ref/chromosome.fa', 2818670)
        print(f'{os.path.basename(g)[:-3]}\t{c:.4f}\t{i:.4f}', flush=True)
