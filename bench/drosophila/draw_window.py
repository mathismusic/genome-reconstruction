"""Draw the held-out truth window exactly as pre-registered (claude_log/2026-12-18.html, block jack-prereg):
random.Random(466); arm uniform over 2L, 2R, 3L, 3R, X; 5 Mb window start uniform in [1 Mb, arm length - 6 Mb].
Writes ref/window.fa (truth) and ref/oracle.fa (the whole arm)."""
import random
arms = ['2L', '2R', '3L', '3R', 'X']
seqs, name, buf = {}, None, []
for line in open('ref/dmel.fa'):
    if line.startswith('>'):
        if name: seqs[name] = ''.join(buf)
        h = line[1:].split()
        name = h[4] if len(h) == 5 and h[3] == 'chromosome' and h[4] in arms else None  # the arm itself, not unplaced scaffolds
        buf = []
    elif name: buf.append(line.strip())
if name: seqs[name] = ''.join(buf)
assert sorted(seqs) == sorted(arms), sorted(seqs)
rng = random.Random(466)
arm = rng.choice(arms)
L = len(seqs[arm])
start = rng.randint(1_000_000, L - 6_000_000)
end = start + 5_000_000
w = seqs[arm][start:end]
print(f'arm {arm} (length {L:,}); window {start:,}-{end:,} (0-based, half-open); N bases {w.upper().count("N")}')
open('ref/window.fa', 'w').write(f'>dmel_{arm}_{start}_{end}\n{w}\n')
open('ref/oracle.fa', 'w').write(f'>dmel_{arm}\n{seqs[arm]}\n')
