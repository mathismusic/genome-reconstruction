"""Draw the second held-out fly window as pre-registered (claude_log/2026-12-18.html, block jack-prereg2): the
procedure of bench/drosophila/draw_window.py with random.Random(467); a draw that overlaps the first window
(2L 3,059,317-8,059,317, now dev data) is replaced by the next draw from the same RNG.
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
rng = random.Random(467)
while True:
    arm = rng.choice(arms)
    L = len(seqs[arm])
    start = rng.randint(1_000_000, L - 6_000_000)
    end = start + 5_000_000
    if not (arm == '2L' and start < 8_059_317 and end > 3_059_317):
        break
    print(f'draw {arm} {start:,}-{end:,} overlaps the dev window; drawing again')
w = seqs[arm][start:end]
print(f'arm {arm} (length {L:,}); window {start:,}-{end:,} (0-based, half-open); N bases {w.upper().count("N")}')
open('ref/window.fa', 'w').write(f'>dmel_{arm}_{start}_{end}\n{w}\n')
open('ref/oracle.fa', 'w').write(f'>dmel_{arm}\n{seqs[arm]}\n')
