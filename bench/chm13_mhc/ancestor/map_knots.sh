#!/bin/bash
# Map the human knot pieces (pieces.tsv) and the whole human MHC to each ape chromosome.
# CPU-heavy: run on cm001.  Usage: bash bench/chm13_mhc/ancestor/map_knots.sh
# Output: bench/chm13_mhc/out/ancestor/{human_pieces.fa, vs_<ape>.paf}
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)                      # bench/chm13_mhc
OUT=$ROOT/out/ancestor; mkdir -p "$OUT"
B=~/miniconda3/envs/cs466/bin

# 1. human pieces (pieces.tsv is 0-based half-open; seqkit -r is 1-based inclusive)
: > "$OUT/human_pieces.fa"
grep -v '^#' "$HERE/pieces.tsv" | while read -r knot piece s e _; do
  $B/seqkit subseq --chr chr6 -r $((s + 1)):$e "$ROOT/ref/chm13_chr6.fa" \
    | sed "1s/.*/>${knot}_${piece} chr6:$((s + 1))-$e/" >> "$OUT/human_pieces.fa"
done
# whole MHC, to check that each ape chromosome really holds the MHC
cat "$ROOT/ref/mhc.fa" "$OUT/human_pieces.fa" > "$OUT/queries.fa"

# 2. map to every ape chromosome (asm20, keep secondary hits down to 10% of the best score)
for d in "$ROOT"/ref/apes/*/; do
  ape=$(basename "$d")
  [ -s "$d/chr.fa.gz" ] || continue
  ( $B/minimap2 -t 16 -x asm20 -c --cs -N 50 -p 0.1 --secondary=yes "$d/chr.fa.gz" "$OUT/queries.fa" \
      > "$OUT/vs_$ape.paf" 2> "$OUT/vs_$ape.log" && echo "mapped $ape" ) &
done
wait
