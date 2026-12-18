# Final results

`summary.tsv` has one row per test case × guide genome × method. It is made by `bench/final/final_table.py`: first
`quast`, then `collect`, run from the repo root.

## Cases

| case | truth | reads | guides | split |
|---|---|---|---|---|
| syn3b | JCVI-syn3A genome (~543 kb, circular) | real Illumina, 50x | JCVI-syn1.0 | dev |
| jkd6159 | *S. aureus* JKD6159 chromosome (2.8 Mb, circular) | real Illumina, 50x | *S. aureus* AP024738 | dev |
| human_chr6 | CHM13 chr6:96–101 Mb | simulated 40x 2×150 | rat, orangutan, chimp, true genome | dev |
| human_chr2 | CHM13 chr2:32.9–37.9 Mb (random draw) | simulated, same | same | held-out |
| human_chr11 | CHM13 chr11 5 Mb window (random draw) | simulated, same | same | held-out |
| fly1 | *D. melanogaster* 2L 5 Mb window (random draw) | simulated, same | *D. simulans*, *D. yakuba*, true genome | dev |
| fly2 | *D. melanogaster* second 5 Mb window (random draw) | simulated, same | same | held-out |

- **dev:** v8 was chosen using this case.
- **held-out:** the case was never used to choose v8 (pre-registration in `claude_log/2026-12-18.html`, block jack-prereg2).
- **true genome:** using the truth itself as the guide, an upper bound.
- JKD6159 is reported as outside the scope of graph-level resolution: at 50x, SPAdes' graph has most unitig ends unconnected.

## Methods

- `spades`: SPAdes contigs alone, no guide.
- `v8`: ours, the final method (`scripts/graph_resolve.py`), resolving the SPAdes assembly graph with the guide.
- `v8_onesided_ablation`: ablation, not our method. v8 plus one-sided joins (`bench/graph_method/graph_resolve_v9_onesided.py`, called v9 during development). The rule was chosen after seeing all cases' results, held-out ones included, so its held-out rows are not a held-out test.
- `graphaligner`: the guide aligned to the SPAdes graph with GraphAligner; joins are read off its paths (`scripts/gaf_joins.py`).
- `ragtag_default`, `ragtag_sensitive`: RagTag scaffolding of the SPAdes contigs along the guide. The sensitive setting uses minimap2 asm20 and `-f 200`. RagTag fills gaps with N.
- `spades_guide`: SPAdes given the guide region the contigs map to as `--untrusted-contigs`.

## Status

- `ok`: the assembly exists and was scored.
- `timeout`: the run did not finish. Three cases: SPAdes given the chimp guide on the human windows, where the chosen guide region is 60–185 Mb and SPAdes was still aligning it after 4–10 h; and GraphAligner with rat on chr11.
- `not run`: never run.

## Columns

- **QUAST** (against the truth, default settings: contigs ≥ 500 bp):
  - `contigs`, `total_length`;
  - `NGA50`: the length of the aligned block at which half the truth is covered, after breaking at misassemblies;
  - `misassemblies`: joins of sequence ≥ 1 kb apart, or on different strands or sequences, in the truth;
  - `local_misassemblies`: 200 bp – 1 kb;
  - `genome_fraction`, `duplication_ratio`, `N_per_100kbp`.
- **Joins:**
  - `joins`: how many joins the method made;
  - `joins_right_partner` / `joins_wrong_partner`: whether the two contigs joined are true neighbours in the truth;
  - `fill_ok` / `fill_local` / `fill_relocation` / `fill_broken`: for right-partner joins, whether the filled sequence between them matches the truth. The thresholds are QUAST's: an error under 200 bp is ok, 200–999 bp local, 1 kb or more relocation, and broken if the stretch does not align in place;
  - `join_scorer`: `score_graph_joins_v2` (`bench/graph_method/score_graph_joins_v2.py`) for v8 and GraphAligner; `score_joins` (`bench/human_rat/score_joins.py`, order along the truth, RagTag's AGP) for RagTag. RagTag has no fill columns because it fills gaps with N.
