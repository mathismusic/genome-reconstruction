# Genome assembly from cousins

My CS 466 (Fall 2026) final project. Short-read assemblers get stuck at repeats: the assembly graph branches, and the reads can't say which way to go. So I ask a related genome (the *guide*: chimp for human, say) which way it went. The guide only votes. Every base in the output still comes from the reads.

On held-out human windows with a chimp guide, NGA50 more than doubles (423 → 1,120 kbp on chr11) for one extra misassembly. On fly it doesn't help.

## Run it

```
python scripts/graph_resolve.py <graph.gfa> <contigs.paths> <guide.fa> <out-prefix>
```

The first two arguments come from a SPAdes run (`assembly_graph_with_scaffolds.gfa` and `contigs.paths`, with `contigs.fasta` next to it). Needs `mappy` and GraphAligner (point `GRAPHALIGNER` at it). Tests: `pytest tests/`.

## Where things are

- `scripts/graph_resolve.py`: the method.
- `bench/`: one folder per test genome. `bench/final/` makes the tables and figures.
- `results/`: `summary.tsv`, tables and figures. See `results/README.md`.
