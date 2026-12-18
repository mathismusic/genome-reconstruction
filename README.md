# Genome assembly from cousins

My CS 466 (Fall 2026) final project. Short-read assemblers like SPAdes often get stuck at repeats: the assembly graph branches, and it is indeterminate what the next base is from a list of options. Can a related genome (the cousin) help? We (and many others) find that the answer is a yes! It often helps substantially.

## Run it

```
python scripts/graph_resolve.py <graph.gfa> <contigs.paths> <guide.fa> <out-prefix>
```

The first two arguments come from a SPAdes run (`assembly_graph_with_scaffolds.gfa` and `contigs.paths`, with `contigs.fasta` next to it). Needs `mappy` and GraphAligner (point `GRAPHALIGNER` at it). Tests: `pytest tests/`.
