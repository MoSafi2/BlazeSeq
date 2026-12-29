# Needleman–Wunsch scores

Each GPU thread aligns one read to ten repeats of `ACGT`. A match scores +1, a mismatch or gap scores −1. The kernel keeps one row of the scoring matrix.

Run [main.mojo](main.mojo) from the repository root with a compatible GPU and uppercase ACGTN reads.

```bash
pixi run mojo run -I . examples/nw_gpu/main.mojo tests/test_data/fastq_parser/example.fastq
```

The example prints -4, -10 and -8 on separate lines, one per read in input order.
See the [benchmark](../../benchmark/nw_gpu/README.md) for the optimized implementation.
