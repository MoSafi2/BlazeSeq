# Count minimizer positions

Each GPU thread scans one read. In each window of ten canonical 15-mers it selects the rightmost minimum hash. Consecutive windows selecting the same position contribute once. An N resets the window.

Run [main.mojo](main.mojo) from the repository root with a compatible GPU and uppercase ACGTN reads.

```bash
pixi run mojo run -I . examples/minimizers_gpu/main.mojo tests/test_data/fastq_parser/example.fastq
```

The example prints 1, 1 and 1 on separate lines, one per read in input order.
See the [benchmark](../../benchmark/minimizers/README.md) for the optimized implementation.
