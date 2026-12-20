# Needleman–Wunsch alignment with GPU batches

This example uses BlazeSeq for FASTQ input and device transfer. The
example application launches the alignment kernel and checks its scores
against a CPU implementation.

Run from the repository root with Mojo 1.3 or newer, MAX 26.8 or newer
and a compatible GPU.

```bash
pixi run mojo run -I . examples/nw_gpu/main.mojo
```

Use `pixi run check-gpu` to cross-compile without running on a GPU.

## What runs

- [main.mojo](main.mojo) generates one million synthetic 40-base reads
  and checks that every CPU and GPU score agrees.
- [execution.mojo](execution.mojo) reads batches of up to 65,536 records,
  uploads the 40-base reference, transfers each batch and retrieves scores.
- [kernels.mojo](kernels.mojo) assigns one GPU block per read. The kernel
  keeps two dynamic programming rows and scores a match as +1, a mismatch
  as −1 and a gap as −1. The reference and query limits are 256 bases.

The printed timings include work beyond the kernel itself. The example
uses synthetic data and does not measure FASTQ file throughput.
