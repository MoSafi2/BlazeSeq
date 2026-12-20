# Check Needleman–Wunsch scores on a GPU

Run from the repository root with Mojo 1.3 or newer, MAX 26.8 or newer
and a compatible GPU.

```bash
pixi run mojo run -I . examples/nw_gpu/main.mojo tests/test_data/fastq_parser/example.fastq
# Expected output: 3 scores verified
```

Supply a regular FASTQ or gzip file with uppercase A, C, G, T and N.
The example opens the same file twice so the CPU can check the GPU
against the original sequences. Use a stable file that both readers can
open independently. Without a path, [main.mojo](main.mojo) generates
one million synthetic 40-base reads in memory.

## Follow one batch

1. [execution.mojo](execution.mojo) calls
   `reader.device_batches[Seq[Encoding.dna2n]](ctx, max_records=65536)`.
   BlazeSeq stages packed bases and exclusive end offsets in pinned
   memory. Identifiers and qualities stay on the host.
2. The application launches [nw_kernel](kernels.mojo) on the same stream.
   Each thread uses `PackedDnaView` to read one sequence, even when two
   reads share a word. The last endpoint excludes padding.
3. The application downloads scores and synchronizes before comparing
   them with CPU scores from `next_view()`. It reuses the score buffers
   and reports the first mismatch by its one-based record number.

The reference is `ACGT` repeated ten times. Each thread keeps one row of
scores for up to 256 reference bases. Query length is independent of that
limit. A match earns +1, a mismatch or gap costs 1, and N matches only N.

Run `pixi run test-gpu` for known scores and boundary cases.
Use `pixi run check-gpu` to cross-compile without running on a GPU.
