# BAM file to BAM file with the CPU writer

The million-record rewrite took **202.22 ms on CPU** and **289.37 ms through the GPU**. For a stable GC filter, the GPU path took **130.97 ms** versus **135.01 ms** on CPU. The GPU won all five paired 16-worker filter trials, but the ranges overlapped (117.08–134.09 ms GPU and 125.92–145.00 ms CPU). Treat that difference as small.

## End-to-end measurements

Median milliseconds on an i7-13700K and RTX 4070, Mojo 1.3.0. Each cell gives CPU / GPU. Worker count applies separately to the reader and writer, so 16 means both stages were configured with 16 workers. The speedup column divides the fastest CPU median by the fastest GPU median in the sweep.

| Input and task | Output rows | Output bytes | 1 worker | 4 workers | 8 workers | 16 workers | Speedup |
|---|---:|---:|---:|---:|---:|---:|---:|
| HG rewrite | 1,000,000 | 108,901,884 | 2332.91 / 2361.55 | 650.43 / 775.67 | 306.95 / 386.65 | 202.22 / 289.37 | 0.70× |
| HG GC ≥ 50% | 284,680 | 32,966,205 | 930.86 / 899.28 | 220.24 / 311.04 | 149.75 / 168.57 | 135.01 / 130.97 | 1.03× |
| Synthetic rewrite | 100,000 | 5,409,937 | 135.63 / 142.73 | 40.36 / 49.32 | 18.48 / 27.06 | 23.94 / 27.44 | 0.68× |
| Synthetic GC ≥ 50% | 53,359 | 2,898,997 | 84.86 / 80.35 | 23.29 / 29.42 | 18.56 / 17.92 | 19.89 / 15.90 | 1.17× |

The [benchmark](bam_rewrite.mojo) starts before opening the input and stops after closing the BAM writer, including the final BGZF member. Both paths use CPU BGZF decoding, record framing, checked raw writing, level 6 CPU compression and local file output. The timer includes per-pass buffers and transfers. Context creation, warmup, output comparison and indexing are excluded. The filesystem cache is warm and there is no explicit fsync. Each configuration has one warmup and five timed pairs with alternating execution order. See [raw trials](results/rewrite/).

- **Rewrite** uses AlignmentBatch on CPU. The GPU path streams reusable DeviceBamBatch buffers directly to `writer.write_raw(batch, ctx)`. It includes the cost of uploading and downloading all records without any filtering.
- **Filter** keeps nonempty sequences with at least half the stored bases equal to G or C. The CPU iterates sequences on one consumer. The GPU counts native four-bit bases, computes stable row IDs, reads back the selected count, gathers records and sends the selected batch to the same writer. All selection logic lives in the benchmark.
- This measurement used the earlier synchronous download path. The current runner uses [automatic asynchronous downloads](async.md). Retaining device data for further processing can avoid intermediate transfers. A straight rewrite benefits from keeping the input on CPU.

Every timed pair produced identical compressed files. An [independent verifier](verify_rewrite.py) reads gzip streams, parses BAM lengths and packed bases, and checks every output body and its order against the original input. The [GPU writer tests](../../../tests/gpu/test_bam_writer.mojo) also check empty batches, invalid input, long CIGARs and BAI/CSI equality with rebuilt indexes after flushes.

## Reproduce

From the repository root in the project environment, set DATA to the folder containing synthetic.bam. The optional argument supplies the HG input. The runner retains the final output files and CSVs in OUT (default .pixi/alignment-gpu/rewrite). The second command reports the saved samples.

```bash
bash benchmark/alignments/gpu/run_rewrite.sh path/to/hg.bam
python benchmark/alignments/gpu/report_rewrite.py
```
