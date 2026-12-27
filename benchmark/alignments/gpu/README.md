# SAM and BAM GPU experiments

[Coverage and pileup with GPU framing](pipeline.md) measures end-to-end effects of direct BGZF decompression and overlapping uploads.

[Public BAM device framing](device-framing.md) compares both runtime settings across worker counts.

[Localized BAM recovery](recovery.md) compares repairing failed segments with retrying a whole window.

[Exact BAM framing](exact.md) measures the cost of following length words without speculative record starts.

[BGZF block starts as anchors](anchors.md) tests whether the benefit survives changing the writer layout.

[Portable Mojo BAM framing](framing.md) compares device-side boundary discovery with the current public adapter.

[Coverage and nucleotide pileup](../../../examples/bam_gpu_pileup/README.md) compares resident aggregation, file-to-array times and fresh processes.

[GPU portability and SAM staging](portability.md) covers AMD cross-builds, the Intel toolchain gap and SAM text versus sequence-only transfers.

[Automatic asynchronous BAM transfers](async.md) measures the default reader and writer against a per-batch wait.

[Double-buffered BAM output](staging.md) compares overlapped downloads and CPU writing with synchronous GPU output.

[End-to-end BAM writing](rewrite.md) measures full rewrites and GC filtering through CPU BGZF close.

[Native record gathering](gather.md) compares full, sparse and reversed batches on CPU and GPU.

[Device-native BAM fields](fields.md) compares five workloads on resident batches and from file to host results.

[Bounded asynchronous BAM uploads](upload.md) compares the public device reader against synchronized staging and CPU-only framing.

See the [I/O primitive design](../../../docs/bam-io-primitives.md) for the library boundary. Sorting and workload policies live in these experiments.

[GPU-resident BAM assembly](resident.md) keeps sorted record bytes on device through BGZF compression.

[GPU BGZF compression](encode.md) compares nvCOMP with the current CPU writer for raw BGZF and indexed BAM output.

[GPU coordinate sorting against Parabricks](sort.md) measures fresh processes through indexed BAM output. It includes a CPU sort control with the same comparator.

[BAM to FASTQ](fastq.md) measures full uncompressed output through file close using the hybrid pipeline.

[Hybrid CPU inflation and streamed GPU parsing](hybrid.md) covers direct pinned output, overlapped transfer and bounded BAM framing.

[GPU-native BAM parsing](bam.md) compares direct 8 MiB uploads with BamReader at 1, 4, 8 and 16 workers.

[Direct BAM uploads](direct.md) compare CPU and GPU preparation at matched batch boundaries.

The [GPU decompression experiment](inflate.md) now measures the next stage after compressed BGZF delivery. A million-record GC calculation was 21.88× faster on the GPU once staged, but the complete read-to-result path improved by only 1.02×. The decoded byte stream alone took about as long as that pipeline. Cheap per-record predicates have little room to help here.

These are isolated experiments on a GeForce RTX 4070, Intel Core i7-13700K, Linux, Mojo 1.3.0. The benchmark implementations are separate from the public batch API. Unless otherwise specified, timings are warm-cache medians with one warmup, five measured trials per case (three for transfer), fixed ordering and reused GPU allocations. Small differences around parity are inconclusive. [Raw measurements](results/) include all measured trials.

## 1. Host memory and submission

[transfer.mojo](transfer.mojo) reports completed payload GB/s including host submission and final synchronization. Setup and the verifying round trip are outside timing. The staged path waits for safe reuse and copies from ordinary memory into a single pinned slot each iteration. The last column waits after every payload from an already populated pinned slot.

| Payload | Pageable | Pinned | Stage then upload | Pinned with wait |
|---|---:|---:|---:|---:|
| 4 KiB | 4.48 | 3.01 | 1.03 | 1.01 |
| 64 KiB | 12.99 | 17.02 | 4.70 | 10.12 |
| 1 MiB | 22.53 | 23.36 | 10.22 | 21.99 |
| 8 × 128 KiB | 19.88 | 20.06 | 9.51 | 19.04 |
| 16 MiB | 22.81 | 23.97 | 9.83 | 23.93 |
| 64 MiB | 17.11 | 24.03 | 8.44 | 23.96 |

Prefer filling reusable pinned buffers directly. A contiguous 1 MiB upload nearly saturated this link. If the bytes already live in ordinary memory, test direct pageable submission before adding a host copy. Driver staging and cache behavior can vary.

## 2. File to GPU

[stream.mojo](stream.mojo) reads the entire local BAM into pinned chunks. Zero slots means host read only. One or two slots add H2D with event-controlled reuse on one stream. The device destination is reused in order. Warmup checks every uploaded chunk by copying it back. The two inputs represent different amounts of work.

| Data delivered | Chunk | Host only ms | One slot ms | Two slots ms |
|---|---:|---:|---:|---:|
| Compressed, 108.43 MB | 64 KiB | 6.75 | 24.52 | 14.12 |
| Compressed | 1 MiB | 6.20 | 13.65 | 11.18 |
| Compressed | 16 MiB | 7.47 | 13.16 | 9.83 |
| CPU BGZF decoded, 363.32 MB | 64 KiB | 88.96 | 89.15 | 88.15 |
| CPU BGZF decoded | 1 MiB | 90.93 | 87.31 | 90.27 |
| CPU BGZF decoded | 16 MiB | 90.85 | 99.06 | 89.59 |

The compressed route ends before decompression, validation or record framing. Its timing cannot establish a GPU decode speedup. Four CPU BGZF workers run in the decoded cases. Cached reads give no estimate of cold storage bandwidth.

## 3. Records to CPU-visible results

[pipeline.mojo](pipeline.mojo) times reader opening, parsing, optional staging, execution and return of one UInt32 per row. It checks every result in order against the direct CPU reader outside timing. Writing output files is excluded. CPU processing uses a single consumer with four BAM reader workers or one SAM reader. The GPU uses one thread per record. Two slots allow the host to prepare the next batch during device work on one stream.

| Input and task | Direct CPU ms | Projected GPU ms | Full row GPU ms | Projected overall | Projected compute |
|---|---:|---:|---:|---:|---:|
| Real BAM, filter | 87.07 | 87.59 | 89.04 | 0.99× | 0.52× |
| Real BAM, GC | 90.53 | 88.92 | 87.95 | 1.02× | 21.88× |
| Real BAM, aligned bases | 89.18 | 90.11 | 88.35 | 0.99× | 4.00× |
| Same records in SAM, GC | 257.18 | 232.30 | 238.87 | 1.11× | 18.87× |
| Synthetic BAM, GC | 11.68 | 4.97 | 5.54 | 2.35× | 24.33× |
| Synthetic SAM, GC | 38.41 | 34.64 | 34.85 | 1.11× | 14.80× |
| Long-read BAM, GC | 31.35 | 29.17 | 29.73 | 1.07× | 2.08× |

**Overall** divides the direct CPU wall time by double-buffer GPU wall time. **Compute** divides the single CPU loop time on the same staged layout by synchronized GPU execution time including launch and wait. The latter uses separate serialized profile runs. These are host clocks, not device event durations. Timings from separate or overlapping runs cannot be added to reconstruct wall time.

For real BAM GC, projection reduced uploads from 367.3 MB to 58 MB. Median projected H2D, execution and D2H took 2.72, 1.64 and 0.40 ms respectively. The equivalent staged CPU loop took 35.87 ms. The host can overlap that work with BGZF decoding. The synthetic BAM compresses to only 5.4 MB for 100,000 reads, so its larger speedup does not generalize.

On the first 100,000 real records, changing from 1,024 to 16,384 rows reduced projected GC dispatch and execution from 0.83 to 0.06 ms, while wall time stayed near 11 ms. With one BAM worker and 16,384 rows, GC fell from 34.18 to 29.06 ms. Increasing CPU reader parallelism helped more.

### CSV conventions

- Task 0 selects mapped primary, non-supplementary records with known MAPQ ≥ 30. Task 1 counts C and G in packed BAM. Task 2 sums M, = and X lengths after host CIGAR checking and long-CIGAR resolution. Task 3 counts ASCII C and G in SAM, case insensitive.
- Projected input contains flags and MAPQ (3 bytes), packed bases, logical CIGAR or ASCII sequence. Full input contains encoded record bodies with host-computed offsets. Variable fields include offsets and lengths. There is a 16 MiB slot limit and a 65,536-row limit. A full slot can flush early with unused space in the offset table. Oversized records raise an error.
- cpu uses public row accessors. The suffixes _cpu, _single, _double and _profile select staged CPU, serialized GPU, overlapped GPU and instrumented serialized GPU. Only _cpu and _profile populate kernel_ns. Only _profile separates transfer times. Zeroes elsewhere mean unmeasured or inapplicable.

## Reproduce

From the repository root with a working GPU and the project environment, generate the synthetic pair or reuse an existing pair. The runner writes under .pixi and does not replace the checked-in samples.

```bash
pixi run alignment-data --records 100000 --rich
pixi run bash benchmark/alignments/gpu/run.sh
# Optional local inputs in order, with the SAM exported from the short BAM
samtools view -h short.bam -o short.sam
pixi run bash benchmark/alignments/gpu/run.sh short.bam long.bam short.sam
# Summarize the included results
python benchmark/alignments/gpu/report.py
```

Set OUT to a fresh directory per run. DATA selects the synthetic pair directory and TRIALS controls pipeline and stream repeats. Without a local BAM the stream test uses the synthetic BAM. Local real inputs are excluded from the repository.

| CSV stem | Input | Rows | Batch |
|---|---|---:|---:|
| hg, hg_sam | Short real BAM and SAM export | 1,000,000 | 16,384 |
| large, small, one | Same BAM prefix, four workers except one | 100,000 | 16,384 except small at 1,024 |
| synthetic, synthetic_sam | Rich tags, 150 bases, seed 67 | 100,000 | 16,384 |
| ont | Variable long-read BAM prefix | 10,000 | 512 |

Input SHA-256 values for the recorded runs

- Short BAM and stream source `04dc4b2788b4b3f1861bb54e953912049637cf9db3a9b39f9492f19d69c1b9a6`
- Long BAM `b1a414b94ce5b71bec920f533e8bc5ff0ab82333ff6ee51187dc0ef566b72ba0`
- Synthetic BAM `557fe1d1d84ecf3de10fc51f8c7c28b178b8332c40938946eeeb1f8c6edf1b52`

## Next experiments

1. Compare CPU decoding followed by a pinned upload against GPU decoding with the same downstream consumer and CPU budget.
2. Compare fused GPU reductions with a parallel CPU consumer at matched worker budgets.
3. For long reads compare cooperative threads per read with one thread per row. For SAM isolate delimiter scanning and numeric parsing. Measure a filter through output compression before proposing writer integration.
