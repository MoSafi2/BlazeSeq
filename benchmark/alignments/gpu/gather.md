# Gathering native BAM records

Use [DeviceBamGather](../../../blazeseq/bam/gather.mojo) when input and downstream consumers are already on the GPU. The CPU was faster for all three workloads when starting from a BAM file and returning the selected records to host memory. Even the quarter selection uploads the entire input.

## Five-trial medians

Each timing shows CPU / GPU milliseconds on an i7-13700K and RTX 4070 with Mojo 1.3.0. Speedup is CPU time divided by GPU time. The file ratio uses the fastest median for each path across the worker sweep.

| Input and selection | Resident | Speedup | File 1 worker | File 4 | File 8 | File 16 | File speedup |
|---|---:|---:|---:|---:|---:|---:|---:|
| HG all | 28.41 / 2.92 | 9.74× | 290.80 / 308.84 | 88.72 / 103.70 | 43.15 / 60.25 | 36.97 / 57.22 | 0.65× |
| HG every fourth | 22.36 / 1.36 | 16.46× | 273.34 / 307.33 | 91.06 / 102.38 | 44.91 / 58.80 | 23.07 / 54.74 | 0.42× |
| HG reverse | 42.37 / 2.92 | 14.53× | 292.49 / 309.23 | 89.20 / 104.04 | 45.55 / 61.32 | 39.02 / 57.02 | 0.68× |
| Synthetic all | 2.85 / 0.39 | 7.33× | 13.62 / 16.31 | 5.56 / 7.48 | 3.97 / 6.38 | 4.85 / 7.27 | 0.62× |
| Synthetic every fourth | 1.79 / 0.10 | 18.42× | 11.65 / 15.29 | 5.46 / 7.13 | 2.91 / 5.82 | 2.92 / 6.71 | 0.50× |
| Synthetic reverse | 4.20 / 0.39 | 10.66× | 13.57 / 15.70 | 5.31 / 7.43 | 4.08 / 6.54 | 5.20 / 7.26 | 0.62× |

Selections restart at each batch boundary. HG contains 1,000,000 rows in 23 batches with 363,300,486 encoded bytes. The sparse output contains 250,010 rows and 90,828,380 bytes. Synthetic contains 100,000 rows in three batches with 39,688,890 bytes. Its sparse output contains 25,001 rows and 9,922,619 bytes. Reverse changes only the order within each batch.

## Measurement boundaries

The [harness](bam_gather.mojo) prepares IDs, matching output capacities, GPU scratch and the device context before timing. One warmup precedes five measured trials per configuration. CPU and GPU order alternates. After each pass the harness validates framing and compares every output record in order to the source selected by the corresponding ID. [Raw samples](results/gather/) include output counts, byte lengths and elapsed nanoseconds.

- **Resident** starts with the same native batches in pinned host memory and device memory. The CPU uses bulk span copies for all rows, or constructs a checked BamBatchView and copies each encoded_record for the other selections. The GPU checks the selected length words, computes offsets and copies each row with 32 threads. Timing includes kernel launches, returning one Int64 size per batch and synchronization. Download for verification is excluded.
- **File to host** includes opening a warm-cache BAM, CPU BGZF decoding, record framing and producing the complete native bytes and offsets in pinned host buffers. The GPU uses the bounded device reader, gathers on device and downloads the entire result. The CPU benchmark uses the existing AlignmentBatch bulk copy implementation for all rows and directly copies selected records from reader windows for sparse and reverse output. Reverse fills the known destination from the end. Worker counts control BGZF decoding. A single CPU consumer copies records.
- There was no general CPU gather API, so the CPU loops are benchmark code using existing storage and accessors. Neither timer includes choosing IDs, creating a compressed output file or validating deferred fields. The harness retains both datasets' representations one input at a time for verification. The library only needs the active source, selection, destination and reusable scratch.

## Reproduce

Run from the repository root in the project environment. DATA selects the directory containing synthetic.bam. The optional argument supplies the HG input.

```bash
bash benchmark/alignments/gpu/run_gather.sh path/to/hg.bam
python benchmark/alignments/gpu/report_gather.py
```

The runner summarizes new measurements in OUT (default .pixi/alignment-gpu/gather-run). The second command summarizes the saved CSVs.
