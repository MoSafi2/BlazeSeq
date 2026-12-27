# Portable Mojo BAM framing

The [prototype](bam_framing.mojo) operates entirely in the benchmark tree.
The public adapter defaults to CPU framing and [also supports GPU framing](device-framing.md). Keep both paths
available for evaluation. At eight workers the current adapter won on the
million-record file. At 16 and 24 workers the experimental path won every
paired trial with 32 MiB windows.

## BAM file to synchronized device batches

Median ms on an i7-13700K and RTX 4070, Mojo 1.3.0. Nine trials after
one warmup, rotating the order of the three paths. The filesystem cache
was warm. Speedup divides the public default median by the prototype median.

| Workers | HG public | HG equal pinned budget | HG GPU | Speedup | Synthetic public | Synthetic equal pinned budget | Synthetic GPU | Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 290.39 | 290.28 | 270.86 | 1.07× | 13.47 | 13.69 | 11.15 | 1.21× |
| 2 | 260.22 | 260.48 | 261.84 | 0.99× | 16.88 | 17.03 | 16.64 | 1.01× |
| 4 | 88.99 | 89.88 | 92.24 | 0.96× | 5.74 | 5.69 | 5.96 | 0.96× |
| 8 | 45.07 | 44.13 | 45.91 | 0.98× | 4.27 | 4.39 | 3.86 | 1.11× |
| 16 | 38.39 | 38.45 | 26.77 | 1.43× | 4.95 | 5.09 | 3.43 | 1.44× |
| 24 | 38.30 | 37.67 | 25.54 | 1.50× | 5.61 | 5.98 | 3.74 | 1.50× |

HG has 1,000,000 records and 363,300,486 encoded record bytes. Synthetic
has 100,000 records and 39,688,890 bytes. Neither input triggered recovery
or a split record. Synthetic's best medians were 4.27 ms public at eight
workers and 3.43 ms GPU at 16 workers.

- **Public** uses `device_batches(ctx)` with its two slots sharing 32 MiB,
  the default 65,536-record limit, and `read_into` reuse.
- **Equal pinned budget** gives that same adapter twice the decoded window
  size in pinned bytes and sets the row cap to window bytes divided by 36.
  The public adapter reserves space for host offsets within that budget.
- **GPU** uses two pinned windows for bytes and a 24-byte pinned status
  buffer. Offsets are produced on device. The two device windows each
  reserve room for one additional window of carry and worst-case offsets.
  At 32 MiB this is about 156 MiB of device storage plus small scan buffers.
  Allocation is bounded independently of file size.

Timers include opening, header validation, per-pass allocations, BGZF
decompression, framing, transfers and final synchronization. Context setup,
comparison, downstream kernels and result download are excluded. Both
paths use CPU BGZF decompression. The public path uses the normal reader
and its feeder. The experiment reuses the [hybrid producer's](hybrid.mojo)
checked libdeflate jobs, feeding them from the caller directly into pinned
memory. The worker setting includes the caller. These figures compare whole
pipelines and cannot isolate a framing kernel speedup.

## Decoded window sweep on HG

Each public default measurement was repeated alongside each window size.
The 32 MiB entries come from the worker sweep.

| MiB per window | 8 public | 8 equal budget | 8 GPU | 24 public | 24 equal budget | 24 GPU |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 45.10 | 45.09 | 59.05 | 43.04 | 39.79 | 44.94 |
| 8 | 46.76 | 45.41 | 50.29 | 37.65 | 38.46 | 34.42 |
| 16 | 42.85 | 45.08 | 48.00 | 39.82 | 38.08 | 30.84 |
| 32 | 45.07 | 44.13 | 45.91 | 38.30 | 37.67 | 25.54 |
| 64 | 44.90 | 46.39 | 47.05 | 39.09 | 39.71 | 24.41 |

At 24 workers doubling the window from 32 to 64 MiB bought 1.13 ms and
doubled staging memory. A 16 MiB window matched the default pinned byte
budget and still won all nine pairs at 24 workers. None of the five
windows beat the public default median at eight workers.

## Ten-million-record inputs and PacBio at eight workers

The original probe used the reference ID and name terminator. The HG and
synthetic sweeps above used that version. On larger files, a replay of
the original 32 MiB probe found 41 false starts in 17 ATAC windows and
86 in 47 RNA windows. All started two or four bytes before the actual
record end, inside auxiliary fields. A length word assembled from those
bytes could fit inside the window. Even requiring a second plausible
record was insufficient. The verified chain caught every bad split, but
the original ATAC median rose to 1288.75 ms.

The updated probe checks the mate ID and first QNAME byte too. All 127
false candidates had a first name byte of 0 or 255. This is a speculative
filter only. The exact walk still accepts layouts with unusual field values.
The deliberate false-anchor fixture still exercises recovery.

These runs use the updated probe, nine timed trials and the same three
paths. ATAC and RNA are the first ten million records of two local BAMs,
preserving whole BGZF members and recompressing the final partial member.
Their encoded records occupy 2,018,698,787 and 2,574,595,932 bytes. The
HiFi file contains 26,297 PacBio CCS records totaling 550,087,763 bytes.
All record bodies matched in order and all three datasets had zero retries.

| Input | Window MiB | Public ms | Equal budget ms | GPU ms | Speedup | GPU wins vs public |
|---|---:|---:|---:|---:|---:|---:|
| ATAC | 16 | 207.33 | 206.25 | 168.62 | 1.23× | 9/9 |
| ATAC | 32 | 206.89 | 205.34 | 163.87 | 1.26× | 9/9 |
| ATAC | 64 | 206.36 | 207.00 | 163.10 | 1.27× | 9/9 |
| RNA | 16 | 255.52 | 259.94 | 188.90 | 1.35× | 9/9 |
| RNA | 32 | 258.33 | 256.86 | 181.02 | 1.43× | 9/9 |
| RNA | 64 | 256.27 | 258.03 | 171.05 | 1.50× | 9/9 |
| HiFi | 16 | 94.36 | 93.78 | 103.34 | 0.91× | 2/9 |
| HiFi | 32 | 95.85 | 96.68 | 100.18 | 0.96× | 1/9 |
| HiFi | 64 | 98.60 | 98.72 | 100.19 | 0.98× | 3/9 |

HiFi median read length was 13,276 bases, with 10th and 90th percentiles
of 12,001 and 14,771. Median encoded size was 20,638 bytes. An offline
replay found only 1,636 chain starts across 67,158 tiles at 32 MiB,
including the 17 known window starts. Sparse anchors limit parallelism
and large records mean fewer CPU length words to walk per byte. These
are file-to-device measurements, so they do not isolate kernel time.

A separate PacBio Iso-Seq input exceeded the one-window carry limit at
32 MiB. A serial length scan found an 83,403,503-byte body at record
569,348 with only 1,805 stored bases. Encoded byte size matters more
than read length alone when choosing a strategy. No Iso-Seq timing is
reported. Before integrating, benchmark routing by observed bytes per
record and provide a bounded oversized-record path.

## How the GPU discovers records

1. The host validates the header with BamReader, opens the file again for
   direct inflation, and skips the header bytes. This includes redundant
   decoding of the prefix. Inputs must stay unchanged during the run.
2. The [kernels](../../../blazeseq/bam/_framing.mojo) use 256 threads per 8 KiB tile.
   The first start is known. Other tiles probe 512 bytes and use MAX
   `block.min` to choose the first plausible start. A tile with no start
   extends the preceding chain.
3. Each chain walks length words and checks bounds through QUAL. It must
   end exactly at the next anchor. Only the final chain may leave an
   incomplete suffix. A mismatch discards all guesses and runs an exact
   sequential GPU walk from byte zero of that window.
4. MAX `block.prefix_sum` assigns local output ranks. One thread scans
   the small array of block totals, then verified chains emit ordered
   Int64 offsets including the terminal extent. This uses the same block
   scan pattern as [MAX cumsum](https://github.com/modular/modular/blob/main/max/kernels/src/nn/cumsum.mojo).
   No CUB, CUDA FFI or nvCOMP is required.
5. The host receives row count, complete bytes and retry status after
   inflating the next slot. Any unfinished record stays on device and is
   prepended to the next upload. The result uses DeviceBamBatch storage.

## Checks and limitations

Before timing each configuration the prototype downloads every complete
batch, validates its offsets and compares each encoded body in order with
the serial BamReader. Timed runs check row and byte totals. The [tests](test_framing.py)
exercise a false anchor inside a tag, a multi-window header, split length
words and bodies, empty data, invalid lengths and field bounds, truncation,
carry overflow and damaged BGZF. Repository fixtures include a long CIGAR.
Compute Sanitizer memcheck reported zero errors on the synthetic input with
4 MiB windows. AMD gfx942 and gfx1100 cross-compiled. Runtime tests used
NVIDIA only.

Before integration, resolve the single-window carry limit, header double
read, configurable row limits, retained batch ownership and error delivery.
The prototype discards a malformed window instead of delivering valid rows
before an error. It returns counts to the benchmark and reuses both slots
internally. It does not expose a production iterator or an indexing API.

## Reproduce

From the repository root in the project Pixi environment with libdeflate
and a supported accelerator, supply the optional million-record BAM.
The runner sweeps powers of two through the available logical CPU count
including the final count, capped at the reader limit of 64. The extra
window tests use eight workers when available and the last sweep point.

```bash
pixi run alignment-data --records 100000 --rich
pixi run bash benchmark/alignments/gpu/run_framing.sh path/to/hg.bam
python benchmark/alignments/gpu/report_framing.py
```

The runner writes to `.pixi/alignment-gpu/framing-run` by default. The
last command summarizes the [saved CSVs](results/framing/). Pass an output
directory to summarize another run. The executable also accepts
`input.bam trials window_KiB [workers]`. Zero trials runs verification only.
