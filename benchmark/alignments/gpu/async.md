# Automatic asynchronous BAM transfers

The reader and writer both use two pinned slots by default. The writer
retains a reference to each active source allocation and records an event
after downloading the bytes and offsets. While the current transfer runs,
the CPU waits on the previous event and writes that batch. The last batch
drains at flush or close. Same-stream device reuse is safe immediately.
The application must order any cross-stream reuse.

## End-to-end results

One million input records, RTX 4070, i7-13700K, Mojo 1.3.0, 16 workers each
for BGZF reading and writing, level 6. Median milliseconds over 20 paired
trials after warmup, alternating order.

| Workload | Drain each batch | Automatic | Speedup |
|---|---:|---:|---:|
| Rewrite all records | 314.24 | 285.62 | 1.100× |
| GC ≥ 50%, retain 284,680 rows | 122.58 | 117.57 | 1.043× |

The [benchmark](bam_rewrite.mojo) forces the control to drain each download
before submitting more work. This uses the same event and allocation code,
with no public scheduling switch. Both paths use the asynchronous reader.
The [earlier measurements](staging.md) used a different writer that waited
for the newest transfer before returning. Results across runs vary.

Timing starts before opening the input and includes CPU BGZF decode, BAM
framing, GPU upload, optional GC selection and gathering, download, CPU
validation, compression and final BAM close. The file cache is warm.
Context creation, indexing, explicit fsync and output verification are
excluded. Each pair matched byte for byte. The independent verifier checked
each record against the input. See [samples](results/async/hg.csv).

## Reproduce

From the repository root in the project environment, supply the HG input.

```bash
src=benchmark/alignments/gpu
out=.pixi/alignment-gpu/async
mkdir -p "$out"
mojo build -I . --Werror "$src/bam_rewrite.mojo" -o "$out/run"
"$out/run" path/to/hg.bam "$out/hg" 20 16 staging > "$out/hg.csv"
python "$src/verify_rewrite.py" path/to/hg.bam "$out/hg"
python "$src/report_rewrite.py" "$out"
```
