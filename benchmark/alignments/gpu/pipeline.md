# GPU coverage and pileup with optional GPU framing

The [example](../../../examples/bam_gpu_pileup/README.md) runs coverage
with one thread per alignment and pileup with 32. Both benchmark columns
use GPU aggregation. The switch controls how batches reach those kernels.

- **Off** uses the default CPU framing and uploads records and offsets.
- **On before** uses the earlier GPU framer with buffered BGZF decoding
  and uploads of 1 MiB chunks.
- **On now** uses the same GPU framer with [direct inflation](../../../blazeseq/io/_bgzf_window.mojo)
  into pinned windows. The caller schedules up to two complete BGZF members
  per job using the existing worker pool. Each worker writes a disjoint
  output range. The [adapter](../../../blazeseq/bam/device_reader.mojo)
  enqueues copies as the verified prefix grows by at least 1 MiB.
  It uploads the remaining bytes before launching framing.
- **Off / on** divides the two current medians at equal worker counts.
  Compare the two on columns to isolate the pipeline change across runs.

BGZF remains on the CPU. The direct path requires seekable file input,
libdeflate and enough room for a large window. Header read-ahead is
preserved through the current member. The reader stops the feeder and
resumes at the next compressed offset. It checks gzip integrity, member
consumption and output length. An earlier failed job prevents publication
of all later results. The reader waits for all borrowed ranges before
leaving the window. Zlib, streams and small windows retain buffered input.

## File-to-array timings

Median milliseconds on an i7-13700K and RTX 4070, Mojo 1.3. Five timed
runs per setting after one warmup, alternating framing order. Each run
opens the cached BAM, reads the header, decompresses, uploads, frames,
aggregates, downloads the arrays and completes the coverage prefix sum
when applicable. Device context creation, reference lookup and TSV
printing are outside timing. Pinned budget is 32 MiB with a 65,536-record
limit. Every result array is compared with serial CPU aggregation.

The synthetic region spans the whole reference interval from 1 to 1,000,150.
Both real files use chr1 positions 1 through 1,000,000 to bound the output.
All records are streamed, including those outside the interval. These real
file timings therefore include work on substantially fewer contributing
records than a whole-genome pileup would require.

### One million synthetic 150 bp reads

| Workers | Coverage off | On before | On now | Off / on | Pileup off | On before | On now | Off / on |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 137.55 | 136.47 | 117.49 | 1.17× | 139.95 | 138.23 | 120.49 | 1.16× |
| 2 | 107.99 | 107.08 | 114.51 | 0.94× | 108.73 | 110.01 | 122.36 | 0.89× |
| 4 | 40.96 | 40.18 | 45.74 | 0.90× | 47.07 | 44.84 | 50.11 | 0.94× |
| 8 | 35.65 | 37.08 | 28.85 | 1.24× | 38.38 | 38.37 | 34.37 | 1.12× |
| 16 | 40.67 | 41.36 | 27.59 | 1.47× | 60.03 | 58.35 | 33.94 | 1.77× |
| 24 | 50.04 | 48.31 | 29.83 | 1.68× | 68.38 | 68.37 | 34.07 | 2.01× |

### Ten million ATAC records

| Workers | Coverage off | On before | On now | Off / on | Pileup off | On before | On now | Off / on |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1194.75 | 1172.25 | 1084.93 | 1.10× | 1209.47 | 1195.64 | 1106.73 | 1.09× |
| 2 | 997.04 | 997.20 | 1049.22 | 0.95× | 1025.40 | 1015.96 | 1074.81 | 0.95× |
| 4 | 338.96 | 340.90 | 380.94 | 0.89× | 344.65 | 350.76 | 380.34 | 0.91× |
| 8 | 208.84 | 180.40 | 184.71 | 1.13× | 211.76 | 189.19 | 193.24 | 1.10× |
| 16 | 208.45 | 183.09 | 141.55 | 1.47× | 211.81 | 185.94 | 149.73 | 1.41× |
| 24 | 287.50 | 218.17 | 156.39 | 1.84× | 297.40 | 237.46 | 157.21 | 1.89× |

### 26,297 PacBio HiFi records

| Workers | Coverage off | On before | On now | Off / on | Pileup off | On before | On now | Off / on |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 652.29 | 653.99 | 639.84 | 1.02× | 655.36 | 657.90 | 641.36 | 1.02× |
| 2 | 602.09 | 602.60 | 615.87 | 0.98× | 604.48 | 602.43 | 625.74 | 0.97× |
| 4 | 207.36 | 206.52 | 217.33 | 0.95× | 209.20 | 208.10 | 221.39 | 0.94× |
| 8 | 97.32 | 97.74 | 105.79 | 0.92× | 99.50 | 102.66 | 110.94 | 0.90× |
| 16 | 59.66 | 62.17 | 64.15 | 0.93× | 61.27 | 66.61 | 67.73 | 0.90× |
| 24 | 62.03 | 63.72 | 59.79 | 1.04× | 62.49 | 66.82 | 67.10 | 0.93× |

## Interpretation

At 16 workers the ATAC pipeline change reduced GPU-framed coverage time
by 22.7% and pileup time by 19.5%. The fastest GPU-framed ATAC pileup
took 149.73 ms versus 211.76 ms for the best CPU framing result, a 1.41×
throughput gain. The 1.89× result at 24 workers includes a slowdown in
the CPU-framed path. At two and four workers the new path regressed on
all three datasets. HiFi pileup favored CPU framing at its best setting.
The example keeps GPU framing opt-in.

The input producer changes along with the framing switch. The off / on
ratios measure the effect of the public option across the whole workflow.
They cannot isolate kernel speed. Before and after used separate binaries
and separate sweeps. The raw files include both CPU-framed controls.
A background compilation overlapped part of the one- and two-worker
measurements. The missing EOF marker reporting fix was applied after
building the timed binary and tested separately.

## Reproduce

Use the [synthetic generation instructions](../../../examples/bam_gpu_pileup/README.md#reproduce)
for the million-record input. Supply paths to equivalent short and long
BAMs with chr1 for the other two cases. The benchmark streams the entire
file and does not need an index.

```bash
b=benchmark/alignments/gpu
out=$(mktemp -d)
mojo build -I . --Werror "$b/bam_pipeline.mojo" -o "$out/bench"
"$out/bench" "$SYNTHETIC" ref 1 1000150 5 > "$out/after-synthetic.csv"
"$out/bench" "$ATAC" chr1 1 1000000 5 > "$out/after-atac.csv"
"$out/bench" "$HIFI" chr1 1 1000000 5 > "$out/after-hifi.csv"
python "$b/report_pipeline.py"
```

The [report script](report_pipeline.py) reads the [recorded CSVs](results/pipeline/)
by default. Pass a directory containing both before and after runs to
regenerate the tables with another set of measurements.
