# HG00096 chr11 reader comparison

At `412ab202`, all five BlazeSeq read paths agreed with HTSlib and
noodles on **6,412,020 ordered records and 65,112,179 auxiliary fields**.
All streams ended cleanly. The 86 reference names and lengths matched
in order. The [comparison rules](README.md#correctness) cover logical
record fields, including sequence, qualities, mate fields, CIGAR and
typed tags. They exclude physical encoding and other header metadata.

The [original BAM](../README.md#inputs-and-checks) was 692,760,649 bytes.
Its SHA-256 was
`718f74b48fd739c9305bbf6c3d4b29ef3c9d62fcb1c16eaae61dbfd0c5db60d5`.
The inflated stream matched the previously published SHA-256 and length
of 2,326,684,145 bytes. These results describe one short-read dataset
with 100 bases and about 10.15 tags per record.

## Whole-file measurements

Linux x86-64, Intel Core i7-13700K, CPU 8, one worker, warm files,
Mojo 1.3.0, HTSlib 1.25, GCC 15.2, Rust 1.95, noodles-bam 0.101.0,
noodles-sam 0.96.0 and noodles-bgzf 0.55.0. BlazeSeq and HTSlib loaded
Pixi libdeflate 1.27. Rust used libdeflater 1.27.1. Timed runs exclude
field comparison. [Trial data](chr11.csv) includes process startup and
teardown. Medians use three measured trials after one warm-up, shuffled
with seed 67. The CPU was pinned but not reserved exclusively.

| Reader | Scan (s) | Full decode (s) | Full minus scan (s) | Peak RSS, full (MiB) |
|---|---:|---:|---:|---:|
| BlazeSeq | 2.625 | 4.832 | 2.207 | 11.8 |
| HTSlib | 1.889 | 2.762 | 0.873 | 5.0 |
| noodles | 1.833 | 3.224 | 1.391 | 3.1 |

The full-decode gap with HTSlib was 2.070 s. About 0.736 s was
already present in the scan, and the difference between the two decode
increments was 1.334 s. The corresponding gaps with noodles were 1.607 s,
0.792 s and 0.816 s. These workloads include different validation and
ownership contracts. See the [API comparison](README.md#performance).

To repeat the comparison after setup and build, substitute the local
path for `$bam`. The loader path selects the same shared libdeflate
for the two dynamically linked readers on this Linux host.

```bash
pixi run alignment-diff --suite records "$bam"
LD_LIBRARY_PATH="$PWD/.pixi/envs/default/lib" pixi run alignment-bench "$bam" --workload scan full --cpus 8 --warmups 1 --trials 3
pixi run alignment-profile "$bam" --cpu 8 --trials 5
```

## Where BlazeSeq spends time

Five timed trials per workload, one warm-up, same CPU and input with
BGZF removed. Each field row includes the checked read. The differences
are independent measurements against that baseline.

| Workload | Median seconds | Difference from checked | Median absolute deviation |
|---|---:|---:|---:|
| Framing only | 0.188 | −0.778 | 0.001 |
| Checked view | 0.966 | — | 0.004 |
| Reuse encoded owner | 1.035 | +0.069 | 0.004 |
| Decode CIGAR | 0.991 | +0.025 | 0.002 |
| Decode qualities | 1.208 | +0.242 | 0.010 |
| Decode bases | 1.338 | +0.372 | 0.006 |
| Walk tags | 1.492 | +0.526 | 0.005 |
| Walk and store typed tags | 2.566 | +1.600 | 0.003 |
| Reuse decoded owner | 3.146 | +2.179 | 0.019 |

The tag-only increment is about 73% of the full decode increment.
[DecodedAlignment.replace](../../../blazeseq/alignment/decoded.mojo#L142)
walks the tags again after validation. The [iterator](../../../blazeseq/alignment/tags.mojo#L496)
rescans NUL-terminated strings. The [store](../../../blazeseq/alignment/decoded_tags.mojo#L78)
copies each key, type and text payload into an arena and appends a typed
entry. The step from walking to storing cost 1.074 s here. This measures
work within BlazeSeq. It cannot assign the same cost to the gap with a peer.

A separate CPU profile sampled the optimized Mojo driver with line tables,
using a 1 ms ITIMER_PROF interval over three runs per mode. Hardware
counters were unavailable. Of 7,859 scan samples, 5,013 (63.8%) landed
in libdeflate and 870 (11.1%) at the tag name and duplicate check
in [tags.mojo](../../../blazeseq/alignment/tags.mojo#L25). For full decode,
5,083 of 14,566 (34.9%) landed in libdeflate and 2,087 (14.3%) at the
tag append call. Optimized code can attribute inlined instructions to
a caller. Sample fractions describe the whole process, not exclusive
function timings or potential speedups.

## Validation controls

On the already verified inflated bytes, temporary diagnostic builds varied
one check at a time. Five shuffled trials after warm-up gave 0.961 s for
the normal checked pass, 0.727 s without tag name and duplicate checks,
0.428 s without auxiliary validation and 0.952 s without quality range
checks. Omitting all auxiliary validation also removes key checks. These
effects overlap and include code generation changes. The quality difference
was small relative to run variation. All variants returned the same record
and body byte counts. Only the unmodified reader was used for parity.

Prioritize reusing validated tag boundaries during full decoding, then
measure a faster tag key check that preserves invalid-name and duplicate
rejection. For bases and qualities, test bulk destination writes against
the [per-byte append loop](../../../blazeseq/alignment/fields.mojo#L50).
Recheck parity and benchmark both checked views and decoded owners before
adopting changes. No reader optimizations are included in these results.
