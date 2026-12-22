# Phase 2 · Sequential BAM scan profile

> Historical results with eager validation. See the [current reader contract
> and paired measurements](../deferred-validation.md).

On 6,412,020 chr11 records the median BlazeSeq scan took **2.236 s**.
Of this, the BGZF delivery workload took **1.756 s**. Framing added
**26 ms** and returning checked views added **454 ms**. Removing the
whole auxiliary validation pass in an isolated diagnostic build saved
about **44 of 71 ns/record** beyond framing on inflated chr11 data.
The [validation matrix](../validation-matrix.md) shows which errors
would be missed by relaxing checks.

**Decision.** Preserve checked `next_view()`. The largest measured
difference from the native peer scans is in what happens after framing.
Keep that work separable from the ordered stream in Phase 3. No new
reader mode, allocation policy or scheduling change was made.

## Compressed input

Median milliseconds from process launch through EOF and teardown.
Each column is a separate pass over the same file. [365 timed trials](scan.csv)
include CPU seconds, peak RSS and the order of the measured runs.

| Input | Inflate | Deliver | Frame | Checked | Decoded | Checked − frame |
|---|---:|---:|---:|---:|---:|---:|
| HG00096 chr11 | 1724.4 | 1756.1 | 1781.9 | 2235.8 | 2834.6 | 453.8 |
| GIAB HiFi prefix | 615.3 | 620.7 | 625.5 | 639.7 | 686.0 | 14.2 |
| ENCODE long RNA | 363.3 | 371.5 | 376.7 | 451.7 | 598.8 | 75.0 |
| ONT 5mC | 109.8 | 110.7 | 112.7 | 142.1 | 187.2 | 29.4 |
| 1M chr11 re-encoded | 269.4 | 275.7 | 277.9 | 349.9 | 445.0 | 71.9 |

- **Inflate** calls `BgzfReader._advance()` once per verified member.
  It includes input, BGZF parsing, decompression, CRC and size checks.
- **Deliver** fills and consumes the ordinary `BufferedReader` through
  `BgzfReader.read_into`. On chr11 the additional 31.7 ms includes the
  copy into the downstream buffer and the public read protocol.
- **Frame** parses the header and counts `BamReader._next_body()` results.
  Header bytes plus all length words and bodies must match delivered bytes.
  The two private probes are benchmark controls only.
- **Checked** counts `next_view()`. **Decoded** reuses one
  `DecodedAlignment` through `read_into`. This includes the checked read.

Differences use unrounded medians. These are whole-workload increments,
including code generation, cache effects and different loop bodies.
On chr11 the median absolute deviations were 4.4, 5.7, 1.8, 4.9 and
15.1 ms in column order. Small differences on the shorter inputs can be
comparable to process startup or measurement variation.

### Peer comparison

Each column reports **BGZF delivery / native record scan** in ms. The
peers read into 64 KiB destinations using `bgzf_read` or Rust `Read`.
BlazeSeq publishes at most one member per refill into a 256 KiB buffer.
The libraries choose their own buffering and validation strategies.

| Input | BlazeSeq | HTSlib | noodles |
|---|---:|---:|---:|
| HG00096 chr11 | 1756.1 / 2235.8 | 1766.2 / 1852.2 | 1696.1 / 1789.3 |
| HiFi | 620.7 / 639.7 | 619.3 / 622.7 | 610.2 / 616.1 |
| Long RNA | 371.5 / 451.7 | 374.1 / 385.7 | 355.5 / 368.4 |
| ONT | 110.7 / 142.1 | 106.0 / 109.1 | 103.3 / 105.6 |
| 1M chr11 | 275.7 / 349.9 | 271.6 / 285.0 | 261.8 / 274.4 |

On chr11 the BlazeSeq delivery pass finished 10.1 ms ahead of HTSlib
and 60.0 ms behind noodles. The corresponding scan gaps were 383.5 and
446.5 ms. BlazeSeq framing alone has weaker guarantees than either peer
scan. On HiFi, BGZF delivery alone already took 97% of the checked time.

## Structural checks on pre-inflated BAM

[175 diagnostic trials](controls.csv), in ns/record. Each number is the
median of the unmodified checked workload minus the median of one
control. The first column uses the frame-only control. The remaining
columns each omit a single group from [decode.mojo](../../../../blazeseq/bam/decode.mojo).
The controls used isolated source copies and already validated input.

| Input | Checked − frame | Aux | Keys only | CIGAR | QUAL | QNAME |
|---|---:|---:|---:|---:|---:|---:|
| HG00096 chr11 | 70.9 | 43.7 | 7.7 | 3.6 | 1.1 | 7.9 |
| HiFi | 619.2 | 62.4 | 8.0 | 384.1 | 155.5 | −28.7 |
| Long RNA | 130.7 | 73.4 | 10.4 | 19.4 | 24.5 | 5.7 |
| ONT | 174.4 | 130.2 | 12.9 | 14.2 | 10.6 | 4.3 |
| 1M chr11 | 72.9 | 45.4 | 5.5 | 6.6 | 1.4 | 7.3 |

The **Aux** control bypassed `_check_aux`, including duplicate detection
and CG discovery. **Keys only** omitted `_TagNames` construction and
`names.add` while retaining the payload walk. **CIGAR** omitted the
operation loop and query-length comparison. **QUAL** skipped the missing
and range scans. **QNAME** skipped the character loop, keeping layout
and terminator checks. Each build used [stages.mojo](../../stages.mojo)
in `checked` mode except the `frame` pass. Counts and body byte totals
matched. These columns overlap. The negative HiFi result illustrates
noise and code-layout effects. It does not imply a benefit from adding work.

## Memory

Median idle peak RSS was **11.40 MiB** for BlazeSeq, **4.49 MiB** for
HTSlib and **2.73 MiB** for noodles. Each idle process parsed its arguments,
printed the same two counters and exited before opening a file. The
BlazeSeq chr11 peak rose to 11.84 MiB at header, 11.85 MiB at scan and
11.99 MiB at full decode. This baseline includes the executable, runtime,
allocator and shared libraries. Multiplying it by the number of threads
would overestimate per-worker storage.

| Input | Mojo allocations, header / scan / full | Largest body (B) | Final BAM buffer (KiB) | Peak output list storage (B) | Full peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| HG00096 chr11 | 71 / 71 / 96 | 602 | 256 | 1,454 | 11.99 |
| HiFi | 122 / 122 / 159 | 45,815 | 256 | 124,102 | 12.42 |
| Long RNA | 44 / 44 / 91 | 33,931 | 256 | 39,256 | 12.00 |
| ONT | 87 / 90 / 137 | 1,107,144 | 2,048 | 1,690,760 | 15.20 |
| 1M chr11 | 71 / 71 / 94 | 597 | 256 | 1,358 | 11.88 |

[Allocation counts](alloc.csv) were collected outside timing with a
[linker wrapper](../../count_alloc.c). The probe counts direct calls to
the Mojo 1.3.0 aligned allocator in the linked objects. It excludes
allocations internal to shared libraries. Requested bytes are cumulative.
All measured calls had matching frees at exit. Only ONT grew the 256 KiB
record buffer. Its three additional requests totaled 3,670,016 bytes,
exactly the 512 KiB, 1 MiB and 2 MiB growth steps.

[Capacities](capacity.csv) come from an independent [Mojo pass](../../bam_capacity.mojo).
The single-worker compressed and inflated member buffers reserved 131,072
and 65,537 bytes. Output storage sums list capacities times element sizes
for names, bases, scores, CIGAR, tag entries, text and seven numeric pools.
It excludes the owner itself, allocator overhead and header. Growth rows
count records increasing that sum's high-water mark.

## Out-of-tree experiments with all validation enabled

The [pre-inflated trials](prototypes.csv) compared a scalar-width lookup
first in `_check_aux`, compile-time CG specialization, overlapping last
SIMD vectors for QNAME and QUAL, and the combination. Overlapping vectors
slowed HiFi by 6.7%. The width-first variant reduced checked time on the
inflated million-record prefix by 8.9%, long RNA by 8.8% and ONT by 10.7%.
It moved fixed-width scalar handling before B and Z/H, preserving the A
range check, array bounds, CG handling and the shared payload end check.

[Five paired rounds](paired.csv) per compressed input, with randomized
order within pairs, gave these changes in median elapsed time. The
width-first prototype agreed with both BlazeSeq paths on the 41 BAM probes.
Only this variant went on to the paired comparison.

| Input | Checked scan | Full decode |
|---|---:|---:|
| HG00096 chr11 | −2.04% | −1.75% |
| HiFi | +0.16% | −0.05% |
| Long RNA | −1.98% | −1.65% |
| ONT | −2.99% | −1.36% |
| 1M chr11 | −2.04% | −1.65% |

HiFi was inconclusive. Keep the candidate separate from the audited reader.

## Reproduction

Reader revision `46a476bc`, [input hashes](../../../../docs/alignment-phase2.md#reproduction-notes)
and [suite setup](../README.md). Linux x86-64, i7-13700K logical CPU 8,
one worker, warm files, one warm-up and five measured rounds, seed 67.
CPU 8 was shared with the host. The last input repeats the first million
chr11 alignments. [Reader versions and decoded workload](../phase2-peers.md)
were unchanged. The two peer access modes were added after the initial
timed runs. They only run in the validation probes.

```bash
pixi run alignment-build
export LD_LIBRARY_PATH="$PWD/.pixi/envs/default/lib"
pixi run alignment-scan-profile chr11.bam hifi.bam rna.bam ontmod.bam hg.bam --cpu 8
pixi run mojo run -I . benchmark/alignments/bam_capacity.mojo chr11.bam
```

For the optional allocation count, check the compiler's `--emit llvm`
declarations before using the wrapper with another Mojo version. Run
with one worker. The probe prints allocations, frees and requested bytes
on stderr, with the normal driver result on stdout.

```bash
p=.pixi/alignment-suite
cc -Wall -Werror -fPIC -O2 -c benchmark/alignments/count_alloc.c -o "$p/count_alloc.o"
pixi run mojo build --Werror -I . benchmark/alignments/suite/blaze.mojo -o "$p/alloc" \
  -Xlinker "$PWD/$p/count_alloc.o" -Xlinker --wrap=KGEN_CompilerRT_AlignedAlloc \
  -Xlinker --wrap=KGEN_CompilerRT_AlignedFree
for mode in header scan full; do "$p/alloc" chr11.bam "$mode" 1; done
```
