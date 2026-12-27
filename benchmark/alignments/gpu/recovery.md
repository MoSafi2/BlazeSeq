# Local recovery for speculative BAM framing

The [benchmark](bam_recovery.mojo) compares two ways to recover from false
record starts in the [portable GPU prototype](framing.md). See the [public API sweep](device-framing.md) for the integrated reader.

A record starting at byte 100 with a BAM block size of 96 ends at byte
200, including the four-byte length. Guesses at 132 and 180 are inside
the record. Even a perfectly plausible chain from 132 to 180 cannot
establish either as a boundary.

The [local variant](../../../blazeseq/bam/_framing.mojo) saves the count or failure marker
for each segment in the existing offset buffer. Starting at the known
first boundary, a successful segment proves that its successor is reachable.
After a failure one GPU thread follows exact lengths from the last proven
start, drops every guess it passes and resumes using saved counts on an
exact match. A partial record replaces the speculative carry position.
An invalid layout on the reachable path still raises an error.

Recovery scans all segment metadata to rebuild ranks (4,096 tiles per
32 MiB). Only disconnected segments require another validation walk.
Parallel offset emission still reads lengths across the window. If no
later guess is reachable, the serial walk can extend to the window end.

## File to synchronized GPU batches

Median elapsed milliseconds on an RTX 4070 and i7-13700K, Mojo 1.3,
eight CPU workers, 32 MiB windows, warm cache. Both variants first compare
every record body with BamReader outside timing. One warmup per variant
precedes alternating timed runs. The ratio divides whole-window time by
local time. Retries count affected windows, including repeat encounters
with carried bytes. [Raw measurements](results/recovery/).

| Input and probe | Trials per path | Retries / batches | Whole ms | Local ms | Ratio |
|---|---:|---:|---:|---:|---:|
| ATAC 10M, current | 8 | 0/61 | 163.25 | 164.73 | 0.99× |
| RNA 10M, current | 8 | 0/77 | 181.17 | 175.87 | 1.03× |
| HiFi 26,297, current | 8 | 0/17 | 99.70 | 99.02 | 1.01× |
| ATAC 10M, earlier probe | 4 | 17/61 | 1252.95 | 164.22 | 7.63× |
| RNA 10M, earlier probe | 4 | 47/77 | 2398.92 | 174.89 | 13.72× |
| Synthetic clean | 6 | 0/4 | 8.12 | 8.38 | 0.97× |
| Synthetic sparse | 6 | 4/4 | 149.60 | 9.52 | 15.71× |
| Synthetic many | 6 | 4/4 | 141.51 | 9.60 | 14.74× |

Current real inputs show little change. The earlier probe replay removes
the first QNAME byte and mate ID filters for both paths to reproduce
previous failures. Its ratios measure resilience when guesses fail.
The three synthetic files preserve the same 516,032 record sizes and
positions. Only auxiliary array contents change. Zero, four or 64 long
records contain three false starts each. These highly compressible files
stress recovery and do not estimate typical BAM throughput.

## Reproduce from the repository root

Use the same Mojo and libdeflate environment as the framing benchmark.
Set INPUT to a BAM path. Zero trials runs verification alone.

```bash
b=benchmark/alignments/gpu
x=$(mktemp -d)
mojo build -I . --Werror "$b/bam_recovery.mojo" -o "$x/compare"
python -B "$b/test_framing.py" "$x/compare"
python -B "$b/test_recovery.py" "$x/compare" "$x"
for n in clean sparse many; do
    "$x/compare" "$x/$n.bam" 6 32768 8
done
"$x/compare" "$INPUT" 8 32768 8

# Historical probe replay in an isolated source copy.
mkdir "$x/legacy"
cp "$b"/{bam_recovery,bam_framing,exact_kernels,hybrid}.mojo "$x/legacy/"
cp blazeseq/bam/_framing.mojo "$x/legacy/frame_kernels.mojo"
sed -i 's/from .device import/from blazeseq.bam.device import/' "$x/legacy/frame_kernels.mojo"
sed -i 's/from blazeseq.bam._framing import/from frame_kernels import/' "$x/legacy"/{bam_framing,exact_kernels}.mojo
sed -i '/# Zero-filled tags/,/var tid = word(data, body)/c\        var tid = word(data, body)' "$x/legacy/frame_kernels.mojo"
mojo build -I . --Werror "$x/legacy/bam_recovery.mojo" -o "$x/legacy-run"
"$x/legacy-run" "$INPUT" 4 32768 8
```
