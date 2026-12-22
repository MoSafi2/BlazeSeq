# BAM bounds checks across six workflows

[Full comparison](tables.md) · [Trial data](runs.csv) · [Medians and ranges](medians.csv) · [Earlier CIGAR experiments](../junctions/paths.md)

**At eight cores, public views took 14.9–17.4% less time on the four short-read workflows.** Batches took 8.9–12.1% less time on those workflows. Public views beat HTSlib on five of six workloads, with RNA junctions still 1.551 vs 1.471 s. Noodles led public views on all four short-read tasks. Views and batches both led the peers on ONT.

![Complete file elapsed time before and after the checks](elapsed.svg)

At four cores the largest changes were on RNA junctions. Views improved from 2.134 to 2.033 s and batches from 2.257 to 2.095 s. The ATAC fragments view median increased 2.0% with overlapping trial ranges. Other public paths moved by at most 0.5%. On ONT the checks had little consistent impact at either budget.

Producer B improved from 1.633 to 1.223 s on junctions at eight cores, close to noodles at 1.251 s. It also took 1.1% longer for fragments and 1.6% longer for HP1. B was slower than both public paths on every four-core workload. These results support keeping the bounds changes independent of scheduling decisions.

## Implementation and safety

The [core accessor](../../../../../blazeseq/bam/decode.mojo) checks the fixed 32-byte minimum before accessing fields. The [little-endian load](../../../../../blazeseq/alignment/fields.mojo) checks the complete four-byte range before the original span indexing. Subtracting four from the length avoids adding to an untrusted offset. This makes the bounds visible where Mojo specializes each accessor. In the optimized producer binary, separate symbols for flags, position, checked CIGAR and iterator next disappeared. The source still validates before ordinary CIGAR iteration.

Both checks protect internal invariants. Caller-visible malformed input must be rejected by framing, field validation or decoding before those assertions. Reaching either invariant failure would abort the process. The changes introduce no unchecked reads, public options or scheduling changes.

The [new regression cases](../../../../../tests/bam/test_boundaries.mojo) exercise all declared core sizes below 32, zero through three available CIGAR bytes and partial B-array counts and values in records spanning BGZF members. They check that an unrelated malformed tag still permits CIGAR iteration. The existing suites also cover invalid opcodes, query-length mismatch, CG expansion and truncation, reference IDs, tags, failed reads, partial records and batch error ordering.

All 177 tests across 20 BAM, SAM and BGZF test files passed with assertions. The four targeted suites also passed under the benchmark optimization flags (57 repeat tests).

## Measurement

- The [same three BAM files and six workflows](../../README.md) ran on an i7-13700K. The BAM checksums and output references were verified. Each timed process read an entire compressed file, aggregated on the caller, printed the table and exited. A [wait4 wrapper](../../../suite/measure.c) measured wall time, process CPU and peak RSS. The runner compared sorted table digests with the reference outside the timer.
- CPU affinity was limited to four or eight distinct P cores. Driver and workload order were randomized with seed 631. Each of the eight drivers warmed up once per file at eight cores, followed by three timed passes per configuration. All 24 warm-ups and 288 timed passes are included in the CSV. Only timed passes enter the medians. Small differences should be compared with the recorded ranges.
- Before and after use the same rolling BGZF checkout, Mojo 1.3.0 at `-O3 -g2`, identical workflow code and ordinary loops. Only the two bounds changes differ. **Views** and **batches** use [public BamReader traversal](../../blaze.mojo). **B** is the [separate producer experiment](../variants.inc) with a 16-buffer exchange, one caller, a producer and p−2 dedicated inflaters. It is not the public scalar reader. At four cores this leaves only two dedicated inflaters.
- Stock Bioconda HTSlib 1.25 and noodles-bam 0.101.0 with noodles-bgzf 0.55.0 use the existing [C++](../../hts.cpp) and [Rust](../../noodles.rs) drivers. Each requests p inflaters inside the same p-core mask. This controls available physical cores, not the number of threads. Only this machine and these files were measured.

## Reproduce

Start with the parent study's rolling inputs, peer executables, reference tables and measure wrapper. Use the same feature worktree, including the rolling changes. The two before files match the versions in 9632a9ce.

```bash
set -e
s=benchmark/alignments/workflows/scaling
q=$s/bounds
v=.pixi/workflows/scaling/bounds
bash "$s/../fetch.sh" .pixi/workflows/rolling
mkdir -p "$v/base"
cp -R blazeseq "$v/base/"
for f in blazeseq/alignment/fields.mojo blazeseq/bam/decode.mojo; do
    git show "9632a9ce:$f" > "$v/base/$f"
done
bash "$q/build.sh" "$PWD/$v/base" before
bash "$q/build.sh"
python3 -B "$q/run.py"
cp "$v/runs.csv" "$q/"
python3 -B "$q/analyze.py"
for f in tests/bam/test_*.mojo tests/sam/test_*.mojo tests/io/test_bgzf.mojo; do
    pixi run mojo run --Werror -I . -D ASSERT=all "$f"
done
for f in tests/bam/test_{boundaries,deferred,field_access,batches}.mojo; do
    pixi run mojo run -O3 -g2 --Werror -I . "$f"
done
```
