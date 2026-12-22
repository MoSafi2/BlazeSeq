# Where the extra instructions come from

[Study](README.md) · [Caller counters](tables.md) · [Checked bounds probes](bounds.csv) · [Application repetitions](application.csv)

This comparison follows stage 5 in the three optimized x86-64 drivers. Static offsets identify the measured binaries and can move on rebuild. All instruction counts are retired user-mode instructions on the caller, including reader work. The CPU times exclude table emission.

## Coordinates

| Reader | What the application obtains | Machine code in this build |
|---|---|---|
| HTSlib | The core is decoded in `bam_read1`. [sam_read1_bam](https://github.com/samtools/htslib/blob/1.25/sam.c#L4153-L4165) bounds both reference IDs against the header. | Direct loads from the reusable record. The compiler can defer the ID load until an N is found in the direct workflow. |
| noodles | [RecordRef](https://docs.rs/crate/noodles-bam/0.101.0/source/src/record_ref.rs) reads the signed ID and position from the fixed head. No header dictionary bound is available to this accessor. | Calls survive for both fields. Disassembly at 0x4f4f0 and 0x4f470 shows a minimum head length check and a single DWORD load at offset 0 or 4 in each. |
| BlazeSeq | [View accessors](../../../../../blazeseq/alignment/record.mojo) call `_core()` and select fields. The view checks reference ID against the header and rejects invalid negative positions. | The ordinary branch of `_id(False)` at 0x17dc0 and `position()` at 0x1c9c0 retain span checks for unrelated offsets 20–31. These guard mate and template-length accesses in [bounds.core](../../../../../blazeseq/bam/decode.mojo). Dead values disappear but failing span accesses are observable. |

This distinction matters even for flags. Out-of-line access alone cannot explain the difference because the noodles binary also calls its getters. The original BlazeSeq coordinate step adds 4.29 billion instructions, about 134 per accepted row. noodles adds 1.57 billion, about 49 per row. HTSlib's application step is effectively flat by this metric.

## Operation walk

| Path | Validation and traversal | Hot loop |
|---|---|---|
| HTSlib | Precomputes reference/query lengths and checks mapped sequence consistency before filtering. The application walks the packed array again. | At 0x4360 one DWORD load, mask by 15, compare with 3. At 0x4340 a shifted packed type mask and conditional move implement reference advancement. |
| noodles | Resolves a possible CG placeholder. [Cigar.iter](https://docs.rs/crate/noodles-bam/0.101.0/source/src/record/cigar.rs) returns decoded operations with per-op error handling. This walk does not check the total query length against SEQ. | At 0x35250 one DWORD load, mask by 15, reject codes ≥9, shift by 4 and bit-test numeric opcodes. N takes its own branch. No call per operation. |
| BlazeSeq ordinary | [checked()](../../../../../blazeseq/bam/fields.mojo) validates and computes count, query and reference span. [The iterator](../../../../../blazeseq/alignment/fields.mojo) then reads the same operations for the application. | At 0x1927e the checking loop has four bounds comparisons. At 0x1d950 the out-of-line iterator tests exhaustion, checks four indices and combines four byte loads with shifts and ORs. It checks the opcode index to access the ASCII kind table and writes a length and kind through an output pointer. |
| BlazeSeq cursor | Checks each operation once and compares query length at exhaustion. | The direct scan no longer calls the checked prepass or the out-of-line iterator. Its own inlined loop still performs validation. |

The file averages 1.58 operations per eligible record. The ordinary loop requests about 82.3 million iterator steps including exhaustion. The extra 10.12 billion instructions for traversal therefore include substantial per-record setup as well as work on 50.35 million words. No inference of a constant per-word cost is justified.

## Controlled bounds experiment

[Generate](guards.py) three private copies and [build](guards.sh) the identical driver against each. The core probe explicitly checks for 32 available bytes before constructing the core. The word probe checks the complete four-byte range before the original byte-indexed little-endian conversion. Both retain all existing span accesses and semantic checks. They abort on an internal invariant failure and are diagnostic builds only. The word helper is shared, so the change affects other reads too.

Three interleaved full passes per cell on eight P cores, with identical checked outputs. The first columns report caller CPU milliseconds. The last two columns report billions of user events for stage 5.

| Explicit guard | Filter | + coordinates | + traversal | Direct junctions | Instructions | Branches |
|---|---:|---:|---:|---:|---:|---:|
| Original | 1180 | 1350 | 1783 | 1845 | 31.05 | 7.19 |
| 32-byte core | 886 | 922 | 1542 | 1596 | 25.24 | 4.75 |
| Four-byte word | 1168 | 1248 | 1606 | 1672 | 24.71 | 4.57 |
| Both | 878 | 908 | 1436 | 1513 | 21.91 | 3.68 |

The core guard alone reduces incremental coordinate work from 4.29 to 0.64 billion instructions. Both guards remove 9.14 billion instructions and 3.51 billion branches from the direct workflow. The core-only probe makes the incremental traversal time **larger** (620 vs 433 ms), despite a faster cumulative scan. This is why the study also checks the original application. The two effects are not additive.

With both checks visible, flags, ID, position and iterator calls disappear from the compiled stage-5 loop. The CIGAR statistics prepass remains. At 0x5ca0 there is one range check followed by a byte, a 16-bit and a byte load. This is still different from the peer DWORD load. These variants change inlining and register allocation alongside the bounds checks, so the speedup cannot be assigned to branch elimination alone.

## Original workflow with both guards

[Five randomized repetitions](application.csv) after one warm-up per tool. Seconds from process launch through exit, including table formatting. All 30 timed outputs and six warm-ups matched the complete reference table. Each candidate uses the original workload driver with the same rolling B configuration or the same peer binary.

| Eight physical cores | Minimum | Median | Maximum |
|---|---:|---:|---:|
| BlazeSeq ordinary | 1.640 | 1.641 | 1.658 |
| BlazeSeq cursor | 1.490 | 1.496 | 1.498 |
| Both guards, ordinary | 1.229 | 1.235 | 1.249 |
| Both guards, cursor | 1.257 | 1.263 | 1.276 |
| HTSlib | 1.436 | 1.445 | 1.482 |
| noodles | 1.247 | 1.259 | 1.275 |

In the multi-workflow application binary with both guards, direct calls to flags, position, cigar, checked and iterator next disappear. In the specialized probe the calls to cigar and checked survive. This difference is consistent with the differing gains. No validation was removed from the source. The [reader](../../../../../blazeseq/bam/reader.mojo) already rejects record bodies shorter than 32 bytes. Providing a local proof of that invariant changed what the compiler could eliminate.

The guarded ordinary loop used 24.7% less wall time than the original. Its range overlaps noodles. The cursor advantage disappeared once the checks were explicit. This is a result on one x86-64 CPU, one RNA file and one compiler build. The guards remain experimental. Any production version should preserve recoverable errors and be tested on malformed records, CG placeholders, truncated fields and other access patterns.

## Reproduction

After the [primary builds](README.md), use the same CPU mask and tools.

```bash
bash "$j/guards.sh"
python3 -B "$j/measure_guards.py"
bash "$j/application.sh"
python3 -B "$j/control.py" --guards
cp "$d"/{bounds,application}.csv "$j/"
for exe in blaze hts noodles cursor both/driver; do
    objdump -d -Mintel --no-show-raw-insn "$d/$exe" > "$d/$exe.asm"
    nm -S -C "$d/$exe" > "$d/$exe.symbols"
done
readelf -r "$d/noodles" > "$d/noodles.relocations"
```
