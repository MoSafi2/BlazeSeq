# GPU-resident BAM sorting and compression

Keeping sorted record bytes on device reduced median time from 681 ms with CPU output to 447 ms with nvCOMP algorithm 1. **Algorithm 2 is the better size-conscious choice on this input** at 479 ms, with a BAM just 1.2% larger than the CPU writer's.

## End-to-end results

One million shuffled chromosome 11 records, 363,323,065 decoded bytes, warm filesystem cache, RTX 4070, i7-13700K. Each command reads the BAM, sorts by coordinate and closes both the compressed BAM and BAI. Timings include process startup and teardown without forced storage flush. Five fresh processes per setting after one warmup, with the five BlazeSeq configurations rotated across rounds. The independent samtools 1.25 control ran separately on the same input for five trials.

| Pipeline | Median ms | Range ms | BAM MB |
|---|---:|---:|---:|
| GPU sort, CPU libdeflate level 1, 16 workers | 681.37 | 652–721 | 112.31 |
| GPU sort, host-fed nvCOMP 1 | 717.46 | 690–743 | 125.25 |
| GPU sort, host-fed nvCOMP 2 | 710.51 | 695–721 | 113.61 |
| GPU sort, resident nvCOMP 1 | 446.54 | 426–478 | 125.25 |
| GPU sort, resident nvCOMP 2 | 479.00 | 457–510 | 113.61 |
| samtools sort -@ 15 -l 1 --write-index | 580.70 | 523–612 | 112.31 |

[BlazeSeq trials](results/encode/resident.csv) and [samtools trials](results/encode/samtools_sort.csv). Algorithm 1 gave a 1.53× speedup over the CPU writer pipeline and 1.61× over the corresponding host-fed GPU pipeline, with an 11.5% file size increase over CPU output. This comparison includes changed validation order, allocation, sort implementation, index construction and output scheduling. It does not isolate a compression kernel speedup.

## Work split

[Mojo](resident.mojo) reads and inflates with 16 workers. It validates records in pinned input windows with the same BamView layout checks and alignment check used by write_raw, retaining scalar fields for the index. The CUDA stream reads the same bytes concurrently. Split records use a host carry buffer.

[CUDA](resident.cu) sorts record offsets with the original input ordinal as a value, scans record lengths and gathers complete encoded records into a contiguous device buffer after the edited BAM header. The host receives four bytes of permutation per record instead of the full uncompressed BAM. The encoder reads the gathered buffer directly in batches of 512 BGZF members. The host writes compressed bytes while the next batch runs. The CPU resolves BAI virtual offsets from member starts using BlazeSeq's sidecar.

| Resident phase, median ms | Algorithm 1 | Algorithm 2 |
|---|---:|---:|
| Pipeline setup | 98.32 | 96.74 |
| Input, framing and checks | 117.09 | 122.80 |
| Sort and permutation download | 11.16 | 11.12 |
| Encoder setup, gather and first submission | 16.69 | 16.48 |
| Reorder index metadata during first batch | 28.74 | 27.92 |
| Remaining compression, download and file writes | 75.14 | 108.78 |
| Resolve and write BAI | 15.95 | 15.71 |

Checks took 81.88 and 84.38 ms within the input phase. Stage medians exclude process overhead and cleanup. Overlapped GPU work is attributed to the host phase where it completes.

## Verification and limits

Both resident outputs matched their corresponding host-fed BAM and BAI byte for byte. All five final BAMs passed independent BGZF decoding, exact decoded stream comparison, samtools quickcheck and four matching indexed counts (370, 4,364, 49,206 and 1,000,000). The samtools control preserved the complete record multiset with different ordering within ties. Compute Sanitizer memcheck reported zero errors for resident algorithm 1. [Boundary tests](test_resident.py) split a length word at 32 MiB, include a record spanning BGZF members, and check rejection of invalid IDs and truncation.

This benchmark uses one in-memory run, up to 512 MiB of record data and two million rows. It allocates a second device buffer for gathered bytes, retains index metadata for all rows, and requires the input header to fit the first window. It does not implement external merging or change the public writer. Larger files need a bounded merge and output design.

## Reproduce

Use the [encoder dependencies](encode.md#reproduce) and [sort fixture](sort.md#validation-and-scope) from the earlier experiments.

```bash
RESIDENT=1 TRIALS=5 bash benchmark/alignments/gpu/run_encode.sh path/to/hg.bam \
    11:60010-70000 11:1000000-1100000 11:5000000-6000000 11
python -B benchmark/alignments/gpu/benchmark_resident.py benchmark/alignments/gpu/results/encode
```
