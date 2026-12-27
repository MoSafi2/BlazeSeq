# BAM to uncompressed FASTQ

For the million-record BAM, the [hybrid pipeline](hybrid.md) wrote 223,549,074 bytes in **131.45 ms** with 16 workers. That was 2.15× faster than the CPU conversion at the same setting, or 2.08× versus the best CPU median (274.00 ms at eight workers). Reuse matters. GPU and buffer initialization took 130.80 ms once on the real sample, nearly as much as a warmed conversion.

## End-to-end results

Median milliseconds from seven trials after warmup on the RTX 4070 and i7-13700K. Each run opens a cached BAM, decompresses, parses, formats, transfers output where applicable and closes a single uncompressed FASTQ file. Local file results include page-cache writes and truncating the preceding output. They exclude fsync. The null sink still formats every output byte and transfers it back on the hybrid path. Separate runs can have different scheduling and storage costs, so subtracting medians cannot isolate writer time.

| Workers | CPU file | Hybrid file | Speedup | CPU null | Hybrid null | samtools file |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 528.68 | 381.86 | 1.38× | 454.10 | 280.99 | 703.38 |
| 4 | 295.43 | 198.02 | 1.49× | 184.09 | 106.75 | 408.13 |
| 8 | 274.00 | 172.00 | 1.59× | 192.78 | 55.81 | 408.17 |
| 16 | 282.50 | 131.45 | 2.15× | 190.02 | 79.27 | 409.80 |

The 16-worker hybrid file runs ranged from 112.1 to 149.2 ms. The corresponding null runs varied substantially (37.5 to 92.3 ms). Eight workers had the fastest null median. On the synthetic 100,000-record input the converter retained 66,579 primary records, writing 20,765,199 bytes. At 16 workers it took 8.36 ms versus 23.81 ms on CPU. [Raw measurements](results/fastq/) include both datasets and the setup measurement.

The CPU path uses the existing BamReader with a single consumer formatting packed BAM fields in Mojo. Reader workers accelerate decompression. The hybrid uses the same [checked CPU producer](hybrid.mojo) as the streaming experiments and the [device parser](bam_kernels.cuh). Both use the same synchronous buffered file sink. The samtools 1.25 column times a separate process with the worker setting minus one additional threads. This column includes process startup and samtools grouping behavior. BlazeSeq timings exclude one-time process setup, buffer allocation and GPU initialization.

## Implementation and scope

- [Driver](bam_fastq.mojo) and [CUDA formatter](fastq_device.cuh) retain BAM order and omit secondary and supplementary records (0x900). They keep QNAME unchanged, restore reverse complements and reversed qualities for reverse-strand alignments, and use Phred+33. Missing qualities receive Phred 1.
- The GPU calculates output sizes, uses a CUB exclusive scan to assign disjoint ordered byte ranges and formats each retained read with one warp. The [consumer](hybrid.cu) copies the exact formatted byte count into pinned host memory and writes each window before reusing the storage. The 32 MiB decoded windows retain the previous carry rules. Output storage reserves twice the maximum decoded window including carry on both host and device.
- This is record-wise conversion. There is no mate collation, deduplication, read suffix, original-quality tag handling, or separate paired-end output. Coordinate-sorted input can place mates far apart. Missing or hard-clipped bases cannot be reconstructed.
- The runner compares final CPU and GPU files byte for byte and checks every output size. For samtools fastq -n -F 2304 it allows reordering solely within consecutive equal-QNAME groups, preserving every sequence, quality and multiplicity. The real input required that allowance. The synthetic output matched byte for byte. The [fixture](test_fastq_device.py) additionally checks all 15 nonzero BAM base codes, odd lengths, missing qualities, exclusions and small windows. Compute Sanitizer memcheck reported zero errors on the synthetic run.

## Reproduce

Use the [hybrid dependencies](hybrid.md#measurement-and-reproduction) plus samtools. The runner creates private temporary output paths under OUT and deletes the FASTQ files on completion. Allow space for three copies of the output. Pass a real BAM only if the stated samtools comparison semantics apply.

```bash
pixi run alignment-data --records 100000 --rich
NVCC=/usr/bin/nvcc SAMTOOLS=/path/to/samtools pixi run bash benchmark/alignments/gpu/run_fastq.sh short.bam
python benchmark/alignments/gpu/benchmark_fastq.py
```

Omit short.bam for the synthetic test alone. OUT defaults to .pixi/alignment-gpu/fastq-run. TRIALS defaults to 7 and WINDOW_KIB to 32768. The standalone Python command summarizes the recorded CSVs.

## Paired gzip CLI control

Parabricks 4.8.0-1 `bam2fq` ran without GPU access. Keep this CPU control separate from the [GPU sorting comparison](sort.md). Run `bash benchmark/alignments/gpu/run_parabricks.sh path/to/hg.bam` with Docker and the synthetic fixture. Run `python benchmark/alignments/gpu/report_cli.py` for saved medians. These fresh-process measurements include paired output, orphan and singleton handling and gzip close. Compression differs between tools. The BlazeSeq prototype assumes at most one primary per mate per name. The million-record fixture matched on 497,302 pairs, 906 first and 897 second orphans and 3,593 singletons.
