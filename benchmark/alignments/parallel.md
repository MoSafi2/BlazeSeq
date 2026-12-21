# Parallel BGZF and BAM scans

The [input files, checksums and samtools builds](README.md) are the same as
the single-core comparison. This run measures full process wall time for
both readers, including startup, opening and closing files and worker setup.
The Mojo scan is compiled once before timing. The driver validates compressed
hashes, library linkage for the two reference builds and each output count.
It randomizes the case order and the reader order within each pair in each
of three rounds. Files are warm. See [all timings and counts](parallel.csv).

The CPU affinity mask covers eight physical performance cores of an Intel
Core i7-13700K on Linux. Each command runs alone with the same mask.
The column headings are decoder settings. One means serial execution
(`samtools view -@ 0`). For two and four, the driver passes the indicated
number to BlazeSeq `workers`, HTSlib `bgzf_mt` or samtools `-@`.
Thread pools, I/O and main threads can differ between implementations.
These settings do not guarantee identical process thread counts.

The BGZF workload drains uncompressed bytes. The BAM workload counts rows
with `-F 2308 -q 30` using checked Mojo views or `samtools view -c`.
Record validation and filtering costs differ between implementations.
Times are medians in seconds. Lower is faster.

### Raw BGZF drain

| File | Reader | Codec | 1 | 2 | 4 | 1 to 4 speedup |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| chr11.bam | BlazeSeq | libdeflate | 1.782 | 1.036 | 0.599 | 2.98× |
| chr11.bam | HTSlib | libdeflate | 1.788 | 0.861 | 0.432 | 4.14× |
| chr11.bam | BlazeSeq | zlib | 4.941 | 2.636 | 1.413 | 3.50× |
| chr11.bam | HTSlib | zlib | 4.943 | 2.464 | 1.214 | 4.07× |
| chr20.bam | BlazeSeq | libdeflate | 1.634 | 0.947 | 0.563 | 2.90× |
| chr20.bam | HTSlib | libdeflate | 1.633 | 0.786 | 0.401 | 4.08× |
| chr20.bam | BlazeSeq | zlib | 4.604 | 2.528 | 1.314 | 3.50× |
| chr20.bam | HTSlib | zlib | 4.589 | 2.271 | 1.136 | 4.04× |

### Checked BAM filter

| File | Reader | Codec | 1 | 2 | 4 | 1 to 4 speedup |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| chr11.bam | BlazeSeq | libdeflate | 2.377 | 1.635 | 1.478 | 1.61× |
| chr11.bam | samtools | libdeflate | 1.906 | 0.865 | 0.567 | 3.36× |
| chr11.bam | BlazeSeq | zlib | 5.595 | 3.238 | 2.465 | 2.27× |
| chr11.bam | samtools | zlib | 5.057 | 2.427 | 1.297 | 3.90× |
| chr20.bam | BlazeSeq | libdeflate | 2.167 | 1.503 | 1.143 | 1.90× |
| chr20.bam | samtools | libdeflate | 1.734 | 0.783 | 0.395 | 4.39× |
| chr20.bam | BlazeSeq | zlib | 5.177 | 3.014 | 1.893 | 2.73× |
| chr20.bam | samtools | zlib | 4.691 | 2.253 | 1.140 | 4.11× |

## Reproduce

Follow the [Linux setup](README.md#reproduce-on-linux) through compilation
of the samtools and drain executables with the current `drain.c`. Choose
available physical cores on your machine, then run from the project root.

```bash
python3 benchmark/alignments/parallel.py "$work" "$work" --cpus 0,2,4,6,8,10,12,14 > "$work/parallel.csv"
for path in "$work"/chr*.bam; do
    for mode in libdeflate zlib; do
        pixi run mojo run --Werror -I . benchmark/alignments/decode.mojo "$mode" "$path" 4 | sha256sum
    done
done
```

Compare decoded hashes with the values in the input table. To check region
selection with read-ahead, run the indexed correctness command with
`--workers 4`.
