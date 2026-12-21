# Single-core BGZF and BAM benchmarks

Use the [SAM/BAM correctness and performance suite](suite/README.md) for new comparisons. The tables below describe earlier revisions.

See [raw, checked and fully decoded BAM scans](readers/README.md) for BlazeSeq, HTSlib, noodles, Sambamba/BioD and pbsamoa.

See [parallel decoding](parallel.md) for one, two and four workers on both codecs.

See the [subsequent BAM validation profile](validation.md) for updated filtering times. The codec comparison below used the phase 5 decoder at `6720e543`.

BlazeSeq uses libdeflate by default for complete BGZF members. In this run,
switching from zlib to libdeflate improved raw BGZF throughput by 2.78× on
chromosome 11 and 2.83× on chromosome 20. Checked BAM filtering improved by
2.14× on each file. With libdeflate, BlazeSeq's raw drain was within 1.1%
of HTSlib. The full checked filter took 47–49% longer than samtools. The
difference includes record processing and validation. These measurements
do not isolate the cost of any one parser stage.

## Inputs and checks

Both inputs are public low-coverage 1000 Genomes BAMs, used as downloaded.

| Sample | Compressed bytes | Decoded bytes | Records | Filter hits |
| --- | ---: | ---: | ---: | ---: |
| [HG00096 chr11](https://1000genomes.s3.amazonaws.com/phase3/data/HG00096/alignment/HG00096.chrom11.ILLUMINA.bwa.GBR.low_coverage.20120522.bam) | 692,760,649 | 2,326,684,145 | 6,412,020 | 6,086,595 |
| [HG00097 chr20](https://1000genomes.s3.amazonaws.com/phase3/data/HG00097/alignment/HG00097.chrom20.ILLUMINA.bwa.GBR.low_coverage.20130415.bam) | 642,260,915 | 2,184,537,466 | 5,969,626 | 5,623,423 |

The driver checks compressed SHA-256 values before timing and validates the
byte count or filter hits on every scan. Outside the timed runs, both
BlazeSeq decoders and `gzip -dc` produced these same SHA-256 values.

| File | Decoded SHA-256 |
| --- | --- |
| chr11.bam | `3c3d7f5b565883d9c85f084bb2496d1c36d205291554f50143e04bf10d53b9b2` |
| chr20.bam | `5b7792e2d4512cd9dc0b5e306b6f20da3ea4d60c08bbf1c48928bf670079c904` |

The default BAM reader matched all mandatory fields against the samtools
SAM rendering on both files. A separate lockstep check compared the raw
auxiliary bytes returned by the two BlazeSeq backends across all 12,381,646
records. All 1,902,821,005 auxiliary bytes matched.

## Timing

Linux x86-64, Intel Core i7-13700K, affinity CPU 8, Mojo 1.3.0, samtools and
HTSlib 1.25, libdeflate 1.27 and zlib 1.3.2. All scans use one thread and
warm files. The driver shuffles file/workload/reader pairs each round and
runs the two backends consecutively with varied order. Each table reports
the median and minimum–maximum of three scans. See [all 48 trials](results.csv).

The BGZF workload drains bytes through 64 KiB buffers using `BgzfReader`
and a C program linked to each samtools build's HTSlib. The BAM workload
counts primary mapped reads with MAPQ ≥30 using checked borrowed views
and `samtools view -@ 0 -c -F 2308 -q 30`. Both treat MAPQ 255 as passing.
Neither workload writes alignments. BlazeSeq reports elapsed time from
opening through completion, excluding Pixi, compiler and process startup.
The reference commands include process startup. This is a warm-cache
comparison on two short-read files. Other read types and systems may differ.

### BGZF drain

| File | Reader | Codec | Median s | Range s | MiB/s |
| --- | --- | --- | ---: | ---: | ---: |
| chr11.bam | BlazeSeq | libdeflate | 1.771 | 1.770–1.849 | 1252.762 |
| chr11.bam | BlazeSeq | zlib | 4.924 | 4.921–5.329 | 450.657 |
| chr11.bam | HTSlib | libdeflate | 1.790 | 1.786–1.898 | 1239.770 |
| chr11.bam | HTSlib | zlib | 4.941 | 4.939–5.345 | 449.042 |
| chr20.bam | BlazeSeq | libdeflate | 1.615 | 1.614–1.725 | 1289.598 |
| chr20.bam | BlazeSeq | zlib | 4.577 | 4.575–4.819 | 455.146 |
| chr20.bam | HTSlib | libdeflate | 1.629 | 1.628–1.639 | 1278.959 |
| chr20.bam | HTSlib | zlib | 4.585 | 4.583–4.602 | 454.394 |

### Checked BAM filter

| File | Reader | Codec | Median s | Range s | M records/s |
| --- | --- | --- | ---: | ---: | ---: |
| chr11.bam | BlazeSeq | libdeflate | 2.797 | 2.786–2.823 | 2.292 |
| chr11.bam | BlazeSeq | zlib | 5.973 | 5.972–6.040 | 1.073 |
| chr11.bam | samtools | libdeflate | 1.904 | 1.904–2.001 | 3.368 |
| chr11.bam | samtools | zlib | 5.058 | 5.053–5.258 | 1.268 |
| chr20.bam | BlazeSeq | libdeflate | 2.591 | 2.562–2.855 | 2.304 |
| chr20.bam | BlazeSeq | zlib | 5.552 | 5.548–5.751 | 1.075 |
| chr20.bam | samtools | libdeflate | 1.742 | 1.734–1.769 | 3.428 |
| chr20.bam | samtools | zlib | 4.692 | 4.689–4.909 | 1.272 |

## Reproduce on Linux

Run from the checkout root with Pixi, Python 3.11+, GCC, make, zlib,
libdeflate, bzip2 and xz development libraries installed. Use a fresh
scratch directory with space for the BAMs, builds and SAM renderings.

```bash
set -euo pipefail
pixi install --locked
src=$PWD
work=$(mktemp -d)
cd "$work"
url=https://1000genomes.s3.amazonaws.com/phase3/data
curl -fL "$url/HG00096/alignment/HG00096.chrom11.ILLUMINA.bwa.GBR.low_coverage.20120522.bam" -o chr11.bam
curl -fL "$url/HG00097/alignment/HG00097.chrom20.ILLUMINA.bwa.GBR.low_coverage.20130415.bam" -o chr20.bam
curl -fLO https://github.com/samtools/samtools/releases/download/1.25/samtools-1.25.tar.bz2
echo '8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1  samtools-1.25.tar.bz2' | sha256sum -c -
for build in standard matched; do
    mkdir "$build"
    tar -xjf samtools-1.25.tar.bz2 --strip-components=1 -C "$build"
    flags=()
    libs=(-ldeflate)
    if [ "$build" = matched ]; then
        flags=(--without-libdeflate)
        libs=()
    fi
    (cd "$build" && ./configure --without-curses --disable-libcurl --disable-s3 --disable-gcs "${flags[@]}" && make -j6 samtools)
    h="$build/htslib-1.25"
    gcc -Wall -Werror -O3 -I"$h" "$src/benchmark/alignments/drain.c" "$h/libhts.a" "${libs[@]}" -lz -lbz2 -llzma -lm -pthread -o "drain-$build"
done
cd "$src"
python3 benchmark/alignments/run.py "$work" "$work" --cpu 8 > "$work/results.csv"
for path in "$work"/chr*.bam; do
    gzip -dc "$path" | sha256sum
    for mode in zlib libdeflate; do
        pixi run mojo run --Werror -I . benchmark/alignments/decode.mojo "$mode" "$path" | sha256sum
    done
    "$work/standard/samtools" view -h --no-PG -o "$path.sam" "$path"
    pixi run mojo run --Werror -I . tests/bam/compare.mojo "$path" "$path.sam"
done
```

Choose an available CPU with `--cpu`. The driver checks the reference
binaries with `ldd` using the default Pixi library directory. The Mojo scan
also verifies its resolved decoder before accepting a result.

## Indexed correctness

Generate both indexes next to each input using `samtools index FILE` and
`samtools index -c FILE`. From the repository root run
`python3 benchmark/alignments/check_queries.py INPUT_DIRECTORY`. Pass
`--samtools PATH` to select a build. The check compares the ordered QNAME,
FLAG and POS for each region against samtools, including empty results,
one-base windows and a linear index boundary. This checks selection and order,
not every alignment field. The reader reuses the same index across queries.
