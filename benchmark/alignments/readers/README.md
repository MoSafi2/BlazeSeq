# BAM record readers

[CPU efficiency and PacBio worker scaling](scaling.md)

[Upstream checks](checks.md) · [Native measurements](native.csv) · [PacBio measurements](pbsamoa.csv) · [Input URLs and hashes](../README.md#inputs-and-checks)

## Median seconds per complete BAM scan

Linux x86-64, Intel Core i7-13700K, warm files, three trials per cell.
CPU affinity limits were one performance core (8) or four (2, 4, 6, 8).
Each timed program ran separately. No SAM formatting, alignments written,
region selection or FLAG/MAPQ filtering in the timed reads.

| Reader | Mode | chr11 ×1 | chr11 ×4 | chr20 ×1 | chr20 ×4 |
|---|---|---:|---:|---:|---:|
| blaze | raw | 1.813 | 1.116 | 1.652 | 1.052 |
| blaze | checked | 2.412 | 1.623 | 2.213 | 1.690 |
| blaze | full | 4.132 | 3.522 | 3.839 | 3.266 |
| noodles | raw | 1.811 | 0.570 | 1.654 | 0.514 |
| noodles | full | 3.204 | 1.475 | 2.937 | 1.329 |
| biod | raw | 4.430 | 1.185 | 4.116 | 1.082 |
| biod | full | 6.737 | 2.457 | 6.159 | 2.196 |
| sambamba | count | 4.432 | 1.179 | 4.115 | 1.083 |
| pbsamoa | raw | 2.142 | 2.110 | 1.980 | 2.312 |
| pbsamoa | full | 12.542 | 5.422 | 11.661 | 5.121 |
| pbsamoa | full_no_workers | — | 6.448 | — | 5.976 |
| htslib | raw | 1.888 | 0.607 | 1.708 | 0.557 |
| htslib | full | 2.754 | 1.021 | 2.517 | 0.923 |
| samtools | count | 1.906 | 0.632 | 1.736 | 0.563 |
| bam_count | count | 1.813 | — | 1.652 | — |

## Work performed

| Reader | Raw | Full |
|---|---|---|
| HTSlib 1.25 | `sam_read1` reuses a `bam1_t` with parsed core and packed data. Subtract QNAME padding to compare body sizes. | [C++ adapter](hts.cpp) copies fields into reusable vectors and strings. |
| BlazeSeq `d7ec3906`, Mojo 1.3.0 | Internal `_word` → size check → `_ensure` → `take`. Framing lower bound only, bypasses body validation. | Public `next_view()` → reusable decoded row in [scan.mojo](scan.mojo). |
| noodles-bam 0.101.0, noodles-sam 0.96.0, noodles-bgzf 0.55.0, Rust 1.95 | `read_record(&mut Record)`, reusable byte buffer with structural checks | `read_record_buf(&header, &mut RecordBuf)`, reusable structured storage in [main.rs](src/main.rs). |
| Sambamba 1.0.1, LDC 1.41 | CLI `view -c` counts records. The separate BioD driver reads raw record lengths using the same bundled reader with sequential reuse. | Bundled BioD `BamRead` → reusable decoded row in [scan.d](scan.d). The CLI has no equivalent full-decode count command. |
| pbsamoa 26.2.99, release 20260811 | `BamRawReader::Records()`, raw byte count. | `BamRecordReader::Records()` → [ToOwned](https://github.com/PacificBiosciences/pbsamoa/blob/9dd346b96045211278e81ebd5c13ef895d4dcaa2/include/pbsamoa/core/RawRecord.hpp#L433), newly owned records via a producer queue. |

- **Checked** is the normal BlazeSeq borrowed view. It validates the core,
  QNAME, tags, CIGAR and quality values. Bases remain packed and tag values
  remain encoded. `next_record()` would copy those bytes and preserve their
  encoding, so it is excluded from the fully decoded category.
- **Full** materializes QNAME, FLAG, reference IDs, positions, MAPQ, TLEN,
  CIGAR operations, ASCII bases, numeric qualities and typed tag values.
  The Mojo, C++ and D adapters copy strings to reusable arenas. They support the
  actual tag types in these two inputs (A, Z and integers). They are
  benchmark code, not general-purpose alignment APIs.
- **Scope** includes decompression, parsing and the cost of the selected
  storage model. Validation, allocation, reuse and codecs differ.
  Raw timing differences do not isolate parser instruction cost.
- **Timing** uses whole-process elapsed time for the native drivers and
  Sambamba, with seeded case shuffling within each round. The official
  [PacBio bench](https://github.com/PacificBiosciences/pbsamoa/blob/9dd346b96045211278e81ebd5c13ef895d4dcaa2/src/tools/bench/Bench.cpp#L81-L110)
  ran separately in fixed order. Its internal wall timers include reader
  construction and iteration, excluding process startup, final reader
  destruction and unrelated benchmark sections. Values have 1 ms resolution.

## Parallelism

| Reader | One CPU | Four CPUs | Codec |
|---|---|---|---|
| HTSlib / samtools | no pool | 4 inflate workers | libdeflate 1.27 |
| BlazeSeq | `workers=1` | `workers=4`, synchronous member batches | libdeflate 1.27 |
| noodles | BGZF `Reader` | `MultithreadedReader`, 4 inflate workers | libdeflater 1.27.1 |
| Sambamba / BioD | `-t 0` / `TaskPool(0)`, caller runs tasks | 4 pool workers | Pixi zlib 1.3.2, release assertions disabled |
| pbsamoa | 0 BGZF + 0 decode workers | 4 BGZF + 4 decode workers for full, 4 BGZF for raw | bundled libdeflate path |

CPU budgets are equal. OS thread counts differ. The PacBio parallel settings
oversubscribe four CPUs. Its [producer](https://github.com/PacificBiosciences/pbsamoa/blob/9dd346b96045211278e81ebd5c13ef895d4dcaa2/src/BamRecordReader.cpp#L210)
also runs with both worker pools disabled. `full_no_workers` measures this
configuration with four CPUs available. The one-CPU result constrains the
producer and consumer to the same core. Neither configuration implies a
single OS thread. The other full decoders process records on the caller.

## Checks

| File | Records | Raw record body bytes | Decoded aggregate |
|---|---:|---:|---:|
| HG00096 chr11 | 6,412,020 | 2,301,013,486 | 2,711,801,022 |
| HG00097 chr20 | 5,969,626 | 2,160,637,560 | 2,513,012,170 |

All scans check record counts. The four custom drivers also check total
body bytes (excluding length prefixes) for raw scans. For decoded records
they sum name length, base count, quality count, CIGAR operation count,
tag count, FLAG and MAPQ. These checks do not prove field-by-field equality.
The CLI and PacBio rows have only record-count checks.

## Reproduction

Use the two original files named `chr11.bam` and `chr20.bam` per the
[parent instructions](../README.md#reproduce-on-linux). Run from the checkout
root with Cargo, Python 3.11+, make, zlib development files and liblz4.so.1.
Set `standard` to the parent benchmark’s libdeflate-enabled samtools 1.25
build directory. Use a C++17 compiler and the parent build dependencies.
CPU masks assume this host. Adapt the masks in controls.py, filtered.py,
scaling.py and the command below for other machines.

```bash
set -euo pipefail
pixi install --locked
src=benchmark/alignments/readers
work=$(mktemp -d)
bin="$work/bin"
git clone https://github.com/biod/sambamba.git "$work/sambamba"
git -C "$work/sambamba" checkout --detach dba65af68708859203338caa04ac62265fcebeab
curl -fL https://github.com/ldc-developers/ldc/releases/download/v1.41.0/ldc2-1.41.0-linux-x86_64.tar.xz -o "$work/ldc.tar.xz"
echo "4a439457f0fe59e69d02fd6b57549fc3c87ad0f55ad9fb9e42507b6f8e327c8f  $work/ldc.tar.xz" | sha256sum -c -
tar xf "$work/ldc.tar.xz" -C "$work"
export PATH="$work/ldc2-1.41.0-linux-x86_64/bin:$PATH"
bash "$src/build.sh" "$work/sambamba" "$bin" "${standard:?set standard}"
curl -fL https://github.com/PacificBiosciences/pbsamoa/releases/download/20260811/pbsamoa -o "$bin/pbsamoa"
chmod +x "$bin/pbsamoa"
inputs=${inputs:?set inputs to the directory containing both BAMs}
for part in pbsamoa native; do
    python3 "$src/compare.py" "$inputs" "$bin" --part "$part" --cpus 2,4,6,8 > "$work/$part.csv"
done
python3 "$src/controls.py" "$inputs" "$bin" >"$work/controls.csv"
python3 "$src/filtered.py" "$inputs" "$bin" >"$work/filtered.csv"
python3 "$src/filtered.py" "$inputs" "$bin" --test-view >"$work/test-view.csv"
python3 "$src/summarize.py" "$work"
python3 "$src/rates.py" "$work"
```

Set `inputs` to the input directory before running. The driver checks the
BAM hashes and PacBio binary hash. Run `python3 benchmark/alignments/readers/summarize.py`
to verify and summarize the committed measurements.
