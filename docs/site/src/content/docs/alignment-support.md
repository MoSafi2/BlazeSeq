---
title: SAM and BAM support matrix
description: Compare the public Mojo readers, writers, indexes and GPU batch APIs, and identify the remaining gaps.
---

Both formats support record and batch I/O, conversion, pileup, indexed queries and sidecar creation for BGZF output. **The public GPU APIs currently cover BAM.** The tables describe this branch's public Mojo API. “Experiment” means code in the benchmark directory only.

## Reading and records

| Capability | SAM | BAM |
| --- | --- | --- |
| Open a file | `SamReader(path)` for plain or gzip text | `BamReader(path)` for BGZF |
| Inject a byte source | `SamReader(source)` for decoded text | `BamReader(source)` for BGZF or `decoded=source` for raw BAM |
| Parallel BGZF decode, libdeflate or zlib | `SamReader.open_bgzf(path, workers=…)` | `BamReader(path, workers=…)` |
| Reader-level BGZF backend, workers and missing EOF marker | `backend()`, `workers()`, `missing_eof_marker()` on BGZF SAM | `backend()`, `workers()`, `missing_eof_marker()` |
| Structured header, dictionary and header editing | Yes, names can be read without a dictionary | Yes, includes binary dictionary entries |
| Borrowed view and owned encoded record | SamView, SamRecord | BamView, BamRecord |
| Decoded owner, storage reuse and full validation | Yes | Yes |
| Encoded read checks | Mandatory fields on read, auxiliary values deferred | Record framing and layout through QUAL on read, additional field checks deferred |
| FLAG, MAPQ, positions, mates, sequence and Phred scores | Yes | Yes |
| CIGAR, query/reference projection and aligned blocks | Yes, text operations | Yes, including long CIGAR via CG |
| Typed tags, arrays, raw tags and base modifications | Yes | Yes |
| Streaming CPU pileup | Yes, coordinate order required | Yes, coordinate order required |
| Retainable encoded and decoded batches | SamBatch and DecodedAlignmentBatch | BamBatch and DecodedAlignmentBatch |
| Native batch reuse | `stream.read_into(batch)` | Automatic window recycling on release |
| Zero-copy retained range | No | `batch.slice(start, count)` |
| Decode a native batch | `decode()` or `decode_into(dst)` | `decode()` or `decode_into(dst)` |

See [record lifetimes](../alignments/#choose-a-record-lifetime), [field validation](../alignments/#references-and-validation) and [pileup](../alignments/#stream-pileup-columns).

## Writing and indexing

| Capability | SAM | BAM |
| --- | --- | --- |
| Scoped output to path, borrowed file or memory | SamWriter | BamWriter |
| Header-aware `open_writer` | .sam, .sam.gz, .sam.bgz | .bam |
| Output encoding | Plain or BGZF, including .sam.gz | BGZF |
| Parallel CPU BGZF compression and levels 0–12 | Yes for BGZF | Yes |
| Logical `write(row)` and conversion between formats | Yes, subject to destination constraints | Yes, subject to destination constraints |
| Checked `write_raw(row)` | Preserves SAM fields and emits LF | Preserves the BAM body |
| Logical batch output | All three host batch types | All three host batch types |
| Native raw batch output | SamBatch, one LF per row | BamBatch, BamBatchView and DeviceBamBatch |
| Virtual offsets, seek and region queries | BGZF only, use `open_bgzf` | BGZF |
| Single region, region union, unmapped reads and reusable plans | Yes on seekable BGZF | Yes on seekable BGZF |
| Standalone BAI/CSI build, load, discover and write | Yes for BGZF SAM | Yes |
| Create a sidecar during output | BGZF path with `index=True` and `index_format` | Path output with `index=True` and `index_format` |
| Query directly into batches | Encoded or decoded | Encoded or decoded |

Index construction requires coordinate order and a matching reference dictionary. Plain SAM and ordinary gzip SAM are sequential. See [indexed reads](../alignments/#indexed-bgzf-sam-and-bam) and [writer options](../alignments/#write-alignments).

## GPU and transfer

| Capability | SAM | BAM |
| --- | --- | --- |
| Exported host batch representation | LF-terminated text and N + 1 Int64 offsets | Length-prefixed records and N + 1 Int64 offsets |
| Automatic asynchronous, double-buffered upload | Experiment only | `reader.device_batches(ctx)` with owned or reusable batches |
| GPU record framing | No | Optional `reader.device_batches(ctx, gpu_framing=True)` with local recovery |
| Device-native fields | Experimental SEQ scan only | Core fields, names, packed sequence, scores, CIGAR and auxiliary lookup |
| Typed device tag conversion | No | Integer scalars. Other payloads available as bytes |
| Gather by device row ID, including repeats | No | DeviceBamGather |
| Automatic asynchronous, double-buffered download into CPU writer | No | `writer.write_raw(batch, ctx)` or a context-bound output scope |
| Host-readable standalone download | No native batch | `batch.copy_to_host(ctx)` waits for completion |
| GPU BGZF decompression and compression | No public codec | nvCOMP experiments only, deferred |
| GPU-only parsing from compressed input | No public reader | Experiment only |

BGZF codecs run on the CPU. Record framing defaults to the CPU. GPU framing waits for the record count and complete byte extent before returning each batch. Same-stream device reuse is safe after submission. Flush before unordered reuse and check writer close for delayed errors. GPU measurements on this branch used NVIDIA hardware. The GPU framing and aggregation benchmarks cross-compiled for AMD gfx942. AMD runtime behavior remains unverified. The installed Mojo 1.3 compiler has no Intel GPU target. See [GPU input](../alignments/#stream-bam-to-the-gpu), [gather](../alignments/#gather-records-on-the-gpu) and [GPU output](../alignments/#write-a-device-batch-to-bam).

## Remaining work

- **SAM GPU staging.** On the 100,000-record synthetic input, moving just SEQ instead of the full text cut upload volume by 70%. End-to-end GC counting still took 40.79 ms versus 39.92 ms with CPU views. Test heavier workloads before selecting a public SAM device layout.
- **Portability.** Run the AMD binaries on compatible hardware. Intel execution needs compiler and runtime support. Cross-compilation alone cannot establish correctness or speed.
- **Device fields.** Extend typed BAM tag access where benchmarks justify it. GPU BGZF codecs remain deferred.

Sorting, filtering policies and application-specific reductions belong in consumers of the I/O APIs.
