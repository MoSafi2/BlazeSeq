---
title: SAM and BAM support matrix
description: Compare the public Mojo readers, writers, indexes and GPU batch APIs, and identify the remaining gaps.
---

Both formats support record-level I/O, conversion, pileup and indexed queries on BGZF input. **BAM has the native batch and GPU APIs.** SAM currently uses the record interface. The tables describe this branch's public Mojo API. “Experiment” means code in the benchmark directory only.

## Reading and records

| Capability | SAM | BAM |
| --- | --- | --- |
| Open a file | `SamReader(path)` for plain or gzip text | `BamReader(path)` for BGZF |
| Inject a byte source | `SamReader(source)` for decoded text | `BamReader(source)` for BGZF or `decoded=source` for raw BAM |
| Parallel BGZF decode, libdeflate or zlib | `SamReader.open_bgzf(path, workers=…)` | `BamReader(path, workers=…)` |
| Reader-level BGZF backend, workers and missing EOF marker | No direct accessors on SamReader | `backend()`, `workers()`, `missing_eof_marker()` |
| Structured header, dictionary and header editing | Yes, names can be read without a dictionary | Yes, includes binary dictionary entries |
| Borrowed view and owned encoded record | SamView, SamRecord | BamView, BamRecord |
| Decoded owner, storage reuse and full validation | Yes | Yes |
| Encoded read checks | Mandatory fields on read, auxiliary values deferred | Record framing and layout through QUAL on read, additional field checks deferred |
| FLAG, MAPQ, positions, mates, sequence and Phred scores | Yes | Yes |
| CIGAR, query/reference projection and aligned blocks | Yes, text operations | Yes, including long CIGAR via CG |
| Typed tags, arrays, raw tags and base modifications | Yes | Yes |
| Streaming CPU pileup | Yes, coordinate order required | Yes, coordinate order required |
| Retainable encoded and decoded batches | No | `batches()` and `batches[decoded=True]()` |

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
| Native raw batch output | No | AlignmentBatch, BamBatchView and DeviceBamBatch |
| Virtual offsets, seek and region queries | BGZF only, use `open_bgzf` | BGZF |
| Single region, region union, unmapped reads and reusable plans | Yes on seekable BGZF | Yes on seekable BGZF |
| Standalone BAI/CSI build, load, discover and write | Yes for BGZF SAM | Yes |
| Create a sidecar during output | No, build separately after BGZF output | Path output with `index=True` and `index_format` |
| Query directly into batches | No | No, use record cursors |

Index construction requires coordinate order and a matching reference dictionary. Plain SAM and ordinary gzip SAM are sequential. See [indexed reads](../alignments/#indexed-bgzf-sam-and-bam) and [writer options](../alignments/#write-alignments).

## GPU and transfer

| Capability | SAM | BAM |
| --- | --- | --- |
| Native host batch representation | No | Length-prefixed records and N + 1 Int64 offsets |
| Automatic asynchronous, double-buffered upload | No | `reader.device_batches(ctx)` with owned or reusable batches |
| Device-native fields | No | Core fields, names, packed sequence, scores, CIGAR and auxiliary lookup |
| Typed device tag conversion | No | Integer scalars. Other payloads available as bytes |
| Gather by device row ID, including repeats | No | DeviceBamGather |
| Automatic asynchronous, double-buffered download into CPU writer | No | `writer.write_raw(batch, ctx)` or a context-bound output scope |
| Host-readable standalone download | No native batch | `batch.copy_to_host(ctx)` waits for completion |
| GPU BGZF decompression and compression | No public codec | nvCOMP experiments only, deferred |
| GPU-only parsing from compressed input | No public reader | Experiment only |

The public BAM pipeline uses CPU BGZF codecs and CPU record framing. Same-stream device reuse is safe after submission. Flush before unordered reuse and check writer close for delayed errors. GPU measurements on this branch used NVIDIA hardware. AMD and Intel runtime behavior remains unverified. See [GPU input](../alignments/#stream-bam-to-the-gpu), [gather](../alignments/#gather-records-on-the-gpu) and [GPU output](../alignments/#write-a-device-batch-to-bam).

## Remaining work

Suggested order for closing the I/O gaps, subject to workload benchmarks.

1. **SAM batch parity.** Add retainable encoded text batches, decoded batches and checked raw batch output. Specify newline handling and split-line carry before designing a device layout.
2. **BGZF SAM parity.** Expose decoder and EOF information on the reader and support index creation during coordinate-ordered BGZF SAM output. Check sidecar interoperability against external tools.
3. **Batch queries.** Expose bounded query results for both formats while preserving file order and region-union semantics.
4. **GPU coverage.** Test the existing BAM pipeline on other supported runtimes. Measure SAM text staging and device field access before committing to a SAM GPU API. Extend typed tag access where benchmarks justify it.

GPU codecs remain deferred. Sorting, filtering policies and application-specific reductions belong in consumers of the I/O APIs.
