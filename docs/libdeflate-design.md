# Prefer libdeflate for bounded gzip members

BlazeSeq now uses libdeflate by default for BAM and explicit BGZF readers.
The [real-file benchmark](../benchmark/alignments/README.md) compares both
backends with the corresponding samtools and HTSlib builds. Automatic
routing of compressed text remains a separate proposal.

## Backend selection

| Input | Default | Reason |
| --- | --- | --- |
| BAM via `BamReader`, or any explicit `BgzfReader` | libdeflate, with zlib fallback at construction | BGZF supplies the full member length and bounds decoded output to 64 KiB. |
| BGZF text via a path, including SAM and FASTQ | In a second step, recognize BGZF by content on the serial gzip path and dispatch complete members to the same decoder. | File extensions cannot distinguish ordinary gzip from BGZF. |
| Plain input | Existing pass-through | No codec or library lookup is needed. |
| Ordinary gzip, including concatenated gzip and pipes | Existing streaming zlib, or rapidgzip for eligible parallel reads | A single member can span the whole file. Its trailer does not provide a safe allocation bound. |
| Streaming gzip output | Existing `GzipEncoder` | Preserve incremental writes, flush and completion semantics. |

Prefer libdeflate whenever a complete member and a bounded destination are
available. Do not buffer an entire gzip file or speculate on arbitrary chunks.
Preserve existing explicit parallel settings. A libdeflate call uses one thread.
Parallel BGZF would require separate contexts per worker, a bounded queue and
ordered delivery, and is outside this change. Alignment writers remain deferred.

## Implemented BGZF path

`blazeseq/io/bgzf.mojo` owns the extra-field parser, block bounds,
compressed offsets, EOF policy and sticky failure state. Both BAM
constructors and `BgzfReader` take a keyword-only `backend`. Call
`backend()` to inspect the resolved choice.

`blazeseq/io/bgzf_backend.mojo` selects a decoder before reading input.
Explicit zlib skips library discovery. Automatic selection falls back only
on load or symbol errors. Explicit libdeflate reports those errors.
A null allocation fails construction. The movable owner keeps the library
loaded through cleanup and reuses a single decompressor. The variant
constructs only the selected engine.

For each complete block the [libdeflate gzip API](https://github.com/ebiggers/libdeflate/blob/master/libdeflate.h)
receives exactly BSIZE + 1 input bytes and 65,536 bytes of output space.
The zlib path has one spare byte for trailer processing. The reader checks
ISIZE before decoding, requires full compressed consumption and exact
decoded size, and publishes output only after the wrapper verifies the
trailer. A later corrupt block cannot invalidate a previously returned
record. Both decoders preserve the same compressed offset in errors.

## Packaging and text input

Pixi and the rattler recipe declare libdeflate directly. The Linux x86-64
build was exercised with both codecs. The locked Linux ARM64 and macOS
ARM64 packages were inspected for library names and the allocation,
extended gzip and free symbols. These platforms still need native execution.

For automatic text routing, probe without consuming bytes or seeking. Share
the BGZF extra-field parser. At each gzip member boundary retain the entire
prefix for the selected decoder, including on short reads. Ordinary members
must still stream, even after a BGZF member. A claimed BGZF member with
invalid framing must fail. Preserve the existing rapidgzip path when parallel
reading is requested. Implement this separately from BAM to avoid changing
the behavior of all gzip inputs at once. Until then, explicit BGZF text
readers can inject a `BgzfReader` as their byte source.

## Acceptance checks

- Exercise forced zlib and forced libdeflate on identical BGZF and BAM fixtures.
  Verify automatic selection with and without a loadable library, missing
  symbols, moved readers and cleanup on failed construction.
- Cover empty, full-size and split members, extra subfields, CRC and ISIZE
  corruption, trailing bytes inside BSIZE, truncation, long CIGARs and
  preservation of earlier records. Check failure locations and EOF behavior.
- For text routing test plain, ordinary gzip, BGZF, mixed member streams,
  nonseekable sources, one-byte reads and explicit parallel settings.
- Compare decompressed hashes and mandatory fields against independent gzip
  and samtools output. Use `tests/bam/compare.mojo` for alignment parity.
  Verify auxiliary bytes separately.
- Benchmark BGZF drain and checked BAM filtering separately. Pin one core,
  alternate backends, report library versions, medians, ranges and counts.
  Include samtools with libdeflate and zlib. Confirm the selected backend
  before timing. Require a reproducible gain on real BAM and unchanged
  correctness before making automatic selection the default.

## Original feasibility check

An out-of-tree probe on Linux x86-64 used libdeflate 1.23 and one reused
decompressor on [HG00096 chromosome 11](https://1000genomes.s3.amazonaws.com/phase3/data/HG00096/alignment/HG00096.chrom11.ILLUMINA.bwa.GBR.low_coverage.20120522.bam).
All 35,600 members, including one empty member, passed consumption and length
checks. The 2,326,684,145 decoded bytes matched `gzip -dc` with SHA-256
`3c3d7f5b565883d9c85f084bb2496d1c36d205291554f50143e04bf10d53b9b2`.
A changed CRC failed and an appended byte was excluded from the consumed
count. The [integrated benchmark](../benchmark/alignments/README.md)
uses libdeflate 1.27 and adds HG00097 chromosome 20.
