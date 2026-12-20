# Prefer libdeflate for bounded gzip members

Status: proposed for the Mojo readers after PR #38. The current BAM reader
uses zlib. This design keeps the public alignment types and sequential read
semantics intact.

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

## First implementation

1. Keep the existing BGZF framing code in `blazeseq/io/bgzf.mojo`. It owns
   header validation, extra subfields, BC/BSIZE, compressed offsets, empty
   members, the EOF marker policy and error state. Replace only the member
   inflation inside `_decode` with a private decoder. Both backends receive the
   same complete gzip member and reusable output buffer.
2. Add a keyword-only `backend` to both BAM constructors and `BgzfReader`.
   Use a BGZF-specific choice of `.auto`, `.libdeflate` or `.zlib`. Default to
   `.auto`. Expose the resolved selection through `backend()` for tests and
   benchmarks. Leave the existing output `Compression` choice independent.
3. Resolve the backend once per reader before consuming input. In automatic
   mode an absent library or missing required symbol selects zlib. Explicit
   libdeflate mode reports the missing dependency. Explicit zlib skips probing.
   Treat a null allocation as an initialization error. Never retry malformed
   input with a different codec.
4. Bind the [libdeflate C API](https://github.com/ebiggers/libdeflate/blob/master/libdeflate.h)
   through a private movable owner. Keep the dynamic library loaded until
   after freeing the decompressor. Resolve allocation, gzip decompression and
   free symbols before allocating. Reuse one context per reader, including
   across empty members. Use C-compatible pointer and size_t arguments and
   an integer result code. Avoid allocating a zlib engine on the fast path.
5. Call `libdeflate_gzip_decompress_ex` once per member, passing exactly
   BSIZE + 1 input bytes and 65,536 bytes of available output. The gzip wrapper
   checks the trailer. Require success, exact compressed consumption and
   produced bytes equal to ISIZE. Reject ISIZE above 65,536 before decoding.
   Keep the spare output byte that the existing zlib path needs. Publish no
   bytes on failure and retain the current compressed-offset diagnostic.
   The consumed count matters because the API can stop after one member.
6. Keep the existing checked reader behavior. A corrupt later member must
   not discard a preceding complete record. A failed read leaves an existing
   owned record intact and makes subsequent reads fail. A record may cross
   any number of member boundaries.

## Packaging and text input

Declare libdeflate directly in the Pixi workspace, package runtime dependencies
and rattler recipe. Refresh the lockfile for Linux x86-64, Linux ARM64 and
macOS ARM64. Its presence in some locked environments does not guarantee
availability in the default environment. Verify shared-library names and
symbol resolution from the installed packages on each platform. Keep zlib
available for streaming and for source users without libdeflate. Keep the
Python wheel surface unchanged.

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

## Feasibility check

An out-of-tree probe on Linux x86-64 used libdeflate 1.23 and one reused
decompressor on [HG00096 chromosome 11](https://1000genomes.s3.amazonaws.com/phase3/data/HG00096/alignment/HG00096.chrom11.ILLUMINA.bwa.GBR.low_coverage.20120522.bam).
All 35,600 members, including one empty member, passed consumption and length
checks. The 2,326,684,145 decoded bytes matched `gzip -dc` with SHA-256
`3c3d7f5b565883d9c85f084bb2496d1c36d205291554f50143e04bf10d53b9b2`.
A changed CRC failed and an appended byte was excluded from the consumed
count. This verifies the C API on that input. Mojo integration performance
remains to be measured.
