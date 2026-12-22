# When the alignment readers reject a record

> Historical results with eager validation. See the [current reader contract
> and paired measurements](deferred-validation.md).

Of **41 BAM probes**, BlazeSeq rejected **28** that both HTSlib and noodles
returned on a native scan. Of those, **16** were still returned by all the
additional peer paths below. The corresponding counts for **25 SAM probes**
were **14** and **6**. Each probe isolates an input condition. The cases
include positive controls and were selected for differences in reader
behavior. Counts measure neither prevalence in real files nor specification
compliance.

[All 462 outcomes](validation-matrix.csv) · [Generated inputs and runner](validation_matrix.py) · [Cost of the checks](phase2-scan/README.md)

## API boundaries

| Path | Operation | What a successful read means here |
|---|---|---|
| BlazeSeq scan | [BamReader.next_view](../../../blazeseq/bam/reader.mojo) or SamReader.next_view | The reader ran [BAM decode](../../../blazeseq/bam/decode.mojo) or [SAM scan](../../../blazeseq/sam/scan.mojo) before returning a borrowed view. |
| BlazeSeq full | read_into(DecodedAlignment) | Same validation followed by owner replacement. All cases matched the view result. |
| HTSlib scan | [sam_read1](../readers/hts.cpp) | One bam1_t returned. The library may repair or normalize fields. |
| HTSlib aux | sam_read1 followed by bam_aux_first and bam_aux_next through ENOENT | Traversed auxiliary payload boundaries. A direct lookup such as bam_aux_get can check more, including a trailing NUL for the requested string. |
| noodles scan | [read_record](../readers/src/bin/suite.rs) | Reused a packed Record. For BAM, verified the 32-byte core and space through the end of QUAL. For SAM, found mandatory field boundaries. |
| noodles access | read_record followed by field access | Resolved both references against the header, read scalars, traversed CIGAR, bases, qualities and tags, and converted each tag value including array elements. No duplicate set or cross-field check in the driver. |
| noodles full | read_record_buf | Built RecordBuf directly. This path can differ from accessing all fields of Record. |

The HTSlib tests use native calls only. The timing suite's C++ decoded
adapter and all SAM formatters are outside these probes. A CSV `read` means
one record was returned and the process exited successfully. `warn` also
emitted a diagnostic. `reject` is a reader or accessor error. A signal,
panic, timeout or wrong record count fails the probe.

## BAM

All rows in this table were **rejected by BlazeSeq**. "Read" means the
specific example was accepted by that path, including any earlier stages.

| Condition | HTS scan | HTS aux | noodles scan | noodles access | noodles full |
|---|---|---|---|---|---|
| One extra byte between DEFLATE payload and trailer | Read | Read | Read | Read | Read |
| Empty QNAME, embedded NUL, space or @ | Read | Read | Read | Read | Read |
| Score 94 or mixed 0xff and ordinary scores in either order | Read | Read | Read | Read | Read |
| Nonempty CIGAR and sequence disagree on an unmapped read | Read | Read | Read | Read | Read |
| Empty CG:B,I on a 2S2N placeholder | Read | Read | Read | Read | Read |
| Invalid first or second tag byte, A containing space, odd, nonhex or lowercase H | Read | Read | Read | Read | Read |
| POS or PNEXT below −1, or extra invalid opcode after a valid 2M | Read | Read | Read | Reject | Reject |
| Missing QNAME NUL, duplicate tag, or wrong CG type on a placeholder | Read | Read | Read | Read | Reject |
| Two trailing tag bytes or unterminated Z | Read | Read | Read | Reject | Reject |
| Unknown type, short integer, unknown B subtype or short array | Read | Reject | Read | Reject | Reject |
| CIGAR and sequence disagree on an ordinary mapped read | Reject | Reject | Read | Read | Read |
| Positive reference or mate ID beyond the dictionary | Reject | Reject | Read | Reject | Read |
| Reference ID below −1 | Reject | Reject | Read | Reject | Reject |
| Text and binary reference lengths disagree | Read | Read | Reject | Reject | Reject |
| Partial body, layout runs past QUAL storage, or CRC mismatch | Reject | Reject | Reject | Reject | Reject |

Three details matter for comparing algorithms.

- HTSlib 1.25 `sam.c` checks record shape in `bam_read1`, attempts
  `fixup_missing_qname_nul`, and can inspect CG via `bam_tag2cigar`.
  The ordinary CIGAR query-length check requires a mapped read with
  sequence, CIGAR and no CG conversion. `sam_read1_bam` checks both IDs
  against the header. HTSlib can reject a bad opcode indirectly if it
  changes the length test. The test deliberately preserves the query length.
- In noodles-bam 0.101.0, `src/io/reader/record.rs::validate` computes
  the minimum body length. `src/record/codec/decoder.rs::decode` parses
  fields for RecordBuf. It does not resolve positive reference IDs against
  the supplied header. Calling `Record::reference_sequence` does.
  `decoder/quality_scores.rs` recognizes an all-0xff field as missing
  and retains mixed values as scores.
- BlazeSeq checks [tag names and duplicates](../../../blazeseq/alignment/tags.mojo)
  before publishing the view, even when the caller only counts records.
  Names match `[A-Za-z][A-Za-z0-9]`. H must contain an even number of
  uppercase hex digits. A must be one byte in 33–126. It verifies all
  scores are 0–93 or all are 255. Its
  [BGZF decoder](../../../blazeseq/io/bgzf_backend.mojo) checks compressed
  consumption as well as output size and checksum.

All paths read the all-missing quality control, 2M0I, and a Z string with
a 0x01 byte. Missing terminal BGZF EOF was accepted by all three, with a
warning from HTSlib. BlazeSeq exposes `missing_eof_marker()` separately.

## SAM

| Condition | BlazeSeq | HTS scan | noodles scan | noodles access | noodles full |
|---|---|---|---|---|---|
| Space or @ in QNAME, A1 as SEQ, invalid key in either position or space as A | Reject | Read | Read | Read | Read |
| Unknown reference or mate with @SQ present | Reject | Warn | Read | Reject | Reject |
| Duplicate key, invalid or lowercase H digits | Reject | Read | Read | Read | Reject |
| Nonnumeric i or f, or B:C value 256 | Reject | Read | Read | Reject | Reject |
| FLAG or MAPQ overflow, unknown CIGAR op, or space in QUAL | Reject | Reject | Read | Reject | Reject |
| Odd H length or QUAL shorter than SEQ | Reject | Reject | Read | Read | Reject |
| CIGAR and SEQ lengths disagree | Reject | Reject | Read | Read | Read |
| Empty QNAME | Reject | Warn | Reject | Reject | Reject |
| Trailing tab | Reject | Read | Reject | Reject | Read |
| Control byte 0x01 inside Z | Read | Read | Read | Read | Reject |

HTSlib's SAM parser can normalize unknown references to unmapped. SAM
parsing and BAM binary field validation therefore need separate comparisons.
The Z example is a concrete gap in BlazeSeq's text validation.

## Reproduction

Use the [suite setup](README.md) with HTSlib 1.25, noodles-bam 0.101.0,
noodles-sam 0.96.0 and noodles-bgzf 0.55.0. The source inspection used
the local HTSlib release and [locked crates](../readers/Cargo.lock).

```bash
pixi run alignment-build
LD_LIBRARY_PATH="$PWD/.pixi/envs/default/lib" pixi run alignment-validation
```

The runner writes `.pixi/alignment-suite/validation-matrix.csv`. Each
case is one record in a fresh file. The BAM generator rebuilds BGZF sizes
and checksums for field mutations. No reader is used to write the fixtures.
