from blazeseq.fastq.storage import Store
from std.hash.hasher import default_hasher, Hasher
from blazeseq.fastq.quality_schema import (
    QualitySchema,
    generic_schema,
    _SOLEXA_PHRED,
)
from blazeseq.byte_string import BString
from blazeseq.fasta.definition import Definition
from blazeseq.utils import _check_ascii, _strip_spaces
from blazeseq.errors import (
    ValidationError,
    FastxErrorCode,
    format_validation_error_from_code,
)
from blazeseq.CONSTS import simd_width
from std.collections.string import StringSpan, String
from blazeseq.io.writers import Writer


struct Validator(Copyable):
    """
    Validator for optional ASCII and quality checks on FASTQ records.

    Structure (@, +, seq/qual length) is validated in the parser hot loop; this
    validator only runs optional ASCII and quality-range checks when enabled via
    compile-time flags (check_ascii, check_quality). Used by FastqReader when those flags
    are True; can also be used standalone on FastqRecord or FastqView.

    Attributes:
        check_ascii: If True, validate() requires all record bytes to be ASCII.
        check_quality: If True, validate() checks quality bytes against quality_schema.
        quality_schema: Bounds (LOWER, UPPER) and OFFSET for quality validation.
    """

    var check_ascii: Bool
    """Whether validation checks for non-ASCII bytes."""
    var check_quality: Bool
    """Whether validation checks quality bytes against the schema."""
    var quality_schema: QualitySchema
    """Encoding used to validate the quality range."""

    def __init__(
        out self,
        check_ascii: Bool,
        check_quality: Bool,
        quality_schema: QualitySchema,
    ):
        """Initialize Validator with ASCII/quality flags and quality schema.

        Args:
            check_ascii: If True, validate() will reject non-ASCII bytes in records.
            check_quality: If True, validate() will check quality bytes against schema.
            quality_schema: Schema used for quality validation (e.g. from `_parse_schema`).
        """
        self.check_ascii = check_ascii
        self.check_quality = check_quality
        self.quality_schema = quality_schema.copy()

    def id_snippet(self, record: FastqRecord) -> String:
        """Extract id snippet from record for error messages."""
        var snippet = String(capacity_bytes=100)
        var id_str = record.id()
        if id_str.byte_length() > 0:
            snippet += String(id_str)
            if snippet.byte_length() > 100:
                var truncated = String(snippet[byte=0:97])
                snippet = truncated + "..."
        return snippet

    def id_snippet(self, record: FastqView) -> String:
        """Extract id snippet from FastqView for error messages."""
        var snippet = String(capacity_bytes=100)
        var id_str = record.id()
        if id_str.byte_length() > 0:
            snippet += String(id_str)
            if snippet.byte_length() > 100:
                var truncated = String(snippet[byte=0:97])
                snippet = truncated + "..."
        return snippet

    @inline(.always)
    def _validate_quality_range(self, record: FastqView) -> FastxErrorCode:
        """Validate each quality byte is within schema LOWER..UPPER. Returns OK or QUALITY_OUT_OF_RANGE.
        """
        var quality = record._quality_bytes()
        var ptr = quality.unsafe_ptr()
        var n = len(quality)

        var lower = UInt8(self.quality_schema.LOWER)
        var span = UInt8(self.quality_schema.UPPER - self.quality_schema.LOWER)

        var lower_v = SIMD[.uint8, simd_width](lower)
        var span_v = SIMD[.uint8, simd_width](span)

        var i = 0
        while i + simd_width <= n:
            var chunk = ptr.unsafe_load[width=simd_width](i)
            var mask = (chunk - lower_v).gt(
                span_v
            )  # Unsigned unsaturated substraction wraps on underflow.
            if mask.reduce_or():
                return FastxErrorCode.QUALITY_OUT_OF_RANGE
            i += simd_width

        while i < n:
            if (ptr[unsafe_offset=i] - lower) > span:
                return FastxErrorCode.QUALITY_OUT_OF_RANGE
            i += 1

        return FastxErrorCode.OK

    @inline(.always)
    def _validate_ascii(self, record: FastqView) -> FastxErrorCode:
        """Validate all record lines contain only ASCII bytes. Returns OK or ASCII_INVALID.
        """
        var c = _check_ascii(record._id_bytes())
        if c != FastxErrorCode.OK:
            return c
        c = _check_ascii(record._sequence_bytes())
        if c != FastxErrorCode.OK:
            return c
        return _check_ascii(record._quality_bytes())

    @inline(.always)
    def _validate_quality_range(self, record: FastqRecord) -> FastxErrorCode:
        return self._validate_quality_range(record.view())

    def _validate_ascii(self, record: FastqRecord) -> FastxErrorCode:
        return self._validate_ascii(record.view())

    def _validate(self, record: FastqView) -> FastxErrorCode:
        """Run configured validations; returns error code. Used by parser hot path.
        """
        if self.check_ascii:
            var code = self._validate_ascii(record)
            if code != FastxErrorCode.OK:
                return code
        if self.check_quality:
            return self._validate_quality_range(record)
        return FastxErrorCode.OK

    @inline(.always)
    def _validate(self, record: FastqRecord) -> FastxErrorCode:
        """Run configured validations; returns error code. Used by parser hot path.
        """
        if self.check_ascii:
            var code = self._validate_ascii(record)
            if code != FastxErrorCode.OK:
                return code
        if self.check_quality:
            return self._validate_quality_range(record)
        return FastxErrorCode.OK

    def validate(
        self, record: FastqRecord, record_number: Int = 0, line_number: Int = 0
    ) raises:
        """Run configured validations (ASCII and/or quality) for a parsed FASTQ record.

        Structure is validated in the parser hot loop; here only check_ascii and
        check_quality are applied when enabled.

        Args:
            record: The FastqRecord to validate.
            record_number: Optional 1-indexed record number for error context (0 if unknown).
            line_number: Optional 1-indexed line number for error context (0 if unknown).
        """
        var code = self._validate(record)
        if code != FastxErrorCode.OK:
            raise Error(
                format_validation_error_from_code(
                    code, record_number, "", self.id_snippet(record)
                )
            )

    def validate(
        self, record: FastqView, record_number: Int = 0, line_number: Int = 0
    ) raises:
        """Run configured validations (ASCII and/or quality) for a parsed FASTQ record.

        Structure is validated in the parser hot loop; here only check_ascii and
        check_quality are applied when enabled.

        Args:
            record: The FastqView to validate.
            record_number: Optional 1-indexed record number for error context (0 if unknown).
            line_number: Optional 1-indexed line number for error context (0 if unknown).
        """
        var code = self._validate(record)
        if code != FastxErrorCode.OK:
            raise Error(
                format_validation_error_from_code(
                    code, record_number, "", self.id_snippet(record)
                )
            )


# Add minimal internal validation, id start and length of quality and sequence.
struct FastqRecord(
    Copyable,
    Equatable,
    Hashable,
    Movable,
    Sized,
    Writable,
):
    """A single FASTQ record (four lines: @id, sequence, +, quality).

    Owned representation; safe to store in collections and reuse. Use `FastqView`
    for zero-copy parsing when consuming immediately. The plus line is emitted as "+"
    when writing; only id, sequence, and quality are stored. `phred_offset` is the
    Phred offset (33 or 64) used to decode quality scores.

    Attributes:
        id: Read identifier (id line content after the '@'; stored without leading '@').
        sequence: Sequence line.
        quality: Quality line (same length as sequence).
        phred_offset: Phred offset for `phred_scores()` (e.g. 33 for Sanger).

    Example:
        ```mojo
        from blazeseq import FastqRecord
        from blazeseq.fastq.quality_schema import generic_schema
        var rec = FastqRecord("read1", "ACGT", "IIII", generic_schema)
        print(rec.id())
        print(rec.phred_scores())
        ```
    """

    var _data: Store[Byte]
    var _id_end: Int
    var _seq_end: Int
    var _phred_offset: Int8
    var _is_solexa: Bool

    def __init__(out self):
        """Create an empty record for reuse with read_into()."""
        self._data = Store[Byte](0)
        self._id_end = 0
        self._seq_end = 0
        self._phred_offset = 33
        self._is_solexa = False

    def __init__(
        out self,
        id: String,
        sequence: String,
        quality: String,
        schema: QualitySchema = generic_schema,
    ) raises:
        """Copy the identifier, sequence and encoded quality strings using
        the supplied quality schema.
        """
        self = Self(
            id.as_bytes(),
            sequence.as_bytes(),
            quality.as_bytes(),
            Int8(schema.OFFSET),
        )
        self._is_solexa = schema.is_solexa

    def __init__(
        out self,
        id: Span[Byte, _],
        sequence: Span[Byte, _],
        quality: Span[Byte, _],
        phred_offset: Int8 = 33,
    ):
        """Copy three byte spans with an explicit Phred offset. The default
        is Phred+33.
        """
        self._data = Store[Byte]._pack(id, sequence, quality)
        self._id_end = len(id)
        self._seq_end = len(id) + len(sequence)
        self._phred_offset = phred_offset
        self._is_solexa = False

    def __init__(out self, fast_str: String) raises:
        """Parse one four-line FASTQ string including its @ and + markers."""
        var seqs = fast_str.strip().split("\n")
        if len(seqs) != 4:
            raise Error("Sequence does not seem to be valid")
        # A complete FASTQ string includes the header marker. The field
        # constructors and reader store just the ID, which may itself start with @.
        var header = seqs[0].strip()
        var start = 1 if header.startswith("@") else 0
        self = Self(
            String(header[byte=start:]),
            String(seqs[1].strip()),
            String(seqs[3].strip()),
        )

    def __init__(
        out self,
        var id: BString,
        var sequence: BString,
        var quality: BString,
        phred_offset: Int8,
    ):
        """Pack the supplied byte strings with the specified Phred offset."""
        self = Self(
            id.as_span(), sequence.as_span(), quality.as_span(), phred_offset
        )

    def __init__(out self, row: FastqView):
        """Copy a borrowed row before advancing its reader or reusing its
        batch.
        """
        self = Self(
            row._id_bytes().as_imm(),
            row._sequence_bytes().as_imm(),
            row._quality_bytes().as_imm(),
            Int8(row._phred_offset),
        )
        self._is_solexa = row._is_solexa

    def replace(mut self, row: FastqView):
        """Copy a view into this record, reusing allocated storage where
        possible.
        """
        var id = row._id_bytes()
        var sequence = row._sequence_bytes()
        var quality = row._quality_bytes()
        self._data.used = 0
        self._data.reserve(len(id) + len(sequence) + len(quality))
        self._data.extend(id)
        self._id_end = self._data.used
        self._data.extend(sequence)
        self._seq_end = self._data.used
        self._data.extend(quality)
        self._phred_offset = Int8(row._phred_offset)
        self._is_solexa = row._is_solexa

    def view(self) -> FastqView[origin=type_of(self._data.span()).origin]:
        """Borrow this record’s fields without copying. Finish using the view
        before replacing the record.
        """
        var data = self._data.span()
        var row = FastqView(
            data[: self._id_end],
            data[self._id_end : self._seq_end],
            data[self._seq_end :],
            UInt8(self._phred_offset),
        )
        row._is_solexa = self._is_solexa
        return row

    def sequence(self) -> type_of(self.view().sequence()):
        """Borrow the sequence text without line endings."""
        return self.view().sequence()

    def quality(self) -> type_of(self.view().quality()):
        """Borrow encoded quality characters. Use phred_scores() for numeric
        values.
        """
        return self.view().quality()

    def id(self) -> type_of(self.view().id()):
        """Borrow the identifier line without the @ marker."""
        return self.view().id()

    def phred_scores(self) raises -> List[Byte]:
        """Allocate numeric scores using the record’s encoding, converting
        Solexa scores to Phred when needed.
        """
        return self.view().phred_scores()

    def phred_scores(self, offset: UInt8) raises -> List[Byte]:
        """Subtract the supplied ASCII offset instead of using the stored
        encoding. A byte below the offset raises an error.
        """
        return self.view().phred_scores(offset)

    def definition(ref self) -> Definition:
        """Return Id and optional Description parsed from the id line (first token vs rest).
        """
        var id_str = self.id()
        var parts = id_str.split(" ")
        var id = parts[0].strip()
        var id_ascii = BString(id)
        if len(parts) > 1:
            var description = BString()
            for part in parts[1:]:
                description.extend(part.as_bytes())
            description = BString(_strip_spaces(description.as_span()))
            return Definition(Id=id_ascii^, Description=description^)
        return Definition(Id=id_ascii^, Description=None)

    @inline(.always)
    def byte_len(self) -> Int:
        """Count serialized FASTQ bytes, including markers and line endings."""
        return self._data.used + 6

    def write[w: Writer](self, mut writer: w):
        """Write the record in four-line FASTQ form."""
        self.view().write(writer)

    def write_to[w: Writer](self, mut writer: w):
        """Write the record in four-line FASTQ form."""
        self.write(writer)

    def __len__(self) -> Int:
        """Count sequence bases, excluding the identifier and quality line."""
        return self._seq_end - self._id_end

    def __hash__[H: Hasher](self, mut hasher: H):
        """Hash only sequence bytes to match sequence-based equality."""
        hasher.update(self.view()._sequence_bytes())

    def __eq__(self, other: Self) -> Bool:
        """Compare sequence bytes only. Identifiers and qualities are ignored.
        Hashing follows the same rule.

        ```mojo
        from blazeseq import FastqRecord

        var a = FastqRecord("one", "AC", "II")
        var b = FastqRecord("two", "AC", "!!")
        print(a == b)  # True
        ```
        """
        return self.sequence() == other.sequence()

    def __ne__(self, other: Self) -> Bool:
        """Test whether the sequence bytes differ."""
        return not self.__eq__(other)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Write the complete four-line FASTQ record for display."""
        writer.write(self.__repr__())

    def __repr__(self) -> String:
        """Return the four-line FASTQ record as a string."""
        var string = String()
        self.write_to(string)
        return string


@fieldwise_init
struct _Ranges(TrivialRegisterPassable):
    var sequence: UInt32
    var quality: UInt32
    var bases: UInt32


@align(64)
struct FastqView[mut: Bool, //, origin: Origin[mut=mut]](
    Deinitable, Movable, Sized, TrivialRegisterPassable, Writable
):
    """Zero-copy reference to a FASTQ record inside the parser's buffer.

    Lifetime: Valid only until the next parser read or buffer mutation. Do not
    store in collections (e.g. `List`); consume or copy to `FastqRecord` promptly.
    Not thread-safe. Use for maximum parsing throughput when processing
    immediately; use `FastqRecord` when you need to store or reuse records.

    Attributes:
        id, sequence, quality: Spans into the parser buffer (id is identifier without leading '@').
        phred_offset: Phred offset (33 or 64) for quality decoding.

    Example:
        ```mojo
        from blazeseq import FastqReader, FileReader
        from std.pathlib import Path
        var parser = FastqReader[FileReader](FileReader(Path("data.fastq")), "generic")
        for view in parser.views():
            _ = view.id()
            _ = view.sequence()
        ```
    """

    comptime _Span = Span[Byte, Self.origin]

    # Reader rows borrow one record. A positive sequence start distinguishes
    # them from independent fields supplied by batches and the public constructor.
    var _data: Self._Span
    var _seq_column: Self._Span
    var _qual_column: Self._Span
    var _ranges: _Ranges
    var _phred_offset: UInt8
    var _is_solexa: Bool

    def __init__(
        out self,
        id: Span[Byte, Self.origin],
        sequence: Span[Byte, Self.origin],
        quality: Span[Byte, Self.origin],
        phred_offset: UInt8 = 33,
    ):
        """Borrow identifier, sequence and quality bytes. Supply the ASCII
        score offset if the input uses Phred+64.
        """
        self._data = id
        self._seq_column = sequence
        self._qual_column = quality
        self._ranges = _Ranges(0, 0, 0)
        self._phred_offset = phred_offset
        self._is_solexa = False

    @inline(.always)
    def _id_bytes(self) -> Self._Span:
        if self._ranges.sequence != 0:
            return _strip_spaces(self._data[1 : Int(self._ranges.sequence) - 1])
        return self._data

    @inline(.always)
    def _sequence_bytes(self) -> Self._Span:
        if self._ranges.sequence != 0:
            var r = self._ranges
            var start = Int(r.sequence)
            return self._data[start : start + Int(r.bases)]
        return self._seq_column

    @inline(.always)
    def _quality_bytes(self) -> Self._Span:
        if self._ranges.sequence != 0:
            var r = self._ranges
            var start = Int(r.quality)
            return self._data[start : start + Int(r.bases)]
        return self._qual_column

    @inline(.always)
    def sequence(self) -> StringSpan[origin=Self.origin]:
        """Return the sequence line as a string slice (valid only while ref is valid).
        """
        return StringSpan[origin=Self.origin](
            unsafe_from_utf8=self._sequence_bytes()
        )

    @inline(.always)
    def quality(self) -> StringSpan[origin=Self.origin]:
        """Return the quality line as a string slice (valid only while ref is valid).
        """
        return StringSpan[origin=Self.origin](
            unsafe_from_utf8=self._quality_bytes()
        )

    @inline(.always)
    def id(self) -> StringSpan[origin=Self.origin]:
        """Return the read identifier (id without leading '@') as a string slice (valid only while ref is valid).
        """
        return StringSpan[origin=Self.origin](unsafe_from_utf8=self._id_bytes())

    def definition(self) -> Definition:
        """Return Id and optional Description parsed from the id line (first token vs rest).
        """
        var id_str = self.id()
        var parts = id_str.split(" ")
        var id = parts[0].strip()
        var id_ascii = BString(id)
        if len(parts) > 1:
            var description = BString()
            for part in parts[1:]:
                description.extend(part.as_bytes())
            description = BString(_strip_spaces(description.as_span()))
            return Definition(Id=id_ascii^, Description=description^)
        return Definition(Id=id_ascii^, Description=None)

    @inline(.always)
    def __len__(self) -> Int:
        """Return the sequence length (number of bases)."""
        return Int(self._ranges.bases) if self._ranges.sequence else len(
            self._seq_column
        )

    @inline(.always)
    def byte_len(self) -> Int:
        """Return total byte length when written in four-line FASTQ form."""
        return (
            6
            + len(self._id_bytes())
            + len(self)
            + (len(self) if self._ranges.sequence else len(self._qual_column))
        )

    @inline(.always)
    def phred_scores(self) raises -> List[Byte]:
        """Decode Phred scores, converting Solexa log odds only on request."""
        if not self._is_solexa:
            return self.phred_scores(self._phred_offset)
        var scores = self._quality_bytes()
        var output = List[Byte](capacity=len(scores))
        var table = materialize[_SOLEXA_PHRED]()
        for value in scores:
            if value < 59 or value > 126:
                raise Error("Invalid Solexa quality byte")
            output.append(table[Int(value) - 59])
        return output^

    @inline(.always)
    def phred_scores(self, offset: UInt8) raises -> List[Byte]:
        """Return Phred quality scores using the given offset (e.g. 33 or 64).
        """
        var scores = self._quality_bytes()
        var output = List[Byte](length=len(scores), fill=0)
        for i in range(len(scores)):
            if scores[i] < offset:
                raise Error("Quality byte below Phred offset")
            output[i] = scores[i] - offset
        return output^

    def write[w: Writer](self, mut writer: w):
        """Write the record in standard four-line FASTQ format to writer (emits "@" before id and "+" for the plus line).
        """
        writer.write("@")
        writer.write_string(self.id())
        writer.write("\n")
        writer.write_string(self.sequence())
        writer.write("\n")
        writer.write("+\n")
        writer.write_string(self.quality())
        writer.write("\n")

    @inline(.always)
    def write_to[w: Writer](self, mut writer: w):
        """Required by Writable trait; delegates to write()."""
        self.write(writer)


@inline(.always)
def _from_record[
    o: ImmOrigin
](
    data: Span[Byte, o],
    seq: Int,
    qual: Int,
    bases: Int,
    offset: Byte,
    is_solexa: Bool,
) -> FastqView[origin=o]:
    # Keep FastqView within its original 64 bytes. Large custom buffers may
    # hold rows wider than UInt32. Fall back to the independent span layout.
    if len(data) > 0xFFFF_FFFF:
        var wide = FastqView[origin=o](
            _strip_spaces(data[1 : seq - 1]),
            data[seq : seq + bases],
            data[qual : qual + bases],
            offset,
        )
        wide._is_solexa = is_solexa
        return wide
    var row = FastqView[origin=o](
        data, Span[Byte, o](), Span[Byte, o](), offset
    )
    row._is_solexa = is_solexa
    row._ranges = _Ranges(UInt32(seq), UInt32(qual), UInt32(bases))
    return row
