from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer


# ---------------------------------------------------------------------------
# FaiView — zero-unsafe_alloc, NOT to be stored
# ---------------------------------------------------------------------------


# TODO: Add TrivialRegisterPassable when Optional has conditional conformance
struct FaiView[O: Origin](Movable, Sized):
    """Zero-copy view over one FAI index row in the parser's buffer.

    Lifetime: Valid only until the next parser read. Do not store in
    collections; call `.to_record()` to get an owned `FaiRecord` when the
    record must outlive the current iteration step.
    """

    var _name: Span[UInt8, Self.O]
    var _length: Int64
    var _offset: Int64
    var _line_bases: Int64
    var _line_width: Int64
    var _qual_offset: Optional[Int64]

    def __init__(
        out self,
        _name: Span[UInt8, Self.O],
        _length: Int64,
        _offset: Int64,
        _line_bases: Int64,
        _line_width: Int64,
        _qual_offset: Optional[Int64],
    ):
        self._name = _name
        self._length = _length
        self._offset = _offset
        self._line_bases = _line_bases
        self._line_width = _line_width
        self._qual_offset = _qual_offset

    @inline(.always)
    def name(self) -> StringSpan[origin=Self.O]:
        """Return the sequence name (valid only while view is valid)."""
        return StringSpan[origin=Self.O](unsafe_from_utf8=self._name)

    @inline(.always)
    def length(self) -> Int64:
        return self._length

    @inline(.always)
    def offset(self) -> Int64:
        return self._offset

    @inline(.always)
    def line_bases(self) -> Int64:
        return self._line_bases

    @inline(.always)
    def line_width(self) -> Int64:
        return self._line_width

    @inline(.always)
    def qual_offset(self) -> Optional[Int64]:
        return self._qual_offset

    @inline(.always)
    def __len__(self) -> Int:
        """Return the reference length as an Int."""
        return Int(self._length)

    def to_record(self) -> FaiRecord:
        """Materialize an owned `FaiRecord`. Call when the record must outlive the view.
        """
        return FaiRecord(
            Name=BString(self._name),
            Length=self._length,
            Offset=self._offset,
            LineBases=self._line_bases,
            LineWidth=self._line_width,
            QualOffset=self._qual_offset,
        )


# ---------------------------------------------------------------------------
# FaiRecord — owned, storeable
# ---------------------------------------------------------------------------


@fieldwise_init
struct FaiRecord(Copyable, Movable, Sized, Writable):
    """Single entry from a FASTA/FASTQ .fai index file.

    Columns (TAB-delimited):
        1. NAME        – reference sequence name
        2. LENGTH      – total length of the reference (bases)
        3. OFFSET      – byte offset of the first base in the FASTA/FASTQ file
        4. LINEBASES   – number of bases per sequence line
        5. LINEWIDTH   – number of bytes per sequence line (including newline)
        6. QUALOFFSET  – (FASTQ only) byte offset of first quality character
                         or None for FASTA 5-column indexes.
    """

    var Name: BString
    var Length: Int64
    var Offset: Int64
    var LineBases: Int64
    var LineWidth: Int64
    var QualOffset: Optional[Int64]

    @inline(.always)
    def name(ref[_] self) -> String:
        return self.Name.to_string()

    @inline(.always)
    def length(self) -> Int64:
        return self.Length

    @inline(.always)
    def offset(self) -> Int64:
        return self.Offset

    @inline(.always)
    def line_bases(self) -> Int64:
        return self.LineBases

    @inline(.always)
    def line_width(self) -> Int64:
        return self.LineWidth

    @inline(.always)
    def qual_offset(self) -> Optional[Int64]:
        return self.QualOffset

    @inline(.always)
    def __len__(self) -> Int:
        """Return the reference length as an Int."""
        return Int(self.Length)

    def write_to[w: Writer](self, mut writer: w):
        """Write this record as a single .fai line."""
        writer.write(self.Name.to_string())
        writer.write("\t")
        writer.write(String(self.Length))
        writer.write("\t")
        writer.write(String(self.Offset))
        writer.write("\t")
        writer.write(String(self.LineBases))
        writer.write("\t")
        writer.write(String(self.LineWidth))
        if self.QualOffset:
            writer.write("\t")
            writer.write(String(self.QualOffset.value()))
        writer.write("\n")
