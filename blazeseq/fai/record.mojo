from std.collections.string import String, StringSpan
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer


from blazeseq.io.delimited import DelimitedView
from blazeseq.io.fields import field_error, unsigned
from blazeseq.errors import ParseError


@fieldwise_init
struct FaiView[O: ImmOrigin](Copyable, Movable):
    """Borrowed index entry. Numeric access checks the signed 64-bit range."""

    var row: DelimitedView[Self.O, 6]
    """Borrowed tab-separated fields and their source location."""
    var strict: Bool
    """Whether to enforce the format’s stricter validation rules."""

    def name(self) raises ParseError -> StringSpan[origin=Self.O]:
        """Borrow the sequence identifier used for reference lookup. Copy it
        before advancing the FAI reader.
        """
        var raw = self.row.get_span(0)
        if not len(raw):
            raise field_error(self.row.ctx, "Missing FAI name")
        if self.strict:
            for b in raw:
                if b <= 32:
                    raise field_error(self.row.ctx, "Whitespace in FAI name")
        return StringSpan[origin=Self.O](unsafe_from_utf8=raw)

    @inline(.always)
    def _number(self, i: Int) raises ParseError -> Int64:
        return Int64(
            unsigned[9223372036854775807](self.row.get_span(i), self.row.ctx)
        )

    def length(self) raises ParseError -> Int64:
        """Sequence length in bases."""
        return self._number(1)

    def offset(self) raises ParseError -> Int64:
        """Byte offset of the first sequence base in the indexed data."""
        return self._number(2)

    def line_bases(self) raises ParseError -> Int64:
        """Bases per full sequence line, excluding line endings."""
        return self._number(3)

    def line_width(self) raises ParseError -> Int64:
        """Bytes per full sequence line, including line endings."""
        return self._number(4)

    def qual_offset(self) raises ParseError -> Optional[Int64]:
        """Byte offset of the first quality character for FASTQ, absent for
        FASTA.
        """
        if len(self.row) == 6:
            return self._number(5)
        return None

    def _values(
        self,
    ) raises ParseError -> Tuple[Int64, Int64, Int64, Int64, Optional[Int64]]:
        _ = self.name()
        var n = self.length()
        var bases = self.line_bases()
        var width = self.line_width()
        if (
            (n > 0 and not bases)
            or width < bases
            or (self.strict and (not bases or not width))
        ):
            raise field_error(self.row.ctx, "Invalid FAI line geometry")
        return n, self.offset(), bases, width, self.qual_offset()

    def validate(self) raises ParseError:
        """Check the row and raise ParseError with source context for invalid
        data.
        """
        _ = self._values()

    def replace(self, mut record: FaiRecord) raises ParseError:
        """Parse the borrowed row into an existing owner. Reuse its storage when
        the previous record is no longer needed.
        """
        var (n, offset, bases, width, qual) = self._values()
        record.Name.clear()
        record.Name.extend(self.row.get_span(0))
        record.Length = n
        record.Offset = offset
        record.LineBases = bases
        record.LineWidth = width
        record.QualOffset = qual

    def to_record(self) raises ParseError -> FaiRecord:
        """Parse and copy the row before advancing. Malformed fields can still
        raise during conversion. Use `replace()` to reuse an existing owner.
        """
        var (n, offset, bases, width, qual) = self._values()
        return FaiRecord(
            BString(self.row.get_span(0)), n, offset, bases, width, qual
        )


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
    """Reference sequence identifier."""
    var Length: Int64
    """Sequence length in bases."""
    var Offset: Int64
    """Byte offset of the first sequence base in the indexed data."""
    var LineBases: Int64
    """Bases per full sequence line, excluding line endings."""
    var LineWidth: Int64
    """Bytes per full sequence line, including line endings."""
    var QualOffset: Optional[Int64]
    """Byte offset of the first quality character for FASTQ, absent for
    FASTA.
    """

    def __init__(out self):
        """Create an empty destination for read_into() or a view’s replace()
        method.
        """
        self = Self(BString(), 0, 0, 0, 0, None)

    @inline(.always)
    def name(ref[_] self) -> String:
        """Reference sequence identifier."""
        return self.Name.to_string()

    @inline(.always)
    def length(self) -> Int64:
        """Sequence length in bases."""
        return self.Length

    @inline(.always)
    def offset(self) -> Int64:
        """Byte offset of the first sequence base in the indexed data."""
        return self.Offset

    @inline(.always)
    def line_bases(self) -> Int64:
        """Bases per full sequence line, excluding line endings."""
        return self.LineBases

    @inline(.always)
    def line_width(self) -> Int64:
        """Bytes per full sequence line, including line endings."""
        return self.LineWidth

    @inline(.always)
    def qual_offset(self) -> Optional[Int64]:
        """Byte offset of the first quality character for FASTQ, absent for
        FASTA.
        """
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
