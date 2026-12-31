from std.hash.hasher import default_hasher, Hasher
from blazeseq.byte_string import BString
from blazeseq.fasta.definition import Definition
from std.collections.string import StringSpan, String
from blazeseq.io.writers import Writer
from blazeseq.utils import _strip_spaces


struct FastaRecord(
    Copyable,
    Equatable,
    Hashable,
    Movable,
    Sized,
    Writable,
):
    """Own a FASTA identifier and the sequence joined across input lines.

    Equality and hashing use sequence bytes alone. Compare IDs separately
    when distinguishing records from different references.

    ```mojo
    from blazeseq import FastaRecord

    var a = FastaRecord("chr1", "AC")
    var b = FastaRecord("chr2", "AC")
    print(a == b)  # True
    print(a.id() == b.id())  # False
    ```
    """

    var _id: BString
    var _sequence: BString

    @inline(.always)
    def __init__(
        out self,
        id: String,
        sequence: String,
    ) raises:
        """Copy an identifier without the leading > and the sequence text. Supply
        the bases as one logical line.
        """
        self._id = BString(id)
        self._sequence = BString(sequence)

    @inline(.always)
    def __init__(
        out self,
        id: Span[Byte, _],
        sequence: Span[Byte, _],
    ) raises:
        """Copy marker-free header bytes and sequence bytes. The source buffers
        can be reused after construction.
        """
        self._id = BString(id)
        self._sequence = BString(sequence)

    @inline(.always)
    def __init__(
        out self,
        var id: BString,
        var sequence: BString,
    ):
        """Take ownership of the supplied header and sequence buffers."""
        self._id = id^
        self._sequence = sequence^

    @inline(.always)
    def sequence(ref[_] self) -> StringSpan[origin=origin_of(self)]:
        """Return the sequence line as a string slice."""
        var span = Span[Byte, origin_of(self)](
            unsafe_ptr=self._sequence.ptr.unsafe_mut_cast[
                origin_of(self).mut
            ]().unsafe_origin_cast[origin_of(self)](),
            length=len(self._sequence),
        )
        return StringSpan(unsafe_from_utf8=span)

    @inline(.always)
    def id(ref[_] self) -> StringSpan[origin=origin_of(self)]:
        """Return the read identifier (id without leading '>') as a string slice.
        """
        var span = Span[Byte, origin_of(self)](
            unsafe_ptr=self._id.ptr.unsafe_mut_cast[
                origin_of(self).mut
            ]().unsafe_origin_cast[origin_of(self)](),
            length=len(self._id),
        )
        return StringSpan(unsafe_from_utf8=span)

    @inline(.always)
    def definition(self) -> Definition:
        """Split the header into the identifier and optional description."""
        return _definition(self._id.as_span())

    def __init__(out self):
        """Create an empty record for repeated read_into() calls."""
        self = Self(BString(), BString())

    @inline(.always)
    def byte_len(self) -> Int:
        """Return total byte length when written (\">\" + id + \"\\n\" + sequence + \"\\n\").
        """
        return 1 + len(self._id) + 1 + len(self._sequence) + 1

    @inline(.always)
    def write[w: Writer](self, mut writer: w, line_width: Int = 60):
        """Write the record in standard FASTA format."""
        var width = line_width
        if width <= 0:
            width = len(self._sequence)

        writer.write(">", self._id.to_string(), "\n")

        var seq_len = len(self._sequence)
        var i = 0
        while i < seq_len:
            var j = min(i + width, seq_len)
            writer.write(
                StringSpan(unsafe_from_utf8=self._sequence[i:j]),
                "\n",
            )
            i = j

    @inline(.always)
    def write_to[w: Writer](self, mut writer: w):
        """Write the FASTA header and sequence, each followed by a line
        ending.
        """
        self.write(writer)

    @inline(.always)
    def __len__(self) -> Int:
        """Return the sequence length (number of bases)."""
        return len(self._sequence)

    @inline(.always)
    def __hash__[H: Hasher](self, mut hasher: H):
        """Hash only sequence bytes to match sequence-based equality."""
        hasher.update(self._sequence.as_span().as_imm())

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        """Compare sequence bytes only. Headers do not affect equality."""
        return self._sequence == other._sequence

    def __ne__(self, other: Self) -> Bool:
        """Test whether the sequence bytes differ."""
        return not self.__eq__(other)

    def __repr__(self) -> String:
        """Return the FASTA header and sequence as a string."""
        var string = String()
        self.write_to(string)
        return string


from blazeseq.utils import is_posix_space


def _definition(raw: Span[Byte, _]) -> Definition:
    var i = 0
    while i < len(raw) and not is_posix_space(raw[i]):
        i += 1
    var description = _strip_spaces(raw[i:])
    if len(description):
        return Definition(BString(raw[:i]), BString(description))
    return Definition(BString(raw[:i]), None)


@fieldwise_init
struct FastaView[O: ImmOrigin](Copyable, Movable, Sized):
    """Contiguous reader-owned sequence and complete definition line."""

    var header: StringSpan[origin=Self.O]
    """Header bytes without the leading greater-than sign."""
    var bases: StringSpan[origin=Self.O]
    """Sequence bytes spanning the sequence lines of this record."""

    def id(self) -> StringSpan[origin=Self.O]:
        """Borrow the header text without its leading marker."""
        return self.header

    def definition(self) -> Definition:
        """Split the header into the identifier and optional description."""
        return _definition(self.header.as_bytes())

    def sequence(self) -> StringSpan[origin=Self.O]:
        """Borrow the contiguous sequence without line endings."""
        return self.bases

    def __len__(self) -> Int:
        """Count bases, excluding header and line endings."""
        return self.bases.byte_length()

    def validate(self):
        """FASTA checks run during scanning, including the streaming path."""
        pass

    def to_record(self) -> FastaRecord:
        """Copy the header and bases into a record independent of the reader."""
        return FastaRecord(BString(self.header), BString(self.bases))

    def replace(self, mut record: FastaRecord):
        """Copy this view into the supplied record before advancing the
        reader.
        """
        record._id.clear()
        record._sequence.clear()
        record._id.extend(self.header.as_bytes())
        record._sequence.extend(self.bases.as_bytes())
