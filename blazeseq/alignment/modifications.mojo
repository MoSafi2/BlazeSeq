"""On-demand parsing of SAM MM groups into stored sequence coordinates."""

from .fields import (
    AlignmentBases,
    AlignmentSequence,
    SAM,
    _letter,
    _valid_sequence,
)
from .tags import TagCollection


enum FundamentalBase(Equatable, TrivialRegisterPassable):
    """Original MM base, preserved even when U and T match the same sequence."""

    case A
    """Select adenine as the fundamental base of a modification group."""
    case C
    """Select cytosine as the fundamental base of a modification group."""
    case G
    """Select guanine as the fundamental base of a modification group."""
    case T
    """Select thymine as the fundamental base of a modification group."""
    case U
    """Select uracil as the fundamental base of a modification group."""
    case N
    """Match any base in a modification group."""

    def _target(self, reverse: Bool) -> Byte:
        # Match in the stored orientation. BAM has no distinct U encoding.
        match self:
            case .A:
                return 84 if reverse else 65
            case .C:
                return 71 if reverse else 67
            case .G:
                return 67 if reverse else 71
            case .T:
                return 65 if reverse else 84
            case .U:
                return 65 if reverse else 84
            case .N:
                return 78


enum ModificationStrand(Equatable, TrivialRegisterPassable):
    """Strand relative to the original sequenced strand."""

    case plus
    """Modification on the strand represented by the sequence."""
    case minus
    """Modification on the opposite strand."""


enum ModificationStatus(Equatable, TrivialRegisterPassable):
    """Original MM marker describing skipped bases."""

    case omitted
    """No marker. Skipped bases have low modification probability."""
    case implicit
    """Explicit dot marker, with the same meaning as omission."""
    case unknown
    """Question mark. No information is available for skipped bases."""


enum ModificationErrorKind(Equatable, TrivialRegisterPassable):
    """Machine-readable reason why an MM value could not be decoded."""

    case tag_access
    """An auxiliary modification tag could not be read."""
    case invalid_tag_type
    """A modification tag uses an incompatible value type."""
    case invalid_base
    """Unrecognized fundamental base in a modification group."""
    case invalid_strand
    """Expected a plus or minus strand indicator."""
    case invalid_codes
    """Malformed modification code or code list."""
    case invalid_status
    """Invalid marker for the status of skipped bases."""
    case invalid_delta
    """Malformed count of skipped fundamental bases."""
    case numeric_overflow
    """A numeric component exceeds its representable range."""
    case invalid_terminator
    """Missing or malformed end of a modification group."""
    case invalid_sequence
    """Sequence cannot be interpreted for modification decoding."""
    case missing_sequence
    """Modification positions require a sequence but none was supplied."""
    case position_out_of_range
    """A modification delta extends beyond the available sequence."""
    case invalid_mn
    """Malformed MN sequence-length tag."""
    case sequence_length_mismatch
    """The MN length disagrees with the sequence length."""

    def _message(self) -> StaticString:
        match self:
            case .tag_access:
                return "could not read auxiliary tags"
            case .invalid_tag_type:
                return "expected a Z tag"
            case .invalid_base:
                return "invalid fundamental base"
            case .invalid_strand:
                return "expected + or -"
            case .invalid_codes:
                return "expected letters or a single ChEBI ID"
            case .invalid_status:
                return "invalid skipped-base marker"
            case .invalid_delta:
                return "expected an unsigned decimal delta"
            case .numeric_overflow:
                return "number exceeds its representable range"
            case .invalid_terminator:
                return "expected group terminator ';'"
            case .invalid_sequence:
                return "invalid SAM sequence"
            case .missing_sequence:
                return "positions require a sequence"
            case .position_out_of_range:
                return "position exceeds available sequence bases"
            case .invalid_mn:
                return "expected MN to be a nonnegative integer"
            case .sequence_length_mismatch:
                return "MN does not match stored SEQ length"


union ModificationCodes(Copyable):
    """A group contains either letter codes or a single numeric identifier."""

    case letters(ModificationLetters)
    """One or more letter codes in the order given by the MM group."""
    case chebi(UInt32)
    """A single numeric ChEBI identifier for this modification."""

    def __init__(out self, letters: StringSpan) raises:
        """Construct a nonempty sequence of ASCII modification letters. Use the
        numeric alternative for a ChEBI identifier.
        """
        self = Self.letters(ModificationLetters(letters))


struct ModificationLetters(Copyable):
    """One or more ordered ASCII modification letters, preserving case."""

    var _text: String

    def __init__(out self, text: StringSpan) raises:
        """Own the supplied letters, rejecting empty or nonalphabetic input."""
        if not text.byte_length():
            raise Error("Empty modification codes")
        for b in text.as_bytes():
            if not _letter(b):
                raise Error("Invalid modification letter")
        self._text = String(text)

    def text(self) -> StringSpan[origin=type_of(self._text.as_bytes()).origin]:
        """Borrow all letters in tag order, including duplicates."""
        return StringSpan(unsafe_from_utf8=self._text.as_bytes())


@fieldwise_init
struct BaseModificationGroup(Copyable):
    """One owned MM group in the original order of the tag.

    The strand sign belongs to MM. It is independent of the reverse flag.
    Positions index stored SEQ from zero and descend on reverse reads.
    A question mark marks skipped bases as unknown. A dot treats them as
    unmodified.
    """

    var base: FundamentalBase
    """Fundamental base in the original sequencing orientation."""
    var strand: ModificationStrand
    """The group's sign, independent of the alignment's reverse flag."""
    var status: ModificationStatus
    """Original skipped-base marker."""
    var codes: ModificationCodes
    """Ordered modification letters or a single ChEBI ID."""
    var positions: List[Int]
    """Zero-based indices into stored SEQ, descending for reverse reads."""


@fieldwise_init
struct ModificationError(Writable):
    """An MM failure. Errors outside the MM payload have no group or byte location.
    """

    var kind: ModificationErrorKind
    """Category of failure."""
    var group_index: Optional[Int]
    """Zero-based group in tag order, when known."""
    var byte_offset: Optional[Int]
    """Zero-based byte in the MM value, or its length for unexpected EOF."""

    def write_to[W: Writer](self, mut writer: W):
        """Format diagnostics only when requested."""
        writer.write("MM")
        if case .some(group) = self.group_index:
            writer.write(t" group {group}")
        if case .some(offset) = self.byte_offset:
            writer.write(t" byte {offset}")
        writer.write(t" {self.kind._message()}")


@fieldwise_init
struct _MMParser[o: ImmOrigin](Movable):
    # Fields
    var data: Span[Byte, Self.o]
    var offset: Int
    var group: Int

    # Private helpers
    def _error(self, kind: ModificationErrorKind) -> ModificationError:
        return ModificationError(kind, self.group, self.offset)

    def _take(mut self, byte: Byte) -> Bool:
        if self.offset == len(self.data) or self.data[self.offset] != byte:
            return False
        self.offset += 1
        return True

    def _base(mut self) raises ModificationError -> FundamentalBase:
        var b = self.data[self.offset]
        self.offset += 1
        match b:
            case 65:
                return .A
            case 67:
                return .C
            case 71:
                return .G
            case 84:
                return .T
            case 85:
                return .U
            case 78:
                return .N
            case _:
                raise ModificationError(
                    .invalid_base, self.group, self.offset - 1
                )

    def _number(
        mut self, limit: Int, missing: ModificationErrorKind
    ) raises ModificationError -> Int:
        var start = self.offset
        var value = 0
        while (
            self.offset < len(self.data) and 48 <= self.data[self.offset] <= 57
        ):
            var digit = Int(self.data[self.offset]) - 48
            if value > (limit - digit) // 10:
                raise self._error(.numeric_overflow)
            value = value * 10 + digit
            self.offset += 1
        if start == self.offset:
            raise self._error(missing)
        return value

    def _codes(mut self) raises ModificationError -> ModificationCodes:
        var start = self.offset
        while self.offset < len(self.data) and _letter(self.data[self.offset]):
            self.offset += 1
        if start == self.offset:
            var id = self._number(4294967295, .invalid_codes)
            if self.offset < len(self.data) and _letter(self.data[self.offset]):
                raise self._error(.invalid_codes)
            return .chebi(UInt32(id))
        if self.offset < len(self.data) and 48 <= self.data[self.offset] <= 57:
            raise self._error(.invalid_codes)
        try:
            return ModificationCodes(
                StringSpan(unsafe_from_utf8=self.data[start : self.offset])
            )
        except:
            raise ModificationError(.invalid_codes, self.group, start)

    def _positions[
        S: AlignmentBases
    ](
        mut self, sequence: S, reverse: Bool, target: Byte
    ) raises ModificationError -> List[Int]:
        # Each delta continues the previous scan in instrument order.
        # Only FLAG 0x10 controls the direction, never the group sign.
        var positions = List[Int]()
        var cursor = 0
        while self._take(44):  # comma
            var start = self.offset
            var skip = self._number(Int.max, .invalid_delta)
            if not len(sequence):
                raise ModificationError(.missing_sequence, self.group, start)
            while True:
                if cursor == len(sequence):
                    raise ModificationError(
                        .position_out_of_range, self.group, start
                    )
                var pos = len(sequence) - 1 - cursor if reverse else cursor
                cursor += 1
                if target != 78:  # N matches every position.
                    var b = sequence._byte_at(pos) & 0xDF
                    if b != target and not (b == 85 and target == 84):
                        continue
                if skip == 0:
                    positions.append(pos)
                    break
                skip -= 1
        return positions^

    def _group[
        S: AlignmentBases
    ](
        mut self, sequence: S, reverse: Bool
    ) raises ModificationError -> BaseModificationGroup:
        var base = self._base()
        var strand = ModificationStrand.plus
        if self._take(45):
            strand = .minus
        elif not self._take(43):
            raise self._error(.invalid_strand)
        var codes = self._codes()
        var status = ModificationStatus.omitted
        if self._take(46):
            status = .implicit
        elif self._take(63):
            status = .unknown
        if self.offset < len(self.data) and (
            self.data[self.offset] == 46 or self.data[self.offset] == 63
        ):
            raise self._error(.invalid_status)
        var positions = self._positions(
            sequence, reverse, base._target(reverse)
        )
        if not self._take(59):
            raise self._error(.invalid_terminator)
        self.group += 1
        return BaseModificationGroup(base, strand, status, codes^, positions^)


def parse_base_modifications[
    S: AlignmentBases
](
    mm: StringSpan, sequence: S, *, reverse: Bool
) raises ModificationError -> List[BaseModificationGroup]:
    """Decode an MM value against an alignment's validated bases.

    Supply the value without the MM:Z: prefix. Set reverse when the stored
    sequence is reverse complemented (FLAG 0x10). Packed bases stay lazy.
    The returned groups own their codes and zero-based stored positions.

    Use `row.base_modifications()` when the alignment already carries the tag.
    Supply the orientation explicitly when parsing a separate MM payload.
    """
    return _parse_modifications(mm.as_bytes(), sequence, reverse)


def parse_base_modifications[
    o: ImmOrigin
](
    mm: StringSpan, sequence: Span[Byte, o], *, reverse: Bool
) raises ModificationError -> List[BaseModificationGroup]:
    """Decode MM against unpacked ASCII bases in stored orientation.

    Validate the entire sequence using SAM rules. Empty input and a single
    asterisk denote missing SEQ. Groups without positions remain valid.

    Pass the MM value without its SAM prefix. Set reverse from FLAG 0x10 and
    leave the stored bases in their existing order.
    """
    var missing = len(sequence) == 1 and sequence[0] == 42
    if not missing and not _valid_sequence(sequence):
        raise ModificationError(.invalid_sequence, None, None)
    var bases = AlignmentSequence[o, SAM](
        sequence, 0 if missing else len(sequence)
    )
    return _parse_modifications(mm.as_bytes(), bases, reverse)


def parse_base_modifications(
    mm: StringSpan, sequence: StringSpan, *, reverse: Bool
) raises ModificationError -> List[BaseModificationGroup]:
    """Decode an MM value against SAM sequence text in stored orientation.

    Use the payload without MM:Z:. Here the first C is at stored offset 1.
    For reverse reads pass reverse=True and leave SEQ in stored order.

    ```mojo
    from blazeseq import parse_base_modifications

    var groups = parse_base_modifications("C+m,0;", "AC", reverse=False)
    print(groups[0].positions[0])
    ```
    """
    return parse_base_modifications(mm, sequence.as_bytes(), reverse=reverse)


def _lookup_modification[
    T: TagCollection
](tags: T, standard: StringSpan, legacy: StringSpan) raises -> Optional[
    T.Element
]:
    """Prefer the standard spelling even when its value is malformed."""
    var tag = tags.get(standard)
    if tag:
        return tag^
    return tags.get(legacy)


def _validate_mn[
    T: TagCollection
](tags: T, sequence_length: Int) raises ModificationError:
    """Check MN even when missing SEQ prevents a length comparison."""
    var tag: Optional[T.Element]
    try:
        tag = tags.get("MN")
    except:
        raise ModificationError(.tag_access, None, None)
    if case .some(field) = tag:
        var recorded: Int
        try:
            recorded = field.as_int()
        except:
            raise ModificationError(.invalid_mn, None, None)
        if recorded < 0:
            raise ModificationError(.invalid_mn, None, None)
        if sequence_length and recorded != sequence_length:
            raise ModificationError(.sequence_length_mismatch, None, None)


def _parse_modifications[
    S: AlignmentBases
](
    data: Span[Byte, _], sequence: S, reverse: Bool
) raises ModificationError -> List[BaseModificationGroup]:
    var parser = _MMParser(data, 0, 0)
    var groups = List[BaseModificationGroup]()
    while parser.offset < len(data):
        groups.append(parser._group(sequence, reverse))
    return groups^
