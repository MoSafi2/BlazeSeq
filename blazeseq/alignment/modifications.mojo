"""On-demand parsing of SAM MM groups into stored sequence coordinates."""

from .fields import AlignmentBytes, _letter


@fieldwise_init
struct ModificationStatus(Equatable, ImplicitlyCopyable):
    """How the MM group describes skipped bases."""

    var _marker: Byte

    comptime UNSPECIFIED = Self(0)
    """No marker. Skipped bases have low modification probability."""
    comptime IMPLICIT = Self(46)
    """Explicit dot marker, with the same meaning as omission."""
    comptime UNKNOWN = Self(63)
    """Question mark. No information is available for skipped bases."""

    def __eq__(self, other: Self) -> Bool:
        """Compare the original markers."""
        return self._marker == other._marker


@fieldwise_init
struct BaseModificationGroup(Copyable):
    """One owned MM group in the original order of the tag."""

    var base: Byte
    """ASCII fundamental base in the original sequencing orientation."""
    var reverse_strand: Bool
    """True for a minus sign relative to the original sequenced strand."""
    var codes: String
    """Ordered modification letters, empty for a ChEBI identifier."""
    var chebi_id: Optional[UInt32]
    """Numeric ChEBI identifier when no letter codes were given."""
    var status: ModificationStatus
    """Original skipped-base marker."""
    var positions: List[Int]
    """Zero-based indices into stored SEQ, descending for reverse reads."""


def _number(data: Span[Byte, _], mut i: Int, limit: Int) raises -> Int:
    var start = i
    var value = 0
    while i < len(data) and 48 <= data[i] <= 57:
        var digit = Int(data[i]) - 48
        if value > limit // 10 or (value == limit // 10 and digit > limit % 10):
            raise Error("MM number out of range")
        value = value * 10 + digit
        i += 1
    if i == start:
        raise Error("Expected decimal MM number")
    return value


def _target(base: Byte, reverse: Bool) raises -> Byte:
    if base == 65:  # A
        return 84 if reverse else base
    if base == 67:  # C
        return 71 if reverse else base
    if base == 71:  # G
        return 67 if reverse else base
    if base == 84 or base == 85:  # T or U
        return 65 if reverse else base
    if base == 78:  # N matches every position.
        return base
    raise Error("Invalid MM fundamental base")


def _parse_modifications[
    S: AlignmentBytes
](data: Span[Byte, _], sequence: S, reverse: Bool) raises -> List[
    BaseModificationGroup
]:
    var groups = List[BaseModificationGroup]()
    var i = 0
    while i < len(data):
        var base = data[i]
        var target = _target(base, reverse)
        i += 1
        if i == len(data) or (data[i] != 43 and data[i] != 45):
            raise Error("Expected MM strand sign")
        var minus = data[i] == 45
        i += 1
        var start = i
        while i < len(data) and _letter(data[i]):
            i += 1
        var codes = String(unsafe_from_utf8=data[start:i])
        var chebi = Optional[UInt32]()
        if start == i:
            chebi = UInt32(_number(data, i, 4294967295))
        var status = ModificationStatus.UNSPECIFIED
        if i < len(data) and (data[i] == 46 or data[i] == 63):
            status = ModificationStatus(data[i])
            i += 1

        # Deltas count matching bases in instrument order. The group's
        # strand sign does not change the direction of the scan.
        var positions = List[Int]()
        var cursor = 0
        while i < len(data) and data[i] == 44:
            i += 1
            var skip = _number(data, i, len(sequence))
            while True:
                if cursor == len(sequence):
                    raise Error("MM position outside sequence")
                var pos = len(sequence) - 1 - cursor if reverse else cursor
                cursor += 1
                if target != 78 and (sequence[pos] & 0xDF) != target:
                    continue
                if skip == 0:
                    positions.append(pos)
                    break
                skip -= 1
        if i == len(data) or data[i] != 59:
            raise Error("Expected MM group terminator")
        i += 1
        groups.append(
            BaseModificationGroup(
                base, minus, codes^, chebi, status, positions^
            )
        )
    return groups^
