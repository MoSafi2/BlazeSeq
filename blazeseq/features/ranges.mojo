from blazeseq.errors import ParseContext, ParseError
from blazeseq.io.fields import unsigned, field_error
from blazeseq.byte_string import BString
from blazeseq.io.writers import Writer

# ---------------------------------------------------------------------------
# Position — 1-based coordinate (aligned with noodles_core::Position)
# ---------------------------------------------------------------------------


struct Position(
    Comparable, Copyable, Equatable, Hashable, TrivialRegisterPassable
):
    """Represent a one-based genomic position. Position(1) is the first base and
    zero is invalid. Use Interval for zero-based boundaries.
    """

    var _value: UInt64
    comptime MIN_VALUE: UInt64 = 1
    """First valid one-based position."""
    comptime MAX_VALUE: UInt64 = UInt64.max
    """Largest representable one-based position."""
    comptime UNSET: UInt64 = 0
    """Zero sentinel for an unspecified position."""

    def __init__(out self, value: UInt64) raises:
        """Construct a one-based position. Zero raises an error."""
        if value < 1:
            raise Error("Position must be >= 1")
        self._value = value

    @inline(.always)
    def __init__(out self, *, _validated: UInt64):
        """Store an already validated one-based position without checking it."""
        self._value = _validated

    @inline(.always)
    def get(self) -> UInt64:
        """Return the raw 1-based coordinate."""
        return self._value

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        """Test whether the one-based coordinates match."""
        return self._value == other._value

    @inline(.always)
    def __lt__(self, other: Self) -> Bool:
        """Compare coordinates in ascending reference order."""
        return self._value < other._value


struct Interval(Copyable, Equatable, TrivialRegisterPassable):
    """Represent a zero-based, half-open range of bases.

    Integer offsets exclude the end. Passing two Position values instead
    includes both one-based endpoints. Use Region to attach a reference name.

    ```mojo
    from blazeseq import Interval, Position

    var bounds = Interval(Position(1), Position(10))
    print(bounds.start(), bounds.end())  # 0 10
    print(bounds.contains(Position(10)))  # True
    ```
    """

    var _start: UInt64
    var _end: UInt64

    def __init__(out self, start: UInt64, end: UInt64) raises:
        """Build zero-based half-open bounds. Equal offsets give an empty
        interval. A reversed range raises an error.
        """
        if start > end:
            raise Error("Interval start must be <= end")
        self = Self(start, _validated_end=end)

    @staticmethod
    def _from_offsets(start: Int, end: Int) raises -> Self:
        if start < 0 or end < start:
            raise Error("Unknown reference or invalid alignment interval")
        return Self(UInt64(start), _validated_end=UInt64(end))

    def __init__(out self, start: Position, end: Position) raises:
        """Convert one-based inclusive endpoints to half-open offsets. Positions 1
        through 3 become [0, 3).
        """
        if start > end:
            raise Error("Start position exceeds end position")
        self = Self(start.get() - 1, _validated_end=end.get())

    def __init__(out self, start: UInt64, *, _validated_end: UInt64):
        """For already validated boundaries."""
        self._start = start
        self._end = _validated_end

    def start(self) -> UInt64:
        """Return the inclusive zero-based start offset."""
        return self._start

    def end(self) -> UInt64:
        """Return the exclusive zero-based end offset."""
        return self._end

    def length(self) -> UInt64:
        """Count covered bases as end minus start."""
        return self._end - self._start

    def is_empty(self) -> Bool:
        """Test whether the interval covers no bases."""
        return self._start == self._end

    def start_position(self) -> Optional[Position]:
        """Return the first covered one-based position or None for an empty
        interval.
        """
        if self.is_empty():
            return None
        return Position(_validated=self._start + 1)

    def end_position(self) -> Optional[Position]:
        """Return the last covered one-based position or None for an empty
        interval.
        """
        if self.is_empty():
            return None
        return Position(_validated=self._end)

    def contains(self, position: Position) -> Bool:
        """Test whether a one-based position lies inside these half-open
        bounds.
        """
        return self._start < position.get() <= self._end

    def intersects(self, other: Self) -> Bool:
        """Test for at least one shared base. Touching endpoints alone do not
        overlap.
        """
        return max(self._start, other._start) < min(self._end, other._end)


@fieldwise_init
struct Region(Copyable, Movable):
    """Own a reference name and a zero-based half-open interval.

    `Region("chr1", 0, 1)` selects exactly the first base of chr1.
    That same base has one-based Position(1). Subtract one from an
    inclusive one-based start and keep the inclusive end unchanged.
    """

    var name: BString
    """Reference sequence name used for overlap comparisons."""
    var bounds: Interval
    """Zero-based, half-open offsets on the named reference."""

    def __init__(out self, name: String, start: Int, end: Int) raises:
        """Pair a reference name with zero-based half-open offsets. Negative
        or reversed bounds raise an error.
        """
        self = Self(BString(name), Interval._from_offsets(start, end))

    def __init__(out self, name: String, bounds: Interval):
        """Copy the reference name and attach an existing interval."""
        self = Self(BString(name), bounds)

    def intersects(self, target: Region) -> Bool:
        """Require matching reference names and at least one base in common."""
        return self.name == target.name and self.bounds.intersects(
            target.bounds
        )


struct Strand(Copyable, Equatable, TrivialRegisterPassable, Writable):
    """Strand of a feature: Plus (+), Minus (-), Unstranded (.), or Unknown (?).
    """

    var value: Int8
    """Numeric discriminant for this strand."""

    @inline(.always)
    def __init__(out self, value: Int8):
        """Store a numeric strand discriminant. Prefer the named constants
        for literal values.
        """
        self.value = value

    comptime Plus = Self(0)
    """Forward strand (+)."""
    comptime Minus = Self(1)
    """Reverse strand (-)."""
    comptime Unstranded = Self(2)  # "." — no strand concept
    """Strand does not apply (.)."""
    comptime Unknown = Self(3)  # "?" — strand unknown (GFF3)
    """Strand applies but is unknown (?)."""

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        """Test whether the strand states match."""
        return self.value == other.value

    def write_to[w: Writer](self, mut writer: w):
        """Write the strand symbol used in annotation files."""
        match self.value:
            case 0:
                writer.write("+")
            case 1:
                writer.write("-")
            case 2:
                writer.write(".")
            case _:
                writer.write("?")


def _coordinate(
    data: Span[Byte, _], ctx: ParseContext
) raises ParseError -> UInt64:
    var value = unsigned(data, ctx)
    if value == 0:
        raise field_error(ctx, "Coordinates must be >= 1")
    return value


def _strand[
    allow_unknown: Bool
](data: Span[Byte, _], ctx: ParseContext) raises ParseError -> Strand:
    if len(data) == 1:
        if data[0] == 43:
            return Strand.Plus
        if data[0] == 45:
            return Strand.Minus
        if data[0] == 46:
            return Strand.Unstranded
        comptime if allow_unknown:
            if data[0] == 63:
                return Strand.Unknown
    raise field_error(ctx, "Invalid strand")


def _closed_interval(
    lo: UInt64, hi: UInt64, ctx: ParseContext
) raises ParseError -> Interval:
    if lo > hi:
        raise field_error(ctx, "Start exceeds end")
    return Interval(lo - 1, _validated_end=hi)
