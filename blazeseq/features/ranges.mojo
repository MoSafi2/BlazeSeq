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
    """1-based genomic coordinate (aligned with noodles_core::Position).

    Valid positions are >= 1. Position 0 is invalid.
    Use Interval for zero-based boundaries.
    """

    var _value: UInt64
    comptime MIN_VALUE: UInt64 = 1
    comptime MAX_VALUE: UInt64 = UInt64.max
    comptime UNSET: UInt64 = 0

    def __init__(out self, value: UInt64) raises:
        if value < 1:
            raise Error("Position must be >= 1")
        self._value = value

    @inline(.always)
    def __init__(out self, *, _validated: UInt64):
        self._value = _validated

    @inline(.always)
    def get(self) -> UInt64:
        """Return the raw 1-based coordinate."""
        return self._value

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        return self._value == other._value

    @inline(.always)
    def __lt__(self, other: Self) -> Bool:
        return self._value < other._value


struct Interval(Copyable, Equatable, TrivialRegisterPassable):
    """Zero-based half-open boundaries [start, end). Equal boundaries are empty.
    """

    var _start: UInt64
    var _end: UInt64

    def __init__(out self, start: UInt64, end: UInt64) raises:
        if start > end:
            raise Error("Interval start must be <= end")
        self = Self(start, _validated_end=end)

    @staticmethod
    def _from_offsets(start: Int, end: Int) raises -> Self:
        if start < 0 or end < start:
            raise Error("Unknown reference or invalid alignment interval")
        return Self(UInt64(start), _validated_end=UInt64(end))

    def __init__(out self, start: Position, end: Position) raises:
        """Convert one-based inclusive positions."""
        if start > end:
            raise Error("Start position exceeds end position")
        self = Self(start.get() - 1, _validated_end=end.get())

    def __init__(out self, start: UInt64, *, _validated_end: UInt64):
        """For already validated boundaries."""
        self._start = start
        self._end = _validated_end

    def start(self) -> UInt64:
        return self._start

    def end(self) -> UInt64:
        return self._end

    def length(self) -> UInt64:
        return self._end - self._start

    def is_empty(self) -> Bool:
        return self._start == self._end

    def start_position(self) -> Optional[Position]:
        if self.is_empty():
            return None
        return Position(_validated=self._start + 1)

    def end_position(self) -> Optional[Position]:
        if self.is_empty():
            return None
        return Position(_validated=self._end)

    def contains(self, position: Position) -> Bool:
        return self._start < position.get() <= self._end

    def intersects(self, other: Self) -> Bool:
        return max(self._start, other._start) < min(self._end, other._end)


@fieldwise_init
struct Region(Copyable, Movable):
    """Owned reference name and zero-based half-open interval."""

    var name: BString
    var bounds: Interval

    def __init__(out self, name: String, start: Int, end: Int) raises:
        self = Self(BString(name), Interval._from_offsets(start, end))

    def __init__(out self, name: String, bounds: Interval):
        self = Self(BString(name), bounds)

    def intersects(self, target: Region) -> Bool:
        return self.name == target.name and self.bounds.intersects(
            target.bounds
        )


struct Strand(Copyable, Equatable, TrivialRegisterPassable, Writable):
    """Strand of a feature: Plus (+), Minus (-), Unstranded (.), or Unknown (?).
    """

    var value: Int8

    @inline(.always)
    def __init__(out self, value: Int8):
        self.value = value

    comptime Plus = Self(0)
    comptime Minus = Self(1)
    comptime Unstranded = Self(2)  # "." — no strand concept
    comptime Unknown = Self(3)  # "?" — strand unknown (GFF3)

    @inline(.always)
    def __eq__(self, other: Self) -> Bool:
        return self.value == other.value

    def write_to[w: Writer](self, mut writer: w):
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
