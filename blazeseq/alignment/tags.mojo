"""Shared validation and borrowed access for SAM and BAM auxiliary fields."""

from std.builtin.globals import global_constant
from std.memory import bitcast, unsafe_memcpy
from std.os import abort
from std.sys import Endian, size_of

from blazeseq.io import ByteRange
from blazeseq.utils import memchr

from .fields import _le32, _valid_tag_name

comptime _TAG_INDICES = _tag_indices()

comptime _TAG_WIDTHS = _tag_widths()


comptime _DTYPES = (
    DType.int8,
    DType.uint8,
    DType.int16,
    DType.uint16,
    DType.int32,
    DType.uint32,
    DType.float32,
)


trait TagValue(Deinitable, ImplicitlyCopyable, Writable):
    """Common scalar and text access on native and decoded tags."""

    comptime Text: Writable & Deinitable & ImplicitlyCopyable
    """Text type used to expose borrowed tag values."""

    def _write_array(self, mut writer: Some[Writer]) raises:
        ...

    def name(self) -> Self.Text:
        """Return the two-character tag identifier."""
        ...

    def kind(self) -> Self.Text:
        """Return the tag type code."""
        ...

    def subtype(self) raises -> Self.Text:
        """Read the element type of a B array, for example `i` in `B:i,1,2`."""
        ...

    def _with_z_bytes[
        T: Movable, E: Movable & Deinitable
    ](
        self, consume: Some[def(Span[Byte, _]) raises E -> T], var wrong_type: E
    ) raises E -> T:
        """Borrow the Z payload for a parser with its own error type."""
        ...

    def as_string(self) raises -> Self.Text:
        """Read the character data of a Z tag. A different type raises an
        error.
        """
        ...

    def as_hex(self) raises -> Self.Text:
        """Borrow the hexadecimal digits of an H tag. Two digits represent one
        byte of payload.
        """
        ...

    def as_int(self) raises -> Int:
        """Read a signed or unsigned scalar integer. A string of digits is a Z
        value and raises here.
        """
        ...

    def as_float(self) raises -> Float64:
        """Read a floating-point tag. Use `as_int()` for integer fields even if
        the caller needs a float.
        """
        ...

    def as_char(self) raises -> Byte:
        """Read an A tag as a single character. A one-character Z tag still
        requires string access.
        """
        ...

    def decode_array_into[d: DType](self, mut dst: List[Scalar[d]]) raises:
        """Replace dst with typed elements, preserving it on a type mismatch."""
        ...


trait TagCollection(Deinitable, ImplicitlyCopyable, Writable):
    """Auxiliary fields with ordered iteration and lookup.

    Use lookup for the first matching key and iteration to inspect every
    field in order. A valid missing key returns None. Malformed data can
    raise before a collection is available. Converting a tag also checks
    that its type matches the requested accessor.
    """

    def _display_tags(
        self, mut writer: Some[Writer], *, leading_tab: Bool = False
    ):
        var first = not leading_tab
        for tag in self:
            if not first:
                writer.write("\t")
            writer.write(tag)
            first = False

    comptime Element: TagValue
    """Type of a single auxiliary tag."""
    comptime Iter = Self
    """Iterator over the tags in storage order."""

    def __next__(mut self) raises StopIteration -> Self.Element:
        """Return the next auxiliary tag or raise StopIteration at the end."""
        ...

    def get(self, name: StringSpan) raises -> Optional[Self.Element]:
        """Look up a two-character tag name. Return None if absent and
        propagate decoding errors.
        """
        ...

    def __iter__(self) -> Self:
        """Visit auxiliary fields in storage order."""
        return self


@fieldwise_init
struct AlignmentArray[d: DType, o: ImmOrigin](
    ImplicitlyCopyable, Iterator, Sized, Writable
):
    """Borrow a B array. BAM indexing is constant time. Iterate SAM once for linear traversal.

    Parameters:
        d: Element type matching the stored array subtype.
        o: Lifetime of the backing alignment bytes.
    """

    # Compile-time members
    comptime Element = Scalar[Self.d]
    """Scalar type obtained by decoding an array element."""

    # Fields
    var _data: Span[Byte, Self.o]
    var _packed: Bool
    var _count: Int

    # Trait implementations
    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same text format as write_to() for this alignment array."""
        self.write_to(writer)

    def write_to(self, mut writer: Some[Writer]):
        """Format the array elements in tag order."""
        writer.write("[")
        var first = True
        for value in self:
            if not first:
                writer.write(", ")
            writer.write(value)
            first = False
        writer.write("]")

    # Operators
    def __iter__(self) -> Self:
        """Iterate a copy, leaving the original borrowed array intact."""
        return self

    def __next__(mut self) raises StopIteration -> Self.Element:
        """Return the next array element or raise StopIteration at the end."""
        if not self._count:
            raise StopIteration()
        var offset = 0
        var value = self._read(offset)
        self._data = self._data[offset:]
        self._count -= 1
        return value

    def __getitem__(self, i: Int) raises -> Scalar[Self.d]:
        """Read a zero-based element. Negative and past-end indices raise.

        Args:
            i: Zero-based element index.

        Returns:
            The decoded scalar at the requested position.

        Raises:
            If the index is outside the array.
        """
        if i < 0 or i >= self._count:
            raise Error("Invalid alignment array index")
        var offset = 0
        if self._packed:
            offset = i * _width(_subtype[Self.d]())
        else:
            for _ in range(i):
                while self._data[offset] != 44:
                    offset += 1
                offset += 1
        return self._read(offset)

    # Trait implementations
    def __len__(self) -> Int:
        """Return the number of elements.

        Returns:
            The element count, including zero for an empty array.
        """
        return self._count

    # Public methods
    def raw_bytes(self) -> Span[Byte, Self.o]:
        """Borrow just the elements, as SAM text or little-endian BAM bytes.

        Returns:
            A span excluding the subtype, count and leading separator.
        """
        return self._data

    # Private helpers
    def _append_to(self, mut dst: List[Scalar[Self.d]]):
        if not self._count:
            return
        comptime if Endian.native() == Endian.little:
            if self._packed:
                # The payload may be unaligned. Copy bytes to aligned list
                # storage without forming a typed pointer into the source.
                var offset = len(dst)
                var n = self._count * size_of[Scalar[Self.d]]()
                debug_assert(
                    n == len(self._data), "Invalid packed array extent"
                )
                dst.resize(offset + self._count, 0)
                unsafe_memcpy(
                    dest=dst.unsafe_ptr()
                    .unsafe_offset(offset)
                    .unsafe_bitcast[Byte](),
                    src=self._data.unsafe_ptr(),
                    count=n,
                )
                return
        dst.reserve(len(dst) + self._count)
        for value in self:
            dst.append(value)

    def _read(self, mut offset: Int) -> Scalar[Self.d]:
        comptime code = _subtype[Self.d]()
        var start = offset
        if self._packed:
            offset += _width(code)
        else:
            while offset < len(self._data) and self._data[offset] != 44:
                offset += 1
        var token = self._data[start:offset]
        if not self._packed and offset < len(self._data):
            offset += 1
        comptime if Self.d == DType.float32:
            return _float32(token, self._packed).cast[Self.d]()
        else:
            return Scalar[Self.d](_integer(code, token, self._packed))


def _write_tag[T: TagValue](tag: T, kind: StringSpan, mut writer: Some[Writer]):
    try:
        _serialize_tag(tag, kind, writer)
    except e:
        writer.write(t"<invalid tag: {e}>")


def _serialize_tag[
    T: TagValue
](tag: T, kind: StringSpan, mut writer: Some[Writer]) raises:
    writer.write(t"{tag.name()}:")
    if kind == "Z":
        writer.write(t"Z:{tag.as_string()}")
    elif kind == "H":
        writer.write(t"H:{tag.as_hex()}")
    elif kind == "A":
        writer.write(t"A:{chr(Int(tag.as_char()))}")
    elif kind == "f":
        writer.write(t"f:{Float32(tag.as_float())}")
    elif kind == "d":
        writer.write(t"d:{tag.as_float()}")
    elif kind == "B":
        tag._write_array(writer)
    else:
        writer.write(t"i:{tag.as_int()}")


@fieldwise_init
struct AlignmentTag[o: ImmOrigin](TagValue):
    """One validated native tag borrowed from an alignment.

    Parameters:
        o: Lifetime of the backing alignment bytes.
    """

    # Compile-time members
    comptime Text = StringSpan[origin=Self.o]
    """Text type used to expose borrowed tag values."""

    # Fields
    var _name: Span[Byte, Self.o]
    var _kind: Span[Byte, Self.o]
    var _value: Span[Byte, Self.o]
    var _packed: Bool

    # Trait implementations
    def write_repr_to(self, mut writer: Some[Writer]):
        """Display the tag name, type and value together."""
        self.write_to(writer)

    def write_to(self, mut writer: Some[Writer]):
        """Format the tag name, type and value for display."""
        _write_tag(self, self.kind(), writer)

    def _write_array(self, mut writer: Some[Writer]) raises:
        var subtype = self.subtype()
        writer.write(t"B:{subtype}")
        comptime for j in range(len(_DTYPES)):
            comptime d = _DTYPES[j]
            if subtype.as_bytes()[0] == _subtype[d]():
                for value in self.as_array[d]():
                    writer.write(",", value)

    def name(self) -> StringSpan[origin=Self.o]:
        """Return the two-character, case-sensitive tag name.

        Returns:
            A borrowed two-byte name.
        """
        return StringSpan(unsafe_from_utf8=self._name)

    def kind(self) -> StringSpan[origin=Self.o]:
        """Return the native type code, preserving BAM integer widths.

        Returns:
            A borrowed one-byte type code.
        """
        return StringSpan(unsafe_from_utf8=self._kind)

    def as_int(self) raises -> Int:
        """Read an integer, including unsigned BAM values through 4294967295.

        Returns:
            The sign- or zero-extended value.

        Raises:
            If the tag has a non-integer type.
        """
        var k = self._kind[0]
        _require_integer(k)
        return _integer(k, self._value, self._packed)

    def as_float(self) raises -> Float64:
        """Read an f value or the BAM double extension d.

        Returns:
            The stored precision widened to Float64.

        Raises:
            If the tag is neither f nor d.
        """
        if self._kind[0] != 100 and self._kind[0] != 102:
            raise Error("Expected floating-point tag")
        return self._float()

    def as_char(self) raises -> Byte:
        """Read the ASCII byte of an A tag.

        Returns:
            The original character code.

        Raises:
            If the tag type differs from A.
        """
        if self._kind[0] != 65:
            raise Error("Expected character tag")
        return self._value[0]

    def _with_z_bytes[
        T: Movable, E: Movable & Deinitable
    ](
        self, consume: Some[def(Span[Byte, _]) raises E -> T], var wrong_type: E
    ) raises E -> T:
        if self._kind[0] != 90:
            raise wrong_type^
        return consume(self._value)

    def as_string(self) raises -> StringSpan[origin=Self.o]:
        """Borrow the UTF-8 text of a Z tag, preserving spaces.

        Returns:
            A text span without the BAM terminator.

        Raises:
            If the type differs from Z or the value is invalid UTF-8.
        """
        if self._kind[0] != 90:
            raise Error("Expected string tag")
        return StringSpan(from_utf8=self._value)

    def as_hex(self) raises -> StringSpan[origin=Self.o]:
        """Borrow the validated hex digits of an H tag.

        Returns:
            The original hexadecimal text.

        Raises:
            If the tag type differs from H.
        """
        if self._kind[0] != 72:
            raise Error("Expected hex tag")
        return StringSpan(unsafe_from_utf8=self._value)

    def subtype(self) raises -> StringSpan[origin=Self.o]:
        """Return the B array element code c, C, s, S, i, I or f.

        Returns:
            A one-byte subtype span.

        Raises:
            If the tag type differs from B.
        """
        if self._kind[0] != 66:
            raise Error("Expected array tag")
        return StringSpan(unsafe_from_utf8=self._value[:1])

    def decode_array_into[d: DType](self, mut dst: List[Scalar[d]]) raises:
        """Decode a B array into reusable storage. Match the destination element
        type to the array subtype.
        """
        var values = self.as_array[d]()
        dst.clear()
        values._append_to(dst)

    # Public methods
    def raw_value(self) -> Span[Byte, Self.o]:
        """Borrow the native value including array metadata, without trailing NUL.

        Returns:
            The payload in the original text or binary encoding.
        """
        return self._value

    def as_array[d: DType](self) raises -> AlignmentArray[d, Self.o]:
        """Borrow a typed B array. The requested dtype must match the stored subtype.

        Parameters:
            d: Element type matching the stored array subtype.

        Returns:
            An array view sharing the tag's storage.

        Raises:
            If the tag is not a B array of the requested type.
        """
        if self._kind[0] != 66:
            raise Error("Expected array tag")
        if self._value[0] != _subtype[d]():
            raise Error("Wrong alignment array dtype")
        return self._array[d]()

    # Private helpers
    def _float(self) -> Float64:
        if self._kind[0] == 100:
            var bits = UInt64(_le32(self._value, 0)) | (
                UInt64(_le32(self._value, 4)) << 32
            )
            return bitcast[DType.float64](bits)
        return Float64(_float32(self._value, self._packed))

    def _array[d: DType](self) -> AlignmentArray[d, Self.o]:
        if self._packed:
            return AlignmentArray[d, Self.o](
                self._value[5:], True, _le32(self._value, 1)
            )
        var count = 0
        for c in self._value:
            count += Int(c == 44)
        return AlignmentArray[d, Self.o](
            self._value[min(2, len(self._value)) :], False, count
        )


struct AlignmentTags[o: ImmOrigin](Iterator, TagCollection):
    """Ordered access to native auxiliary fields without an index or copies.

    Parameters:
        o: Lifetime of the backing alignment bytes.
    """

    comptime Element = AlignmentTag[Self.o]
    """Type of a single auxiliary tag."""

    var _data: Span[Byte, Self.o]
    var _packed: Bool

    def write_to(self, mut writer: Some[Writer]):
        """Format the auxiliary fields in storage order."""
        self._display_tags(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Display all auxiliary fields in their stored order."""
        self.write_to(writer)

    def __init__(out self, data: Span[Byte, Self.o], packed: Bool) raises:
        """Check standalone auxiliary bytes before iteration. Pass True for
        packed BAM fields and False for SAM text.
        """
        from blazeseq.bam.decode import _check_aux
        from blazeseq.sam.scan import _check_tags

        if len(data):
            if packed:
                _ = _check_aux(data, 0, ByteRange(0, 0), False)
            else:
                _check_tags[True](data)
        self = Self(_checked=data, packed=packed)

    def __init__(out self, *, _checked: Span[Byte, Self.o], packed: Bool):
        """Borrow validated tag bytes for iteration. Keep the source alive and
        select packed only for binary BAM fields.
        """
        self._data = _checked
        self._packed = packed

    @inline(.always)
    def __next__(mut self) raises StopIteration -> Self.Element:
        """Return the next auxiliary tag or raise StopIteration at the end."""
        var d = self._data
        if not len(d):
            raise StopIteration()
        # AlignmentTags validated every boundary before exposing an iterator.
        if not self._packed:
            var end = memchr(d, 9, 5)
            if end < 0:
                end = len(d)
            self._data = d[min(end + 1, len(d)) :]
            return Self.Element(d[:2], d[3:4], d[5:end], False)

        var width = _width(d[2])
        var end = 3 + width
        if width:
            self._data = d[end:]
        elif d[2] == 66:
            end += 5 + _le32(d, 4) * _width(d[3])
            self._data = d[end:]
        else:
            # Validated Z and H payloads include a terminating NUL.
            end = memchr(d, 0, 3)
            self._data = d[end + 1 :]
        return Self.Element(d[:2], d[2:3], d[3:end], True)

    def get(self, name: StringSpan) raises -> Optional[AlignmentTag[Self.o]]:
        """Look up a valid two-byte name, returning None if absent.

        Args:
            name: Case-sensitive two-character tag name.

        Returns:
            The matching field or None when absent.

        Raises:
            If the name fails the SAM tag naming rules.
        """
        var first, second = _tag_key(name)
        for field in self:
            if field._name[0] == first and field._name[1] == second:
                return field
        return None


struct _TagNames(Movable):
    # First letter selects a word. The second letter or digit selects a bit.
    var seen: Array[UInt64, 52]

    def __init__(out self):
        self.seen = Array[UInt64, 52](fill=0)

    def add(mut self, a: Byte, b: Byte) raises:
        if self.mark(a, b):
            raise Error("Duplicate alignment tag")

    def mark(mut self, a: Byte, b: Byte) raises -> Bool:
        """Validate a key and return whether it was already present."""
        ref indices = global_constant[_TAG_INDICES]()
        var i = Int(indices[Int(a)])
        var j = indices[Int(b)]
        if i >= 52 or j >= 62:
            raise Error("Invalid alignment tag name")
        var bit = UInt64(1) << UInt64(j)
        var duplicate = (self.seen[i] & bit) != 0
        self.seen[i] |= bit
        return duplicate


def _tag_indices() -> Array[Byte, 256]:
    # The same table checks both columns. Only the second permits digits.
    var indices = Array[Byte, 256](fill=255)
    for i in range(26):
        indices[65 + i] = Byte(i)
        indices[97 + i] = Byte(26 + i)
    for i in range(10):
        indices[48 + i] = Byte(52 + i)
    return indices^


def _hex(data: Span[Byte, _]) raises:
    if len(data) % 2:
        raise Error("Odd-length hex tag")
    for ch in data:
        if not (48 <= ch <= 57 or 65 <= ch <= 70):
            raise Error("Invalid hex tag")


def _tag_widths() -> Array[Byte, 256]:
    # BAM scalar widths in bytes. Zero marks an unsupported type.
    var widths = Array[Byte, 256](fill=0)
    for code in [65, 67, 99]:  # A, C, c
        widths[code] = 1
    for code in [83, 115]:  # S, s
        widths[code] = 2
    for code in [73, 105, 102]:  # I, i, f
        widths[code] = 4
    widths[100] = 8  # d
    return widths^


def _width(kind: Byte) -> Int:
    return Int(global_constant[_TAG_WIDTHS]()[Int(kind)])


def _require_integer(kind: Byte) raises:
    # SAM i and all six BAM integer encodings.
    if (
        kind != 99
        and kind != 67
        and kind != 115
        and kind != 83
        and kind != 105
        and kind != 73
    ):
        raise Error("Expected integer tag")


def _tag_key(name: StringSpan) raises -> Tuple[Byte, Byte]:
    var key = name.as_bytes()
    if len(key) != 2 or not _valid_tag_name(key[0], key[1]):
        raise Error("Invalid alignment tag name")
    return key[0], key[1]


def _integer(kind: Byte, data: Span[Byte, _], packed: Bool) -> Int:
    if packed:
        if kind == 67:
            return Int(data[0])
        if kind == 99:
            return Int(Int8(data[0]))
        if kind == 115 or kind == 83:
            var x = Int(data[0]) | (Int(data[1]) << 8)
            return Int(Int16(x)) if kind == 115 else x
        var x = _le32(data, 0)
        return Int(Int32(x)) if kind == 105 else x
    # The SAM scanner has already checked sign, digits and subtype range.
    var n = 0
    var neg = data[0] == 45
    for b in data[Int(neg or data[0] == 43) :]:
        n = n * 10 + Int(b) - 48
    return -n if neg else n


def _float32(data: Span[Byte, _], packed: Bool) -> Float32:
    if packed:
        return bitcast[DType.float32](UInt32(_le32(data, 0)))
    # The checked SAM scan already accepted this exact token with atof.
    try:
        return Float32(atof(StringSpan(unsafe_from_utf8=data)))
    except:
        abort("Inconsistent validated SAM float")


def _subtype[d: DType]() -> Byte:
    comptime if d == DType.int8:
        return 99
    elif d == DType.uint8:
        return 67
    elif d == DType.int16:
        return 115
    elif d == DType.uint16:
        return 83
    elif d == DType.int32:
        return 105
    elif d == DType.uint32:
        return 73
    else:
        comptime assert d == DType.float32, "Unsupported alignment array dtype"
        return 102
