"""Shared validation and borrowed access for SAM and BAM auxiliary fields."""

from std.builtin.globals import global_constant
from std.memory import bitcast, unsafe_memcpy
from std.sys import Endian, size_of
from blazeseq.utils import memchr
from std.os import abort
from .fields import _valid_tag_name, _le32


def _tag_indices() -> Array[Byte, 256]:
    # The same table checks both columns. Only the second permits digits.
    var indices = Array[Byte, 256](fill=255)
    for i in range(26):
        indices[65 + i] = Byte(i)
        indices[97 + i] = Byte(26 + i)
    for i in range(10):
        indices[48 + i] = Byte(52 + i)
    return indices^


comptime _TAG_INDICES = _tag_indices()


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


comptime _TAG_WIDTHS = _tag_widths()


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


@fieldwise_init
struct AlignmentArray[d: DType, o: ImmOrigin](ImplicitlyCopyable, Sized):
    """Borrow a B array. BAM indexing is constant time. Iterate SAM once for linear traversal.

    Parameters:
        d: Element type matching the stored array subtype.
        o: Lifetime of the backing alignment bytes.
    """

    var _data: Span[Byte, Self.o]
    var _packed: Bool
    var _count: Int

    def __len__(self) -> Int:
        """Return the number of elements.

        Returns:
            The element count, including zero for an empty array.
        """
        return self._count

    def raw_bytes(self) -> Span[Byte, Self.o]:
        """Borrow just the elements, as SAM text or little-endian BAM bytes.

        Returns:
            A span excluding the subtype, count and leading separator.
        """
        return self._data

    def __iter__(self) -> _ArrayIter[Self.d, Self.o]:
        """Decode one value per step without materializing the array.

        Returns:
            A forward iterator over typed scalar values.
        """
        return _ArrayIter[Self.d, Self.o](self, 0)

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


@fieldwise_init
struct _ArrayIter[d: DType, o: ImmOrigin](Iterator):
    comptime Element = Scalar[Self.d]
    var array: AlignmentArray[Self.d, Self.o]
    var offset: Int

    def __next__(mut self) raises StopIteration -> Self.Element:
        if self.offset >= len(self.array._data):
            raise StopIteration()
        return self.array._read(self.offset)


trait TagValue(Deinitable, ImplicitlyCopyable):
    """Common scalar and text access on native and decoded tags."""

    comptime Text: Writable & Deinitable & ImplicitlyCopyable

    def name(self) -> Self.Text:
        ...

    def kind(self) -> Self.Text:
        ...

    def subtype(self) raises -> Self.Text:
        ...

    def _with_z_bytes[
        T: Movable, E: Movable & Deinitable
    ](
        self, consume: Some[def(Span[Byte, _]) raises E -> T], var wrong_type: E
    ) raises E -> T:
        """Borrow the Z payload for a parser with its own error type."""
        ...

    def as_string(self) raises -> Self.Text:
        ...

    def as_hex(self) raises -> Self.Text:
        ...

    def as_int(self) raises -> Int:
        ...

    def as_float(self) raises -> Float64:
        ...

    def as_char(self) raises -> Byte:
        ...

    def decode_array_into[d: DType](self, mut dst: List[Scalar[d]]) raises:
        """Replace dst with typed elements, preserving it on a type mismatch."""
        ...


trait TagIterator(Deinitable, Movable):
    """Iterate borrowed tag values."""

    comptime Element: TagValue

    def __next__(mut self) raises StopIteration -> Self.Element:
        ...


trait TagCollection(Deinitable, ImplicitlyCopyable):
    """Auxiliary fields with ordered iteration and lookup."""

    comptime Iter: TagIterator

    def __iter__(self) -> Self.Iter:
        ...

    def get(self, name: StringSpan) raises -> Optional[Self.Iter.Element]:
        ...


@fieldwise_init
struct AlignmentTag[o: ImmOrigin](TagValue):
    """One validated native tag borrowed from an alignment.

    Parameters:
        o: Lifetime of the backing alignment bytes.
    """

    comptime Text = StringSpan[origin=Self.o]
    var _name: Span[Byte, Self.o]
    var _kind: Span[Byte, Self.o]
    var _value: Span[Byte, Self.o]
    var _packed: Bool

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

    def raw_value(self) -> Span[Byte, Self.o]:
        """Borrow the native value including array metadata, without trailing NUL.

        Returns:
            The payload in the original text or binary encoding.
        """
        return self._value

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

    def _float(self) -> Float64:
        if self._kind[0] == 100:
            var bits = UInt64(_le32(self._value, 0)) | (
                UInt64(_le32(self._value, 4)) << 32
            )
            return bitcast[DType.float64](bits)
        return Float64(_float32(self._value, self._packed))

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

    def decode_array_into[d: DType](self, mut dst: List[Scalar[d]]) raises:
        """Decode a B array into reusable typed storage."""
        var values = self.as_array[d]()
        dst.clear()
        values._append_to(dst)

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


def _validate_tags(data: Span[Byte, _], packed: Bool) raises:
    from blazeseq.bam.decode import _check_aux
    from blazeseq.sam.scan import _check_tags
    from .record import _Slice

    if packed:
        _ = _check_aux(data, 0, _Slice(0, 0), False)
    else:
        _check_tags[True](data)


struct AlignmentTags[o: ImmOrigin](TagCollection):
    """Ordered access to native auxiliary fields without an index or copies.

    Parameters:
        o: Lifetime of the backing alignment bytes.
    """

    var _data: Span[Byte, Self.o]
    var _packed: Bool

    comptime Iter = _TagIter[Self.o]

    def __init__(out self, data: Span[Byte, Self.o], packed: Bool) raises:
        """Check standalone BAM (packed) or SAM auxiliary bytes before iteration.
        """
        _validate_tags(data, packed)
        self = Self(_checked=data, packed=packed)

    def __init__(out self, *, _checked: Span[Byte, Self.o], packed: Bool):
        self._data = _checked
        self._packed = packed

    def __iter__(self) -> _TagIter[Self.o]:
        """Visit every stored tag, including a physical BAM CG tag.

        Returns:
            An iterator over fields in record order.
        """
        return _TagIter(self._data, self._packed, 0)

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


@fieldwise_init
struct _TagIter[o: ImmOrigin](Iterator, TagIterator):
    comptime Element = AlignmentTag[Self.o]
    var data: Span[Byte, Self.o]
    var packed: Bool
    var offset: Int

    @inline(.always)
    def __next__(mut self) raises StopIteration -> Self.Element:
        var d = self.data
        var i = self.offset
        if i >= len(d):
            raise StopIteration()
        # AlignmentTags validated every boundary before exposing an iterator.
        var k = i + (2 if self.packed else 3)
        var start = i + (3 if self.packed else 5)
        var end = start
        if not self.packed:
            end = memchr(d, 9, start)
            if end < 0:
                end = len(d)
            self.offset = end + 1
        elif d[k] == 90 or d[k] == 72:
            end = memchr(d, 0, start)
            self.offset = end + 1
        else:
            if d[k] == 66:
                end += 5 + _le32(d, start + 1) * _width(d[start])
            else:
                end += _width(d[k])
            self.offset = end
        return Self.Element(
            d[i : i + 2], d[k : k + 1], d[start:end], self.packed
        )
