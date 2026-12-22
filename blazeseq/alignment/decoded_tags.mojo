"""Owned typed auxiliary values. Offsets survive list growth and owner moves."""

from std.memory import bitcast
from std.sys import size_of
from .fields import _valid_tag_name
from .tags import (
    TagValue,
    TagIterator,
    TagCollection,
    AlignmentTag,
    _subtype,
    _integer,
)

comptime _DTYPES = (
    DType.int8,
    DType.uint8,
    DType.int16,
    DType.uint16,
    DType.int32,
    DType.uint32,
    DType.float32,
)


@fieldwise_init
struct _Entry(Movable):
    # Keep fixed-size metadata inline. Only Z/H payloads use the text arena.
    var header: Array[Byte, 4]  # name, kind, array subtype or zero
    var value: Int  # scalar bits or offset into the corresponding pool
    var length: Int


struct _TagStore(Movable):
    var entries: List[_Entry]
    var text: List[Byte]
    var signed8: List[Int8]
    var unsigned8: List[UInt8]
    var signed16: List[Int16]
    var unsigned16: List[UInt16]
    var signed32: List[Int32]
    var unsigned32: List[UInt32]
    var floats: List[Float32]

    def __init__(out self):
        self.entries = List[_Entry]()
        self.text = List[Byte]()
        self.signed8 = List[Int8]()
        self.unsigned8 = List[UInt8]()
        self.signed16 = List[Int16]()
        self.unsigned16 = List[UInt16]()
        self.signed32 = List[Int32]()
        self.unsigned32 = List[UInt32]()
        self.floats = List[Float32]()

    def pool[d: DType](ref[_] self) -> ref[self] List[Scalar[d]]:
        comptime if d == DType.int8:
            return rebind[List[Scalar[d]]](self.signed8)
        elif d == DType.uint8:
            return rebind[List[Scalar[d]]](self.unsigned8)
        elif d == DType.int16:
            return rebind[List[Scalar[d]]](self.signed16)
        elif d == DType.uint16:
            return rebind[List[Scalar[d]]](self.unsigned16)
        elif d == DType.int32:
            return rebind[List[Scalar[d]]](self.signed32)
        elif d == DType.uint32:
            return rebind[List[Scalar[d]]](self.unsigned32)
        else:
            comptime assert d == DType.float32
            return rebind[List[Scalar[d]]](self.floats)

    def clear(mut self):
        self.entries.clear()
        self.text.clear()
        comptime for i in range(len(_DTYPES)):
            self.pool[_DTYPES[i]]().clear()

    def _copy_from(mut self, src: _TagStore, i: Int):
        # Preserve numeric bit patterns and rebase variable payloads.
        ref e = src.entries[i]
        var item = _Entry(e.header.copy(), e.value, e.length)
        if e.header[2] == 66:
            comptime for j in range(len(_DTYPES)):
                comptime d = _DTYPES[j]
                if e.header[3] == _subtype[d]():
                    ref dst = self.pool[d]()
                    item.value = len(dst)
                    dst.extend(
                        Span(src.pool[d]())[e.value : e.value + e.length]
                    )
        elif e.header[2] == 90 or e.header[2] == 72:
            item.value = len(self.text)
            self.text.extend(Span(src.text)[e.value : e.value + e.length])
        self.entries.append(item^)

    # Keep seven typed array conversions out of the scalar tag loop.
    @inline(.never)
    def _append_array(mut self, field: AlignmentTag, mut entry: _Entry):
        var subtype = field._value[0]
        entry.header[3] = subtype
        comptime for i in range(len(_DTYPES)):
            comptime d = _DTYPES[i]
            if subtype == _subtype[d]():
                ref dst = self.pool[d]()
                entry.value = len(dst)
                var values = field._array[d]()
                entry.length = len(values)
                values._append_to(dst)
                return

    @inline(.always)
    def append(mut self, field: AlignmentTag):
        var kind = field._kind[0]
        var entry = _Entry([field._name[0], field._name[1], kind, 0], 0, 0)
        if kind == 66:  # B
            self._append_array(field, entry)
        elif kind == 90 or kind == 72:  # Z, H
            entry.value = len(self.text)
            entry.length = len(field._value)
            self.text.extend(field._value)
        elif kind == 65:
            entry.value = Int(field._value[0])
        elif kind == 102 or kind == 100:
            comptime assert size_of[Int]() == size_of[Float64]()
            entry.value = Int(bitcast[DType.int64](field._float()))
        else:
            entry.value = _integer(kind, field._value, field._packed)
        self.entries.append(entry^)


@fieldwise_init
struct DecodedTag[o: ImmOrigin](TagValue):
    """Borrow one materialized auxiliary value from a DecodedAlignment."""

    var _store: Pointer[_TagStore, Self.o]
    var _index: Int
    # A tag can expose text from the inline header or the payload arena.
    # Both are interior borrows of the store, never of the iterator.
    comptime _TextOrigin = origin_of(
        Span[_TagStore, Self.o]()[0].entries[0].header,
        Span[_TagStore, Self.o]()[0].text[0],
    )
    comptime Text = StringSpan[origin=Self._TextOrigin]

    def _header(self) -> Span[Byte, Self._TextOrigin]:
        return Span(self._store[].entries[self._index].header)

    def _payload(self) -> Span[Byte, Self._TextOrigin]:
        ref entry = self._store[].entries[self._index]
        return Span(self._store[].text)[
            entry.value : entry.value + entry.length
        ]

    def _code(self) -> Byte:
        return self._store[].entries[self._index].header[2]

    def name(self) -> Self.Text:
        """Return the two-character key."""
        return Self.Text(unsafe_from_utf8=self._header()[:2])

    def kind(self) -> Self.Text:
        """Return the original scalar or container type code."""
        return Self.Text(unsafe_from_utf8=self._header()[2:3])

    def subtype(self) raises -> Self.Text:
        """Return the element code for a B array."""
        if self._code() != 66:
            raise Error("Expected array tag")
        return Self.Text(unsafe_from_utf8=self._header()[3:])

    def as_int(self) raises -> Int:
        """Return the signed or unsigned integer as a machine integer."""
        var k = self._code()
        if (
            k != 99
            and k != 67
            and k != 115
            and k != 83
            and k != 105
            and k != 73
        ):
            raise Error("Expected integer tag")
        return self._store[].entries[self._index].value

    def as_float(self) raises -> Float64:
        """Return an f or d value."""
        if self._code() != 102 and self._code() != 100:
            raise Error("Expected floating-point tag")
        return bitcast[DType.float64](
            Int64(self._store[].entries[self._index].value)
        )

    def as_char(self) raises -> Byte:
        """Return the ASCII byte for an A tag."""
        if self._code() != 65:
            raise Error("Expected character tag")
        return Byte(self._store[].entries[self._index].value)

    def _with_z_bytes[
        T: Movable, E: Movable & Deinitable
    ](
        self, consume: Some[def(Span[Byte, _]) raises E -> T], var wrong_type: E
    ) raises E -> T:
        if self._code() != 90:
            raise wrong_type^
        return consume(self._payload())

    def as_string(self) raises -> Self.Text:
        """Borrow Z text, validating UTF-8 at text access."""
        if self._code() != 90:
            raise Error("Expected string tag")
        return Self.Text(from_utf8=self._payload())

    def as_hex(self) raises -> Self.Text:
        """Borrow the validated hex digits of an H tag."""
        if self._code() != 72:
            raise Error("Expected hex tag")
        return Self.Text(unsafe_from_utf8=self._payload())

    def decode_array_into[d: DType](self, mut dst: List[Scalar[d]]) raises:
        """Copy the matching B array into reusable typed storage."""
        var values = self.as_array[d]()
        dst.clear()
        dst.extend(values)

    def as_array[
        d: DType
    ](self) raises -> Span[
        Scalar[d], type_of(Span(self._store[].pool[d]())).origin
    ]:
        """Borrow contiguous typed elements. The requested subtype must match.
        """
        if self.subtype().as_bytes()[0] != _subtype[d]():
            raise Error("Wrong alignment array dtype")
        ref entry = self._store[].entries[self._index]
        return Span(self._store[].pool[d]())[
            entry.value : entry.value + entry.length
        ]


struct DecodedTags[o: ImmOrigin](Sized, TagCollection):
    """Borrow ordered decoded tags until the owner is replaced."""

    var _store: Pointer[_TagStore, Self.o]

    var _start: Int
    var _end: Int

    def __init__(
        out self, p: Pointer[_TagStore, Self.o], start: Int = 0, end: Int = -1
    ):
        self._store = p
        self._start = start
        self._end = len(p[].entries) if end < 0 else end

    def __len__(self) -> Int:
        """Count logical fields."""
        return self._end - self._start

    comptime Iter = _DecodedTagIter[Self.o]

    def __iter__(self) -> _DecodedTagIter[Self.o]:
        """Visit tags in input order."""
        return _DecodedTagIter(self._store, self._start, self._end)

    def get(self, name: StringSpan) raises -> Optional[DecodedTag[Self.o]]:
        """Look up a case-sensitive two-character tag."""
        var key = name.as_bytes()
        if len(key) != 2 or not _valid_tag_name(key[0], key[1]):
            raise Error("Invalid alignment tag name")
        ref entries = self._store[].entries
        for i in range(self._start, self._end):
            ref h = entries[i].header
            if h[0] == key[0] and h[1] == key[1]:
                return DecodedTag(self._store, i)
        return None


@fieldwise_init
struct _DecodedTagIter[o: ImmOrigin](Iterator, TagIterator):
    comptime Element = DecodedTag[Self.o]
    var store: Pointer[_TagStore, Self.o]
    var index: Int
    var end: Int

    def __next__(mut self) raises StopIteration -> Self.Element:
        if self.index >= self.end:
            raise StopIteration()
        self.index += 1
        return Self.Element(self.store, self.index - 1)
