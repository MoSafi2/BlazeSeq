"""Owned typed auxiliary values. Offsets survive list growth and owner moves."""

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
struct _Entry(ImplicitlyCopyable):
    # The text arena holds the name, kind and optional subtype or string.
    var key: Int
    var value: Int  # integer, character, or offset in the corresponding pool
    var length: Int
    var floating: Float64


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

    def append(mut self, field: AlignmentTag):
        var entry = _Entry(len(self.text), 0, 0, 0.0)
        self.text.extend(field._name)
        var kind = field._kind[0]
        self.text.append(kind)
        if kind == 66:  # B
            var subtype = field._value[0]
            self.text.append(subtype)
            comptime for i in range(len(_DTYPES)):
                comptime d = _DTYPES[i]
                if subtype == _subtype[d]():
                    ref dst = self.pool[d]()
                    entry.value = len(dst)
                    var values = field._array[d]()
                    entry.length = len(values)
                    dst.reserve(len(dst) + len(values))
                    for v in values:
                        dst.append(v)
        elif kind == 90 or kind == 72:  # Z, H
            entry.value = len(self.text)
            entry.length = len(field._value)
            self.text.extend(field._value)
        elif kind == 65:
            entry.value = Int(field._value[0])
        elif kind == 102 or kind == 100:
            entry.floating = field._float()
        else:
            entry.value = _integer(kind, field._value, field._packed)
        self.entries.append(entry)


@fieldwise_init
struct DecodedTag[o: ImmOrigin](TagValue):
    """Borrow one materialized auxiliary value from a DecodedAlignment."""

    var _store: Pointer[_TagStore, Self.o]
    comptime Text = StringSpan[
        origin=type_of(Span(Span[_TagStore, Self.o]()[0].text)).origin
    ]
    var _entry: _Entry

    def _code(self) -> Byte:
        return self._store[].text[self._entry.key + 2]

    def name(
        self,
    ) -> StringSpan[origin=type_of(Span(self._store[].text)).origin]:
        """Return the two-character key."""
        var i = self._entry.key
        return StringSpan(unsafe_from_utf8=Span(self._store[].text)[i : i + 2])

    def kind(
        self,
    ) -> StringSpan[origin=type_of(Span(self._store[].text)).origin]:
        """Return the original scalar or container type code."""
        var i = self._entry.key + 2
        return StringSpan(unsafe_from_utf8=Span(self._store[].text)[i : i + 1])

    def subtype(
        self,
    ) raises -> StringSpan[origin=type_of(Span(self._store[].text)).origin]:
        """Return the element code for a B array."""
        if self._code() != 66:
            raise Error("Expected array tag")
        var i = self._entry.key + 3
        return StringSpan(unsafe_from_utf8=Span(self._store[].text)[i : i + 1])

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
        return self._entry.value

    def as_float(self) raises -> Float64:
        """Return an f or d value."""
        if self._code() != 102 and self._code() != 100:
            raise Error("Expected floating-point tag")
        return self._entry.floating

    def as_char(self) raises -> Byte:
        """Return the ASCII byte for an A tag."""
        if self._code() != 65:
            raise Error("Expected character tag")
        return Byte(self._entry.value)

    def _with_z_bytes[
        T: Movable, E: Movable & Deinitable
    ](
        self, consume: Some[def(Span[Byte, _]) raises E -> T], var wrong_type: E
    ) raises E -> T:
        if self._code() != 90:
            raise wrong_type^
        var i = self._entry.value
        return consume(Span(self._store[].text)[i : i + self._entry.length])

    def as_string(
        self,
    ) raises -> StringSpan[origin=type_of(Span(self._store[].text)).origin]:
        """Borrow Z text, validating UTF-8 at text access."""
        if self._code() != 90:
            raise Error("Expected string tag")
        var i = self._entry.value
        return StringSpan(
            from_utf8=Span(self._store[].text)[i : i + self._entry.length]
        )

    def as_hex(
        self,
    ) raises -> StringSpan[origin=type_of(Span(self._store[].text)).origin]:
        """Borrow the validated hex digits of an H tag."""
        if self._code() != 72:
            raise Error("Expected hex tag")
        var i = self._entry.value
        return StringSpan(
            unsafe_from_utf8=Span(self._store[].text)[
                i : i + self._entry.length
            ]
        )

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
        var i = self._entry.value
        return Span(self._store[].pool[d]())[i : i + self._entry.length]


@fieldwise_init
struct DecodedTags[o: ImmOrigin](Sized, TagCollection):
    """Borrow ordered decoded tags until the owner is replaced."""

    var _store: Pointer[_TagStore, Self.o]

    def __len__(self) -> Int:
        """Count logical fields."""
        return len(self._store[].entries)

    comptime Iter = _DecodedTagIter[Self.o]

    def __iter__(self) -> _DecodedTagIter[Self.o]:
        """Visit tags in input order."""
        return _DecodedTagIter(self._store, 0)

    def get(self, name: StringSpan) raises -> Optional[DecodedTag[Self.o]]:
        """Look up a case-sensitive two-character tag."""
        var key = name.as_bytes()
        if len(key) != 2 or not _valid_tag_name(key[0], key[1]):
            raise Error("Invalid alignment tag name")
        for field in self:
            if field.name() == name:
                return field
        return None


@fieldwise_init
struct _DecodedTagIter[o: ImmOrigin](Iterator, TagIterator):
    comptime Element = DecodedTag[Self.o]
    var store: Pointer[_TagStore, Self.o]
    var index: Int

    def __next__(mut self) raises StopIteration -> Self.Element:
        if self.index >= len(self.store[].entries):
            raise StopIteration()
        self.index += 1
        return Self.Element(self.store, self.store[].entries[self.index - 1])
