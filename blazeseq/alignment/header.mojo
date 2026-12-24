"""Ordered alignment header and reference dictionary."""

from blazeseq._dict import _lookup
from blazeseq.io import ByteRange

from .fields import _valid_tag_name


def _write_header_text(mut writer: Some[Writer], data: Span[Byte, _]):
    try:
        writer.write(StringSpan(from_utf8=data))
    except:
        writer.write("<invalid UTF-8>")


@fieldwise_init
struct AlignmentHeaderField[o: ImmOrigin](ImplicitlyCopyable, Writable):
    """One header field borrowing a validated record.

    Parameters:
        o: Lifetime of the header bytes.
    """

    var _field: Span[Byte, Self.o]

    def write_to(self, mut writer: Some[Writer]):
        _write_header_text(writer, self._field)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    def name(self) -> StringSpan[origin=Self.o]:
        """Borrow the field name.

        Returns:
            The case-sensitive two-character key.
        """
        return StringSpan(unsafe_from_utf8=self._field[:2])

    def value_bytes(self) -> Span[Byte, Self.o]:
        """Borrow the original value without UTF-8 conversion."""
        return self._field[3:]

    def value(self) raises -> StringSpan[origin=Self.o]:
        """Read everything after the first colon.

        Returns:
            The original text, including embedded colons and spaces.

        Raises:
            If the value is invalid UTF-8.
        """
        return StringSpan(from_utf8=self.value_bytes())


@fieldwise_init
struct AlignmentHeaderRecord[o: ImmOrigin](ImplicitlyCopyable, Writable):
    """A borrowed SAM header line from either alignment format.

    Parameters:
        o: Lifetime of the header bytes.
    """

    var _line: Span[Byte, Self.o]

    def write_to(self, mut writer: Some[Writer]):
        _write_header_text(writer, self._line)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    def __iter__(self) -> _HeaderFields[Self.o]:
        """Visit fields in input order.

        Returns:
            A field iterator, empty for comments.
        """
        return _HeaderFields(
            self._line, len(self._line) if self.kind() == "@CO" else 4
        )

    def kind(self) -> StringSpan[origin=Self.o]:
        """Identify the record.

        Returns:
            The original @HD, @SQ, @RG, @PG or @CO prefix.
        """
        return StringSpan(unsafe_from_utf8=self._line[:3])

    def comment_bytes(self) -> Optional[Span[Byte, Self.o]]:
        """Borrow the exact comment bytes including embedded tabs."""
        if self.kind() != "@CO":
            return None
        return self._line[min(4, len(self._line)) :]

    def comment(self) raises -> Optional[StringSpan[origin=Self.o]]:
        """Read a free-form comment.

        Returns:
            All @CO text after the first tab, or None for other records.

        Raises:
            If the comment is invalid UTF-8.
        """
        if case .some(data) = self.comment_bytes():
            return StringSpan(from_utf8=data)
        return None

    def get(
        self, name: StringSpan
    ) raises -> Optional[StringSpan[origin=Self.o]]:
        """Find a field by its exact two-character name.

        Args:
            name: SAM header key such as SM, VN or PP.

        Returns:
            Borrowed text or None if absent.

        Raises:
            For an invalid key or invalid UTF-8 in the requested value.
        """
        var key = name.as_bytes()
        if len(key) != 2 or not _valid_tag_name(key[0], key[1]):
            raise Error("Invalid header field name")
        # Older SAM versions permit repeated keys. The last value wins.
        var found = Optional[AlignmentHeaderField[Self.o]](None)
        for field in self:
            if field.name() == name:
                found = field
        if case .some(field) = found:
            return field.value()
        return None


@fieldwise_init
struct AlignmentReference[o: ImmOrigin](ImplicitlyCopyable, Writable):
    """One reference in dictionary order, including binary-only BAM entries.

    Parameters:
        o: Lifetime of the reference name.
    """

    var id: Int
    """Zero-based dictionary index."""
    var name: StringSpan[origin=Self.o]
    """Borrowed reference name."""
    var length: Int
    """Reference length in bases."""

    def write_to(self, mut writer: Some[Writer]):
        writer.write("@SQ\tSN:", self.name, "\tLN:", self.length)

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)


struct AlignmentHeader(Movable, Writable):
    """Own contiguous header bytes and index records and names by offset."""

    # Fields
    var _lines: List[ByteRange]
    var _text_end: Int  # Binary-only reference names follow the raw text.
    var lengths: List[Int]
    """Reference lengths indexed by reference ID."""
    var read_groups: Dict[String, Int]
    """Map each @RG ID to its zero-based header record index."""
    var programs: Dict[String, Int]
    """Map each @PG ID to its zero-based header record index."""
    var _bytes: List[Byte]
    var _locations: List[ByteRange]
    var _sequences: List[Int]
    var _ids: Dict[String, Int]
    var _version: Optional[Tuple[UInt32, UInt32]]
    var _allow_duplicate_fields: Bool
    var _sam: Bool  # Encoding of the reader that supplied this dictionary.

    # Lifecycle methods
    def __init__(out self):
        """Create an empty header."""
        self._lines = List[ByteRange]()
        self._text_end = 0
        self.lengths = List[Int]()
        self.read_groups = Dict[String, Int]()
        self.programs = Dict[String, Int]()
        self._bytes = List[Byte]()
        self._locations = List[ByteRange]()
        self._sequences = List[Int]()
        self._ids = Dict[String, Int]()
        self._version = None
        self._allow_duplicate_fields = False
        self._sam = True

    def write_to(self, mut writer: Some[Writer]):
        var first = True
        for line in self.records():
            if not first:
                writer.write("\n")
            writer.write(line)
            first = False

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    # Public methods
    def raw_text(self) -> Span[Byte, type_of(Span(self._bytes)).origin]:
        """Borrow original SAM header bytes or the exact BAM l_text payload.

        Includes line endings and any BAM padding. Excludes the binary dictionary.
        """
        return Span(self._bytes)[: self._text_end]

    def line_count(self) -> Int:
        """Return the number of parsed header records, including comments."""
        return len(self._lines)

    def line(
        self, i: Int
    ) raises -> Span[Byte, type_of(Span(self._bytes)).origin]:
        """Borrow a zero-based header line without its terminator."""
        if i < 0 or i >= self.line_count():
            raise Error("Invalid header line index")
        return self._lines[i].get(Span(self._bytes))

    def reference_count(self) -> Int:
        """Return the dictionary size, including binary-only BAM references."""
        return len(self._locations)

    def records(
        self,
        kind: StringSpan[origin=ImmStaticOrigin] = "",
    ) -> _HeaderRecords[
        type_of(Span(self._bytes)).origin, type_of(Span(self._lines)).origin
    ]:
        """Visit text records in order, optionally filtered by kind such as @RG.

        Returns:
            A fresh iterator borrowing the original header lines.
        """
        return _HeaderRecords(Span(self._bytes), Span(self._lines), 0, kind)

    def is_empty(self) -> Bool:
        """Return whether both the text and binary dictionary are empty."""
        return not self.line_count() and not self.reference_count()

    def version(self) -> Optional[Tuple[UInt32, UInt32]]:
        """Return the numeric major and minor VN components, absent without HD.
        """
        return self._version

    def references(
        self,
    ) -> _References[
        type_of(Span(self._bytes)).origin,
        type_of(Span(self._locations)).origin,
        type_of(Span(self.lengths)).origin,
    ]:
        """Iterate all reference entries, including binary-only BAM entries."""
        return _References(
            Span(self._bytes), Span(self._locations), Span(self.lengths), 0
        )

    def comments(
        self,
    ) raises -> List[StringSpan[origin=type_of(Span(self._bytes)).origin]]:
        """Borrow comment text in order. Invalid UTF-8 raises."""
        var result = List[
            StringSpan[origin=type_of(Span(self._bytes)).origin]
        ]()
        for row in self.records():
            if case .some(text) = row.comment():
                result.append(text)
        return result^

    def program_roots(
        self,
    ) raises -> List[AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]]:
        """Borrow programs without PP in header order."""
        var roots = List[
            AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]
        ]()
        for row in self.records("@PG"):
            if not row.get("PP"):
                roots.append(row)
        return roots^

    def program_leaves(
        self,
    ) raises -> List[AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]]:
        """Borrow terminal programs. Missing parents and cycles raise."""
        var rows = List[
            AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]
        ]()
        var ids = Dict[String, Int]()
        for row in self.records("@PG"):
            guard case .some(id) = row.get("ID") else:
                raise Error("Missing program ID")
            ids[String(id)] = len(rows)
            rows.append(row)
        var n = len(rows)
        var parents = List[Int](length=n, fill=-1)
        var slots = List[Int](length=n, fill=0)
        var leaves = List[Int](capacity=n)
        for i in range(n):
            leaves.append(i)
            slots[i] = i
        for i in range(n):
            if case .some(pp) = rows[i].get("PP"):
                var parent = _lookup(ids, pp).or_else(-1)
                if parent < 0:
                    raise Error("Unknown previous program ID: ", pp)
                parents[i] = parent
                # Match noodles' IndexSet.swap_remove, even for branching chains.
                var slot = slots[parent]
                if slot >= 0:
                    var last = leaves.pop()
                    if slot < len(leaves):
                        leaves[slot] = last
                        slots[last] = slot
                    slots[parent] = -1
        # Each node has at most one parent. Mark paths iteratively so deep
        # chains take linear time and no stack space proportional to depth.
        var seen = List[Int](length=n, fill=-1)
        for i in range(n):
            var node = i
            while node >= 0 and seen[node] < 0:
                seen[node] = i
                node = parents[node]
            if node >= 0 and seen[node] == i:
                raise Error("Cycle in SAM program chain")
        var result = List[
            AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]
        ]()
        for i in leaves:
            result.append(rows[i])
        return result^

    def info(
        self,
    ) -> Optional[AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]]:
        """Access file metadata.

        Returns:
            The @HD record when present.
        """
        if self.line_count() and self.records()._at(0).kind() == "@HD":
            return self.records()._at(0)
        return None

    def read_group(
        self, id: StringSpan
    ) -> Optional[AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]]:
        """Look up a read group.

        Args:
            id: Case-sensitive @RG identifier.

        Returns:
            Its @RG record or None.
        """
        if case .some(i) = _lookup(self.read_groups, id):
            return self.records()._at(i)
        return None

    def program(
        self, id: StringSpan
    ) -> Optional[AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]]:
        """Look up a program.

        Args:
            id: Case-sensitive @PG identifier, including a previous program's PP value.

        Returns:
            Its @PG record or None.
        """
        if case .some(i) = _lookup(self.programs, id):
            return self.records()._at(i)
        return None

    def reference(
        self, id: Int
    ) -> Optional[AlignmentReference[type_of(Span(self._bytes)).origin]]:
        """Resolve a numeric reference ID in the text or binary dictionary.

        Args:
            id: Zero-based dictionary index.

        Returns:
            Name and length, or None outside the dictionary.
        """
        return self.references()._get(id)

    def sequence(
        self, id: Int
    ) -> Optional[AlignmentHeaderRecord[type_of(Span(self._bytes)).origin]]:
        """Find the original sequence dictionary record.

        Args:
            id: Zero-based reference ID.

        Returns:
            The @SQ record or None for an unknown ID or binary-only reference.
        """
        if id < 0 or id >= len(self._sequences):
            return None
        return self.records()._at(self._sequences[id])

    def reference_id(self, name: StringSpan) -> Optional[Int]:
        """Look up a reference name in the ordered dictionary.

        Args:
            name: Case-sensitive reference name.

        Returns:
            Its zero-based ID, or None when absent.
        """
        return _lookup(self._ids, name)

    # Private helpers
    def _dictionary(
        self,
    ) -> Tuple[
        Span[Byte, origin_of(self._bytes[0], self._locations[0])],
        Span[ByteRange, origin_of(self._bytes[0], self._locations[0])],
    ]:
        return Span(self._bytes), Span(self._locations)

    def _add_reference(mut self, location: ByteRange, length: Int) raises:
        if location.start == location.end or length <= 0 or length > 2147483647:
            raise Error("Invalid reference name or length")
        # SAM reserves leading '*' and '=' for missing and same-reference fields.
        var first = self._bytes[location.start]
        if first == 42 or first == 61:
            raise Error("Invalid reference name")
        var name = String(unsafe_from_utf8=location.get(Span(self._bytes)))
        if self._ids.insert(name^, self.reference_count()):
            raise Error("Duplicate reference name")
        self._locations.append(location)
        self.lengths.append(length)


@fieldwise_init
struct _HeaderFields[o: ImmOrigin](Iterator):
    comptime Element = AlignmentHeaderField[Self.o]

    var line: Span[Byte, Self.o]
    var offset: Int

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> Self.Element:
        var start = self.offset
        if start >= len(self.line):
            raise StopIteration()
        var i = start
        while i < len(self.line) and self.line[i] != 9:
            i += 1
        self.offset = i + 1
        return Self.Element(self.line[start:i])


@fieldwise_init
struct _HeaderRecords[o: ImmOrigin, l: ImmOrigin](Movable):
    var text: Span[Byte, Self.o]
    var lines: Span[ByteRange, Self.l]
    var offset: Int
    var kind: StringSpan[origin=ImmStaticOrigin]

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> AlignmentHeaderRecord[Self.o]:
        while self.offset < len(self.lines):
            var i = self.offset
            self.offset += 1
            var row = self._at(i)
            if not self.kind.byte_length() or row.kind() == self.kind:
                return row
        raise StopIteration()

    def _at(self, i: Int) -> AlignmentHeaderRecord[Self.o]:
        return AlignmentHeaderRecord(self.lines[i].get(self.text))


@fieldwise_init
struct _References[o: ImmOrigin, l: ImmOrigin, n: ImmOrigin](Movable):
    var text: Span[Byte, Self.o]
    var locations: Span[ByteRange, Self.l]
    var lengths: Span[Int, Self.n]
    var index: Int

    def __iter__(var self) -> Self:
        return self^

    def __next__(mut self) raises StopIteration -> AlignmentReference[Self.o]:
        guard case .some(entry) = self._get(self.index) else:
            raise StopIteration()
        self.index += 1
        return entry

    def _get(self, i: Int) -> Optional[AlignmentReference[Self.o]]:
        if i < 0 or i >= len(self.locations):
            return None
        return AlignmentReference(
            i, self.locations[i].text(self.text), self.lengths[i]
        )
