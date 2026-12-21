"""Ordered alignment header and reference dictionary."""

from .record import _Slice
from .fields import _valid_tag_name


@fieldwise_init
struct AlignmentHeaderField[o: ImmOrigin](ImplicitlyCopyable):
    """One header field borrowing a validated record.

    Parameters:
        o: Lifetime of the header bytes.
    """

    var _field: Span[Byte, Self.o]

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
struct AlignmentHeaderRecord[o: ImmOrigin](ImplicitlyCopyable):
    """A borrowed SAM header line from either alignment format.

    Parameters:
        o: Lifetime of the header bytes.
    """

    var _line: Span[Byte, Self.o]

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

    def __iter__(self) -> _HeaderFields[Self.o]:
        """Visit fields in input order.

        Returns:
            A field iterator, empty for comments.
        """
        return _HeaderFields(
            self._line, len(self._line) if self.kind() == "@CO" else 4
        )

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
struct _HeaderRecords[o: ImmOrigin](Movable):
    var lines: Span[List[Byte], Self.o]
    var offset: Int
    var kind: StringSpan[origin=ImmStaticOrigin]

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> AlignmentHeaderRecord[
        type_of(Span(self.lines[0])).origin
    ]:
        while self.offset < len(self.lines):
            var i = self.offset
            self.offset += 1
            var row = AlignmentHeaderRecord(Span(self.lines[i]))
            if not self.kind.byte_length() or row.kind() == self.kind:
                return row
        raise StopIteration()


@fieldwise_init
struct AlignmentReference[o: ImmOrigin](ImplicitlyCopyable):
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


struct AlignmentHeader(Movable):
    """Retain header lines as bytes without line terminators, in input order."""

    var lines: List[List[Byte]]
    """Header lines in input order without line endings."""
    var names: List[String]
    """Reference names in dictionary order."""
    var lengths: List[Int]
    """Reference lengths indexed by reference ID."""
    var read_groups: Dict[String, Int]
    """Map each @RG ID to its zero-based index in lines."""
    var programs: Dict[String, Int]
    """Map each @PG ID to its zero-based index in lines."""
    var _bytes: List[Byte]
    var _locations: List[_Slice]
    var _sequences: List[Int]
    var _ids: Dict[String, Int]
    var _version: Optional[Tuple[UInt32, UInt32]]
    var _allow_duplicate_fields: Bool
    var _sam: Bool  # Encoding of the reader that supplied this dictionary.

    def __init__(out self):
        """Create an empty header."""
        self.lines = List[List[Byte]]()
        self.names = List[String]()
        self.lengths = List[Int]()
        self.read_groups = Dict[String, Int]()
        self.programs = Dict[String, Int]()
        self._bytes = List[Byte]()
        self._locations = List[_Slice]()
        self._sequences = List[Int]()
        self._ids = Dict[String, Int]()
        self._version = None
        self._allow_duplicate_fields = False
        self._sam = True

    def records(self) -> _HeaderRecords[type_of(Span(self.lines)).origin]:
        """Visit all text records, including comments.

        Returns:
            A fresh iterator borrowing the original header lines.
        """
        return _HeaderRecords(Span(self.lines), 0, "")

    def is_empty(self) -> Bool:
        """Return whether both the text and binary dictionary are empty."""
        return not len(self.lines) and not len(self.names)

    def version(self) -> Optional[Tuple[UInt32, UInt32]]:
        """Return the numeric major and minor VN components, absent without HD.
        """
        return self._version

    def references(self) -> _References[origin_of(self)]:
        """Iterate all reference entries, including binary-only BAM entries."""
        return _References(Pointer(to=self), 0)

    def read_group_records(
        self,
    ) -> _HeaderRecords[type_of(Span(self.lines)).origin]:
        """Visit read groups in input order."""
        return _HeaderRecords(Span(self.lines), 0, "@RG")

    def program_records(
        self,
    ) -> _HeaderRecords[type_of(Span(self.lines)).origin]:
        """Visit programs in input order."""
        return _HeaderRecords(Span(self.lines), 0, "@PG")

    def comments(
        self,
    ) raises -> List[StringSpan[origin=type_of(Span(self.lines[0])).origin]]:
        """Borrow comment text in order. Invalid UTF-8 raises."""
        var result = List[
            StringSpan[origin=type_of(Span(self.lines[0])).origin]
        ]()
        for row in self.records():
            if case .some(text) = row.comment():
                result.append(text)
        return result^

    def program_roots(
        self,
    ) raises -> List[
        AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]
    ]:
        """Borrow programs without PP in header order."""
        var roots = List[
            AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]
        ]()
        for row in self.program_records():
            if not row.get("PP"):
                roots.append(row)
        return roots^

    def program_leaves(
        self,
    ) raises -> List[
        AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]
    ]:
        """Borrow terminal programs. Missing parents and cycles raise."""
        var rows = List[
            AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]
        ]()
        var ids = Dict[String, Int]()
        for row in self.program_records():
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
                var parent = ids.get(String(pp)).or_else(-1)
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
            AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]
        ]()
        for i in leaves:
            result.append(rows[i])
        return result^

    def _record(
        self, i: Int
    ) -> AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]:
        return AlignmentHeaderRecord(Span(self.lines[i]))

    def info(
        self,
    ) -> Optional[AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]]:
        """Access file metadata.

        Returns:
            The @HD record when present.
        """
        if len(self.lines) and self._record(0).kind() == "@HD":
            return self._record(0)
        return None

    def read_group(
        self, id: String
    ) -> Optional[AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]]:
        """Look up a read group.

        Args:
            id: Case-sensitive @RG identifier.

        Returns:
            Its @RG record or None.
        """
        if case .some(i) = self.read_groups.get(id):
            return self._record(i)
        return None

    def program(
        self, id: String
    ) -> Optional[AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]]:
        """Look up a program.

        Args:
            id: Case-sensitive @PG identifier, including a previous program's PP value.

        Returns:
            Its @PG record or None.
        """
        if case .some(i) = self.programs.get(id):
            return self._record(i)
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
        if id < 0 or id >= len(self._locations):
            return None
        var name = self._locations[id].get(Span(self._bytes))
        return AlignmentReference(
            id, StringSpan(unsafe_from_utf8=name), self.lengths[id]
        )

    def sequence(
        self, id: Int
    ) -> Optional[AlignmentHeaderRecord[type_of(Span(self.lines[0])).origin]]:
        """Find the original sequence dictionary record.

        Args:
            id: Zero-based reference ID.

        Returns:
            The @SQ record or None for an unknown ID or binary-only reference.
        """
        if id < 0 or id >= len(self._sequences):
            return None
        return self._record(self._sequences[id])

    def reference_id(self, name: String) -> Optional[Int]:
        """Look up a reference name in the ordered dictionary.

        Args:
            name: Case-sensitive reference name.

        Returns:
            Its zero-based ID, or None when absent.
        """
        return self._ids.get(name)

    def _add_reference(mut self, var name: String, length: Int) raises:
        if not name.byte_length() or length <= 0 or length > 2147483647:
            raise Error("Invalid reference name or length")
        if name in self._ids:
            raise Error("Duplicate reference name")
        self._ids[name] = len(self.names)
        var start = len(self._bytes)
        self._bytes.extend(name.as_bytes())
        self._locations.append(_Slice(start, len(self._bytes)))
        self.names.append(name^)
        self.lengths.append(length)


@fieldwise_init
struct _References[o: ImmOrigin](Movable):
    var header: Pointer[AlignmentHeader, Self.o]
    var index: Int

    def __iter__(var self) -> Self:
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> AlignmentReference[
        type_of(Span(self.header[]._bytes)).origin
    ]:
        if self.index >= len(self.header[].names):
            raise StopIteration()
        self.index += 1
        return self.header[].reference(self.index - 1).value()
