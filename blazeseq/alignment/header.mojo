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
        """Write the field as SAM header text."""
        _write_header_text(writer, self._field)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same text format as write_to() for this alignment header field."""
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
        """Write one SAM header line."""
        _write_header_text(writer, self._line)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same text format as write_to() for this alignment header record."""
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
        """Write an @SQ entry containing the reference name and length."""
        writer.write(t"@SQ\tSN:{self.name}\tLN:{self.length}")

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same text format as write_to() for this alignment reference."""
        self.write_to(writer)


struct AlignmentHeader(Movable, Writable):
    """Own header records and the ordered reference dictionary.

    For references chr1 and chr2 in that order, chr2 has ID 1. Removing
    chr1 changes that ID to 0. Header edits do not rewrite encoded rows.
    Keep the original dictionary for decoding and resolve output IDs against
    the edited header. Reacquire borrowed names and lines after an edit.
    """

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
        """Write the header as SAM text in header order."""
        var first = True
        for line in self.records():
            if not first:
                writer.write("\n")
            writer.write(line)
            first = False

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same text format as write_to() for this alignment header."""
        self.write_to(writer)

    # Public methods
    @staticmethod
    def parse(text: StringSpan) raises -> Self:
        """Parse SAM header text, rejecting alignment rows.

        Pass only the header prefix. A data line after the last header record
        is an error. For a complete file, let SamReader locate the first row.

        ```mojo
        from blazeseq import AlignmentHeader

        var header = AlignmentHeader.parse("@SQ\tSN:chr1\tLN:1000\n")
        print(header.reference_count())
        ```
        """
        return Self._parse_bytes(text.as_bytes())

    @staticmethod
    def _parse_bytes(data: Span[Byte, _]) raises -> Self:
        from blazeseq.sam.scan import add_header_line

        var result = Self()
        result._bytes.extend(data)
        result._text_end = len(data)
        var start = 0
        while start < len(data):
            var end = start
            while end < len(data) and data[end] != 10:
                if data[end] == 13 and (
                    end + 1 == len(data) or data[end + 1] != 10
                ):
                    raise Error("Unexpected CR in SAM header")
                if data[end] == 0:
                    raise Error("NUL in SAM header")
                end += 1
            var stop = end
            if stop > start and data[stop - 1] == 13:
                stop -= 1
            add_header_line(result, data[start:stop], start)
            start = end + 1
        return result^

    def sam_bytes(self) raises -> List[Byte]:
        """Emit SAM header bytes in record order, synthesizing @SQ lines for
        binary-only references.
        """
        var data = List[Byte]()
        if self.info():
            data.extend(self.line(0))
            data.append(10)
        for reference in self.references():
            if case .some(row) = self.sequence(reference.id):
                data.extend(row._line)
            else:
                data.extend(String(reference).as_bytes())
            data.append(10)
        comptime for j in range(3):
            comptime kind: StaticString = ("@RG", "@PG", "@CO")[j]
            for row in self.records(kind):
                data.extend(row._line)
                if len(row._line) == 3:
                    data.append(9)
                data.append(10)
        return data^

    def copy(self) raises -> Self:
        """Create an independent editable header with normalized text."""
        var data = self.sam_bytes()
        return Self._parse_bytes(Span(data))

    def _edit(mut self, index: Int, line: StringSpan, insert: Bool) raises:
        # Rebuild offsets and validate before replacing the old dictionary.
        if (
            index < 0
            or index > self.line_count()
            or (not insert and index == self.line_count())
        ):
            raise Error("Invalid header line index")
        for c in line.as_bytes():
            if c == 10 or c == 13 or c == 0:
                raise Error("Invalid header line")
        var data = List[Byte]()
        for i in range(self.line_count() + 1):
            if i == index:
                if line:
                    data.extend(line.as_bytes())
                    data.append(10)
                if not insert:
                    continue
            if i < self.line_count():
                data.extend(self.line(i))
                data.append(10)
        if not len(self._sequences):
            for reference in self.references():
                data.extend(String(reference).as_bytes())
                data.append(10)
        self = Self._parse_bytes(Span(data))

    def replace_line(mut self, index: Int, line: StringSpan) raises:
        """Replace a zero-based line without its terminator. A failed edit leaves
        the header intact. After success, reacquire borrowed lines and names.
        """
        if not line:
            raise Error("Empty header record")
        self._edit(index, line, False)

    def remove_line(mut self, index: Int) raises:
        """Remove a zero-based line and rebuild the dictionary. Removing an @SQ
        line shifts later reference IDs.
        """
        self._edit(index, "", False)

    def add_line(mut self, line: StringSpan) raises:
        """Append one checked header record without a line terminator. Include its
        record marker and tab-separated fields.
        """
        if not line:
            raise Error("Empty header record")
        self._edit(self.line_count(), line, True)

    def set_field(
        mut self, index: Int, key: StringSpan, value: StringSpan
    ) raises:
        """Set a field on an existing line. An empty value requests removal and
        can invalidate a required field.
        """
        _header_value(key)
        _header_value(value)
        if key.byte_length() != 2 or not _valid_tag_name(
            key.as_bytes()[0], key.as_bytes()[1]
        ):
            raise Error("Invalid header key")
        var row = AlignmentHeaderRecord(self.line(index))
        if row.kind() == "@CO":
            raise Error("Replace the entire comment")
        var text = String(row.kind())
        for field in row:
            if field.name() != key:
                text.write("\t", field.name(), ":", field.value())
        if value:
            text.write("\t", key, ":", value)
        self.replace_line(index, text)

    def set_reference_field(
        mut self, name: StringSpan, key: StringSpan, value: StringSpan
    ) raises:
        """Select an @SQ record by its current name. Changing SN also changes the
        name used for subsequent lookups.
        """
        guard case .some(id) = self.reference_id(name) else:
            raise Error("Unknown reference")
        if not len(self._sequences):
            var normalized = self.copy()
            normalized.set_field(normalized._sequences[id], key, value)
            self = normalized^
        else:
            self.set_field(self._sequences[id], key, value)

    def remove_reference(mut self, name: StringSpan) raises:
        """Remove an @SQ entry by name. Removing ID 0 shifts ID 1 to 0. Remap both
        reference and mate IDs in existing records.
        """
        guard case .some(id) = self.reference_id(name) else:
            raise Error("Unknown reference")
        if not len(self._sequences):
            var normalized = self.copy()
            normalized.remove_line(normalized._sequences[id])
            self = normalized^
        else:
            self.remove_line(self._sequences[id])

    def set_version(mut self, major: Int, minor: Int) raises:
        """Set the SAM version using separate major and minor numbers, for example
        1 and 6 for VN:1.6.
        """
        var version = String(t"{major}.{minor}")
        if self.info():
            self.set_field(0, "VN", version)
        else:
            self._edit(0, String(t"@HD\tVN:{version}"), True)

    def add_reference(mut self, name: StringSpan, length: Int) raises:
        """Append a reference of the given length in bases. Its zero-based ID
        follows the existing dictionary entries.
        """
        _header_value(name)
        if self.reference_count() and not len(self._sequences):
            var normalized = self.copy()
            normalized.add_line(String(t"@SQ\tSN:{name}\tLN:{length}"))
            self = normalized^
            return
        self.add_line(String(t"@SQ\tSN:{name}\tLN:{length}"))

    def add_read_group(
        mut self, id: StringSpan, *, sample: StringSpan = ""
    ) raises:
        """Add a read group using the supplied identifier and metadata. Use the
        same identifier in the records’ RG tags.
        """
        _header_value(id)
        _header_value(sample)
        var line = String(t"@RG\tID:{id}")
        if sample:
            line.write("\tSM:", sample)
        self.add_line(line)

    def add_program(
        mut self, id: StringSpan, *, version: StringSpan = ""
    ) raises:
        """Add a program entry for a processing step. Supply the program ID
        and optionally its version.
        """
        _header_value(id)
        _header_value(version)
        var line = String(t"@PG\tID:{id}")
        if version:
            line.write("\tVN:", version)
        self.add_line(line)

    def add_comment(mut self, text: StringSpan) raises:
        """Add a comment from its text alone. The header supplies the @CO marker.
        """
        self.add_line(String(t"@CO\t{text}"))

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
        """Borrow a zero-based line without its terminator. Copy the text before
        editing the header if it must survive the edit.
        """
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
                    raise Error(t"Unknown previous program ID: {pp}")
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
        """Iterate from the current cursor position."""
        return self^

    def __next__(mut self) raises StopIteration -> Self.Element:
        """Return the next header field or raise StopIteration at the end."""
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
        """Iterate from the current cursor position."""
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> AlignmentHeaderRecord[Self.o]:
        """Return the next header line or raise StopIteration at the end."""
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
        """Iterate from the current cursor position."""
        return self^

    def __next__(mut self) raises StopIteration -> AlignmentReference[Self.o]:
        """Return the next reference in dictionary order or raise
        StopIteration at the end.
        """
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


def _header_value(value: StringSpan) raises:
    for c in value.as_bytes():
        if c == 9 or c == 10 or c == 13 or c == 0:
            raise Error("Invalid header value")
