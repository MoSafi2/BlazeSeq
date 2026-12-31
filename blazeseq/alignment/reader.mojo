"""Alignment traversal shared by SAM, BAM and indexed queries."""

from blazeseq.errors import ParseError, _report_diagnostic
from blazeseq.io import VirtualOffset

from .decoded import DecodedAlignment, _DecodedPool
from .header import AlignmentHeader
from .pileup import Pileup
from .record import Alignment, _Core, _Layout

# Only decoded reads need scratch space for the validated field boundaries.
# Passing an unused layout on ordinary reads adds work to every query hit.
comptime _Checked[decoded: Bool] = Optional[_Layout] if decoded else type_of(
    None
)


trait _EncodedRecord(Alignment, Defaultable, Deinitable, Movable):
    """Reusable encoded storage returned by an alignment reader."""

    def _core(self) -> _Core:
        ...

    def validate(self) raises:
        """Check the encoded record and propagate validation errors."""
        ...


trait _AlignmentReader(Deinitable, Movable):
    """Common checked and convenience APIs for readers and indexed queries."""

    # Compile-time members
    comptime encoding: Int
    comptime Record: _EncodedRecord
    """Format-specific owner accepted by read_into()."""
    comptime _Row[borrow: MutOrigin]: _ReaderRow

    # Required methods
    def _next_view[
        decoded: Bool, borrow: MutOrigin
    ](
        ref[borrow] self, mut checked: _Checked[decoded]
    ) raises ParseError -> Optional[Self._Row[borrow]]:
        ...

    # Default implementations
    def pileup(var self) -> Pileup[Self]:
        """Stream columns from a coordinate-sorted reader or indexed query.

        Transfer a named source with `^` because the pileup reads ahead.
        A temporary such as `BamReader("reads.bam").pileup()` needs no sigil.
        For indexed queries, `hits^.pileup()` clips columns to the requested
        intervals. Finish using each column before advancing.

        Example:
            ```mojo
            from blazeseq import BamReader

            var reader = BamReader("reads.bam")
            var pileup = reader^.pileup()
            while case .some(column) = pileup.next_column():
                print(column.reference_id, column.position, len(column))
            ```
        """
        return Pileup[Self](self^)

    @inline(.always)
    def next_view[
        borrow: MutOrigin
    ](ref[borrow] self) raises ParseError -> Optional[Self._Row[borrow]]:
        """Borrow a SAM or BAM row until the reader advances.

        Use next_record() to keep an encoded copy or next_decoded() to edit it.
        None indicates clean EOF. Reading can raise ParseError and individual
        field access can detect additional malformed data.

        ```mojo
        from blazeseq import BamReader

        var reader = BamReader("reads.bam")
        while case .some(row) = reader.next_view():
            if case .some(tag) = row.tags().get("NM"):
                print(row.qname(), tag.as_int())
        ```
        """
        var unused = None
        return self._next_view[False](unused)

    def read_into(
        mut self, mut record: DecodedAlignment
    ) raises ParseError -> Bool:
        """Validate and decode into reusable storage. True replaces the previous
        row. False at EOF and a raised ParseError both preserve it, so process
        the destination only on success.
        """
        # Validate before query filtering and reuse the checked fields when decoding.
        var checked = Optional[_Layout]()
        guard case .some(row) = self._next_view[True](checked) else:
            return False
        row._decode_into(record, checked.value())
        return True

    def read_into(mut self, mut record: Self.Record) raises ParseError -> Bool:
        """Read into an owned encoded record without decoding all fields.
        Return True on success. EOF returns False and errors raise
        ParseError. Both preserve the previous record.
        """
        guard case .some(row) = self.next_view() else:
            return False
        _store_row(row, record)
        return True

    def views[borrow: MutOrigin](ref[borrow] self) -> _Views[Self, borrow]:
        """Iterate borrowed alignments. Report a parse error and stop."""
        return _Views(Pointer(to=self))

    def next_record(
        mut self,
    ) raises ParseError -> Optional[Self.Record]:
        """Return an independent encoded row or None at clean EOF. Field access
        can still fail. Choose `next_decoded()` for a fully checked, editable
        record.
        """
        if case .some(row) = self.next_view():
            comptime assert Self.Record == type_of(row).Record
            var result = Optional(row.to_record())
            return rebind[Optional[Self.Record]](result).take()
        return None

    def next_decoded(mut self) raises ParseError -> Optional[DecodedAlignment]:
        """Read and validate an independent alignment for editing.

        Return None at clean EOF and raise ParseError on invalid input. Use
        next_record() to retain the original encoded fields without decoding.

        ```mojo
        from blazeseq import BamReader

        var reader = BamReader("reads.bam")
        if case .some(var row) = reader.next_decoded():
            row.set_tag("ZZ", 7)
            print(row.tags().get("ZZ").value().as_int())
        ```
        """
        var record = DecodedAlignment()
        if self.read_into(record):
            return record^
        return None

    def records[src: MutOrigin](ref[src] self) -> _Records[Self, src]:
        """Yield independent encoded records. Report a parse error and stop."""
        return _Records(Pointer(to=self))

    def decoded_records[
        src: MutOrigin
    ](ref[src] self) -> _Records[Self, src, decoded=True]:
        """Yield independent decoded records. Report a parse error and stop."""
        return _Records[Self, src, decoded=True](Pointer(to=self))

    # Private helpers
    def _pileup_target(self, tid: Int, pos: Int, mut window: Int) -> Int:
        return pos


trait _ReaderRow(Alignment, Deinitable, ImplicitlyCopyable):
    comptime Record: _EncodedRecord

    comptime _Native: Movable

    def _append_encoded(self, mut batch: Self._Native) raises ParseError -> Int:
        ...

    def _append_decoded(
        self, mut pool: _DecodedPool, layout: _Layout
    ) raises ParseError -> Int:
        ...

    def to_record(self) -> Self.Record:
        """Copy the borrowed alignment into an independent encoded record."""
        ...

    def _store(self, mut record: Self.Record):
        ...

    def _decode_into(self, mut record: DecodedAlignment, layout: _Layout):
        ...


def _store_row[R: _ReaderRow, T: _EncodedRecord](row: R, mut dst: T):
    # The reader's owner is independent of the lifetime of the borrowed row.
    comptime assert R.Record == T
    row._store(rebind[R.Record](dst))


trait _IndexSource(_AlignmentReader):
    """A positioned reader that can supply index boundaries."""

    def header(ref[_] self) -> ref[self] AlignmentHeader:
        """Borrow the alignment header for interpreting reference IDs."""
        ...

    def _first_offset(self) -> VirtualOffset:
        ...

    def tell(self) -> VirtualOffset:
        """Return the current stream position for indexing."""
        ...


@fieldwise_init
struct _Records[R: _AlignmentReader, o: MutOrigin, decoded: Bool = False](
    IterableOwned, Iterator
):
    comptime Element = DecodedAlignment if Self.decoded else Self.R.Record
    comptime IteratorOwnedType = Self

    var src: Pointer[Self.R, Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    def __next__(mut self) raises StopIteration -> Self.Element:
        """Return the next owned record or stop after EOF or a diagnostic.
        Use next_record() to propagate errors.
        """
        try:
            comptime if Self.decoded:
                if case .some(var record) = self.src[].next_decoded():
                    return record^
            else:
                if case .some(var record) = self.src[].next_record():
                    return record^
        except err:
            _report_diagnostic(err)
        raise StopIteration()


@fieldwise_init
struct _Views[R: _AlignmentReader, o: MutOrigin](IterableOwned, Iterator):
    comptime Element = Self.R._Row[Self.o]
    comptime IteratorOwnedType = Self

    var src: Pointer[Self.R, Self.o]

    def __iter__(var self) -> Self:
        """Continue from the current reader position."""
        return self^

    def __next__(
        mut self,
    ) raises StopIteration -> Self.R._Row[Self.o]:
        """Return the next borrowed view or stop after EOF or a diagnostic.
        Use next_view() to propagate errors.
        """
        try:
            if case .some(row) = self.src[].next_view():
                return row
        except err:
            _report_diagnostic(err)
        raise StopIteration()
