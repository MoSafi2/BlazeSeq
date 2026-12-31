"""Reusable, independently owned logical alignment fields."""

from blazeseq.bam.record import BamView
from blazeseq.io import ByteRange
from blazeseq.sam.record import SamView

from .decoded_tags import DecodedTags, _TagStore
from .fields import (
    AlignmentQuality,
    AlignmentSequence,
    BAM,
    CigarOp,
    CigarOperations,
    SAM,
    _CigarIter,
    _CigarStats,
)
from blazeseq.features import Position
from .header import AlignmentHeader
from .record import AlignmentFlags, _Core, _ParsedScalars, _Layout
from .tags import AlignmentTags


@fieldwise_init
struct DecodedCigar[o: ImmOrigin](
    CigarOperations, ImplicitlyCopyable, Writable
):
    """Borrow materialized CIGAR operations in constant time."""

    comptime Iter = _CigarIter[Self.o, packed=False, decoded=True]
    """Forward iterator over decoded operations."""
    comptime Checked = Self
    """Representation available after CIGAR validation."""
    comptime Cursor = Self.Iter
    """Cursor for reading one operation at a time."""

    var _ops: Span[CigarOp, Self.o]
    var _stats: _CigarStats

    def __getitem__(self, i: Int) raises -> CigarOp:
        """Read a zero-based operation by value. For `10M`, index 0 selects the
        whole run of ten bases.
        """
        if i < 0 or i >= len(self):
            raise Error("Invalid CIGAR index")
        return self._ops[i]

    def __iter__(self) -> Self.Iter:
        """Yield operations in stored order."""
        return Self.Iter(self._ops, 0)

    def checked(self) -> Self:
        """Return this already validated CIGAR."""
        return self

    def cursor(self) -> Self.Cursor:
        """Start reading operations at the beginning of the alignment."""
        return self.__iter__()

    def __len__(self) -> Int:
        """Return the number of logical operations."""
        return len(self._ops)

    def decode_into(self, mut dst: List[CigarOp]):
        """Copy already materialized operations into reusable storage."""
        dst.clear()
        dst.extend(self._ops)

    def query_length(self) -> Int:
        """Count query bases consumed, including soft clips."""
        return self._stats.query

    def reference_span(self) -> Int:
        """Count reference bases consumed, including skips."""
        return self._stats.span

    def write_repr_to(self, mut writer: Some[Writer]):
        """Format the CIGAR as a sequence of lengths and symbols."""
        self.write_to(writer)

    def write_to[w: Writer](self, mut writer: w):
        """Write the logical CIGAR string."""
        for op in self:
            writer.write(op)


struct DecodedAlignment(Movable, _ParsedScalars):
    """Own decoded fields, reusing storage across successful reads.

    A new owner represents an unmapped read with missing fields. Borrowed
    names, bases, scores, CIGARs and tags expire when the owner is replaced.

    Edit related fields together. Setters check their inputs individually.
    Call `validate()` when the sequence, scores and CIGAR agree again.

    ```mojo
    from blazeseq import DecodedAlignment

    var row = DecodedAlignment()
    row.set_sequence("AC")
    row.set_quality([30, 31])
    row.set_cigar("2M")
    row.validate()
    print(row.cigar())
    ```
    """

    # Compile-time members
    # type_of is unevaluated. A hypothetical owner borrowed at 'borrow'
    # projects the exact list origins without casting any field's lifetime.
    comptime Sequence[borrow: ImmOrigin] = type_of(
        Span[Self, borrow]()[0].sequence()
    )
    """ASCII bases borrowed from this owner."""
    comptime Quality[borrow: ImmOrigin] = type_of(
        Span[Self, borrow]()[0].quality()
    )
    """Phred scores borrowed from this owner."""
    comptime Cigar[borrow: ImmOrigin] = type_of(Span[Self, borrow]()[0].cigar())
    """Operations borrowed from this owner."""
    comptime Name[borrow: ImmOrigin] = type_of(Span[Self, borrow]()[0].qname())
    """Names share the owner's name storage."""
    comptime Tags[borrow: ImmOrigin] = type_of(Span[Self, borrow]()[0].tags())
    """Logical tag collection."""

    # Fields
    var _fields: _DecodedFields
    var _name: ByteRange
    var _reference: ByteRange
    var _mate: ByteRange
    var _scalars: _Core
    var _stats: _CigarStats

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        """Format one alignment for display. Use SamWriter or BamWriter for
        file output.
        """
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same alignment display format as write_to()."""
        self.write_to(writer)

    # Lifecycle methods
    def __init__(out self):
        """Create an empty reusable alignment."""
        self._fields = _DecodedFields()
        self._name = ByteRange(0, 0)
        self._reference = ByteRange(0, 0)
        self._mate = ByteRange(0, 0)
        self._scalars = _Core.missing()
        self._stats = _CigarStats(0, 0, 0)

    def __init__[o: ImmOrigin](out self, row: SamView[o]) raises:
        """Validate and decode a borrowed SAM row, copying its fields before the
        reader advances.
        """
        self = Self()
        self.replace(row)

    def __init__[
        o: ImmOrigin, h: ImmOrigin
    ](out self, row: BamView[o, h]) raises:
        """Validate and unpack a borrowed BAM row, copying its fields before the
        reader advances.
        """
        self = Self()
        self.replace(row)

    def __init__[o: ImmOrigin](out self, row: DecodedAlignmentView[o]):
        """Copy one decoded batch row into independent storage."""
        self = Self()
        self.replace(row)

    # Trait implementations
    def qname[
        borrow: ImmOrigin
    ](ref[borrow] self) -> StringSpan[
        origin=type_of(Span(self._fields.names)).origin
    ]:
        """Borrow the query name, empty if absent."""
        return self._name.text(Span(self._fields.names))

    def reference_name[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> StringSpan[
        origin=type_of(Span(self._fields.names)).origin
    ]:
        """Borrow the resolved reference name."""
        return self._reference.text(Span(self._fields.names))

    def mate_reference_name[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> StringSpan[
        origin=type_of(Span(self._fields.names)).origin
    ]:
        """Borrow the resolved mate reference name."""
        return self._mate.text(Span(self._fields.names))

    def _core(self) -> _Core:
        return self._scalars

    def sequence[
        borrow: ImmOrigin
    ](
        ref[borrow] self,
    ) -> AlignmentSequence[
        type_of(Span(self._fields.bases)).origin, SAM
    ]:
        """Borrow ASCII bases in stored orientation."""
        return Self.Sequence[borrow](
            Span(self._fields.bases), len(self._fields.bases)
        )

    def quality[
        borrow: ImmOrigin
    ](ref[borrow] self) -> AlignmentQuality[
        type_of(Span(self._fields.scores)).origin, phred33=False
    ]:
        """Borrow numeric Phred scores, empty when absent."""
        return Self.Quality[borrow](Span(self._fields.scores))

    def cigar[
        borrow: ImmOrigin
    ](ref[borrow] self) -> DecodedCigar[type_of(Span(self._fields.ops)).origin]:
        """Borrow logical operations including expanded long CIGARs."""
        return DecodedCigar(Span(self._fields.ops), self._stats)

    def tags[
        borrow: ImmOrigin
    ](ref[borrow] self) -> DecodedTags[origin_of(self._fields.tags)]:
        """Borrow ordered logical auxiliary fields."""
        return DecodedTags(Pointer(to=self._fields.tags))

    def validate(self) raises:
        """Check relationships between edited fields. For example, after
        shortening SEQ to two bases, shorten a present QUAL to two scores and
        check the CIGAR query length.
        """
        var n = len(self._fields.bases)
        if len(self._fields.scores) and len(self._fields.scores) != n:
            raise Error(
                "SEQ and QUAL lengths differ. "
                "Supply one score per base or an empty list for missing QUAL."
            )
        if n and self._stats.count and n != self._stats.query:
            raise Error(
                "CIGAR and SEQ lengths differ. "
                "Check the total length of M, I, S, = and X operations."
            )

    def _names(mut self, slot: Int, value: StringSpan):
        var names = List[Byte]()
        var name = _save(names, value) if slot == 0 else _save(
            names, self.qname()
        )
        var primary = _save(names, value) if slot == 1 else _save(
            names, self.reference_name()
        )
        var mate = _save(names, value) if slot == 2 else _save(
            names, self.mate_reference_name()
        )
        self._name = name
        self._reference = primary
        self._mate = mate
        self._fields.names = names^

    def set_qname(mut self, value: StringSpan) raises:
        """Validate and copy the query name alone. Omit the FASTQ header marker
        when converting a read.
        """
        if value.byte_length() > 254 or value == "*":
            raise Error("Invalid query name, use empty for missing")
        for c in value.as_bytes():
            if c < 33 or c > 126 or c == 64:
                raise Error("Invalid query name")
        self._names(0, value)

    def set_reference(mut self, header: AlignmentHeader, id: Int) raises:
        """Set the reference by zero-based dictionary ID. Use the name overload
        when moving between differently ordered headers.
        """
        if case .some(r) = header.reference(id):
            self._names(1, r.name)
            self._scalars.ref_id = id
        else:
            raise Error("Unknown reference")

    def set_reference(
        mut self, header: AlignmentHeader, name: StringSpan
    ) raises:
        """Resolve the exact reference name in the header. An unknown name raises
        an error.
        """
        self.set_reference(header, header.reference_id(name).or_else(-1))

    def set_mate_reference(mut self, header: AlignmentHeader, id: Int) raises:
        """Set the mate reference by zero-based dictionary ID from the supplied
        header. Set its position separately.
        """
        if case .some(r) = header.reference(id):
            self._names(2, r.name)
            self._scalars.mate_id = id
        else:
            raise Error("Unknown mate reference")

    def set_mate_reference(
        mut self, header: AlignmentHeader, name: StringSpan
    ) raises:
        """Resolve the mate reference by name in the supplied header. An unknown
        name raises an error.
        """
        self.set_mate_reference(header, header.reference_id(name).or_else(-1))

    def clear_reference(mut self):
        """Clear the reference assignment for this alignment."""
        self._names(1, "")
        self._scalars.ref_id = -1

    def clear_mate_reference(mut self):
        """Clear the reference assignment for the mate."""
        self._names(2, "")
        self._scalars.mate_id = -1

    def set_flags(mut self, bits: UInt16):
        """Replace the entire SAM flag mask with the supplied bits."""
        self._scalars.flags = AlignmentFlags(bits)

    def set_flags(mut self, flags: AlignmentFlags):
        """Replace the entire flag mask using a typed set of alignment flags."""
        self._scalars.flags = flags

    def set_template_length(mut self, value: Int32):
        """Set the signed template length in bases."""
        self._scalars.tlen = value

    def set_mapping_quality(mut self, value: Byte):
        """Set MAPQ. Use 255 to mark mapping quality unavailable."""
        self._scalars.mapq = value

    def set_position(mut self, value: Optional[Position]) raises:
        """Set the one-based alignment position. Pass None for a missing position,
        never zero.
        """
        self._scalars.pos = _checked_position(value)

    def set_mate_position(mut self, value: Optional[Position]) raises:
        """Set the mate’s one-based position independently of this read’s start.
        Pass None to clear it.
        """
        self._scalars.mate_pos = _checked_position(value)

    def set_sequence(mut self, bases: StringSpan) raises:
        """Copy validated bases. After a length change, reconcile QUAL and CIGAR
        before calling `validate()`.
        """
        from .fields import _valid_sequence

        if not _valid_sequence(bases.as_bytes()):
            raise Error("Invalid sequence")
        self._fields.bases.clear()
        self._fields.bases.extend(bases.as_bytes())

    def set_quality(mut self, scores: List[Byte]) raises:
        """Copy numeric Phred scores in query order. Supply 30 for a score of 30,
        rather than its ASCII encoding. Values above 93 raise.
        """
        for score in scores:
            if score > 93:
                raise Error("Invalid Phred score")
        self._fields.scores.clear()
        self._fields.scores.extend(Span(scores))

    def set_cigar(mut self, text: StringSpan) raises:
        """Parse CIGAR text and recompute length statistics. Check agreement with
        SEQ using `validate()` after editing.
        """
        from blazeseq.sam.scan import _check_cigar

        var data = text.as_bytes()
        self._stats = _check_cigar(data, 0)
        self._fields.ops.clear()
        for op in _CigarIter[origin_of(data[0]), False](data, 0):
            self._fields.ops.append(op)

    def set_tag(mut self, key: StringSpan, value: Int) raises:
        """Add or replace an integer tag by two-character key, for example
        `set_tag("NM", 2)`.
        """
        from .tags import _tag_key

        _ = _tag_key(key)
        self.set_tag_field(String(t"{key}:i:{value}"))

    def set_tag(mut self, key: StringSpan, value: StringSpan) raises:
        """Store a string as a Z tag. Use `set_tag_field()` for a typed character
        or hexadecimal field.
        """
        from .tags import _tag_key

        _ = _tag_key(key)
        self.set_tag_field(String(t"{key}:Z:{value}"))

    def set_tag(mut self, key: StringSpan, value: Float32) raises:
        """Add or replace a floating-point tag. Pass the numeric value without a
        SAM type prefix.
        """
        from .tags import _tag_key

        _ = _tag_key(key)
        self.set_tag_field(String(t"{key}:f:{value}"))

    def set_tag[
        d: DType
    ](mut self, key: StringSpan, values: List[Scalar[d]]) raises:
        """Set a SAM B array. The list element type selects the subtype, for
        example Int32 for signed 32-bit elements.
        """
        from .tags import _tag_key, _subtype

        _ = _tag_key(key)
        var field = String(t"{key}:B:{chr(Int(_subtype[d]()))}")
        for value in values:
            field.write(",", value)
        self.set_tag_field(field)

    def set_tag_field(mut self, field: StringSpan) raises:
        """Parse a complete SAM field such as `XY:A:T`. Include the key and type
        here, unlike the separate arguments to `set_tag()`.
        """
        for c in field.as_bytes():
            if c == 9 or c == 10 or c == 13:
                raise Error("Expected one auxiliary field")
        var tags = AlignmentTags(field.as_bytes(), False)
        for tag in tags:
            self._edit_tag(tag.name(), field)

    def remove_tag(mut self, key: StringSpan) raises:
        """Remove a tag by its two-character name. An invalid key raises an
        error.
        """
        from .tags import _tag_key

        _ = _tag_key(key)
        self._edit_tag(key, "")

    def _edit_tag(mut self, key: StringSpan, field: StringSpan):
        var dst = _TagStore()
        var found = False
        for tag in self.tags():
            if tag.name() == key:
                found = True
                for replacement in AlignmentTags(
                    _checked=field.as_bytes(), packed=False
                ):
                    dst.append(replacement)
            else:
                dst._copy_from(self._fields.tags, tag._index)
        if not found:
            for replacement in AlignmentTags(
                _checked=field.as_bytes(), packed=False
            ):
                dst.append(replacement)
        self._fields.tags = dst^

    # Public methods
    def replace[o: ImmOrigin](mut self, row: DecodedAlignmentView[o]):
        """Retain a decoded row without re-parsing BAM."""
        ref fields = self._fields
        fields.names.clear()
        self._name = _save(fields.names, row.qname())
        self._reference = _save(fields.names, row.reference_name())
        self._scalars = row._core()
        # Headerless SAM can assign -1 to two different names.
        self._mate = (
            self._reference if row.reference_name()
            == row.mate_reference_name() else _save(
                fields.names, row.mate_reference_name()
            )
        )
        row.sequence().decode_into(fields.bases)
        row.quality().decode_into(fields.scores)
        var cigar = row.cigar()
        cigar.decode_into(fields.ops)
        self._stats = cigar._stats
        fields.tags.clear()
        var tags = row.tags()
        for i in range(tags._start, tags._end):
            fields.tags._copy_from(tags._store[], i)

    def replace[o: ImmOrigin](mut self, row: SamView[o]) raises:
        """Validate and decode into this owner. A rejected row leaves all previous
        fields intact.
        """
        row.validate()
        row._decode_into(self, row._layout)

    def replace[
        o: ImmOrigin, h: ImmOrigin
    ](mut self, row: BamView[o, h]) raises:
        """Validate and decode into this owner. A rejected row leaves all previous
        fields intact.
        """
        row._decode_into(self, row._checked_layout())

    # Private helpers
    def _replace[
        e: Int
    ](
        mut self,
        data: Span[Byte, _],
        references: Span[Byte, _],
        layout: _Layout,
    ):
        self._fields.clear()
        self._name, self._reference, self._mate = self._fields.append[e](
            data, references, layout
        )
        self._scalars = layout.core
        self._stats = layout.stats


@fieldwise_init
struct DecodedAlignmentView[o: ImmOrigin](ImplicitlyCopyable, _ParsedScalars):
    """Borrow decoded fields from a batch. Finish using the row before clearing or
    reusing its pool.
    """

    # Compile-time members
    comptime Name[b: ImmOrigin] = type_of(Span[Self, b]()[0].qname())
    """Text representation for borrowed alignment names."""
    comptime Tags[b: ImmOrigin] = type_of(Span[Self, b]()[0].tags())
    """Collection of auxiliary fields borrowed from the decoded row."""
    comptime Sequence[b: ImmOrigin] = type_of(Span[Self, b]()[0].sequence())
    """Borrowed representation of decoded sequence bases."""
    comptime Quality[b: ImmOrigin] = type_of(Span[Self, b]()[0].quality())
    """Numeric quality representation for this row."""
    comptime Cigar[b: ImmOrigin] = type_of(Span[Self, b]()[0].cigar())
    """Representation of decoded alignment operations."""

    # Fields
    var _pool: Pointer[_DecodedPool, Self.o]
    var _index: Int  # One-based in the pool, after the zero entry.

    # Trait implementations
    def write_to(self, mut writer: Some[Writer]):
        """Format one alignment for display. Use SamWriter or BamWriter for
        file output.
        """
        self._display_row(writer)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same alignment display format as write_to()."""
        self.write_to(writer)

    def to_record(self) -> DecodedAlignment:
        """Copy this row into independent, editable storage."""
        return DecodedAlignment(self)

    def validate(self) raises:
        """Batch decoding has already checked every field."""
        pass

    def _core(self) -> _Core:
        return self._pool[].index[self._index].core

    def qname[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].fields.names)).origin
    ]:
        """Borrow the query name from the decoded row."""
        ref pool = self._pool[]
        var start = Int(pool.index[self._index - 1].names)
        var end = Int(pool.index[self._index].name)
        return ByteRange(start, end).text(Span(pool.fields.names))

    def reference_name[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].fields.names)).origin
    ]:
        """Borrow the name of the aligned reference."""
        ref m = self._pool[].index[self._index]
        return ByteRange(Int(m.name), Int(m.ref_end)).text(
            Span(self._pool[].fields.names)
        )

    def mate_reference_name[
        b: ImmOrigin
    ](ref[b] self) -> StringSpan[
        origin=type_of(Span(self._pool[].fields.names)).origin
    ]:
        """Borrow the mate’s reference name."""
        ref m = self._pool[].index[self._index]
        return ByteRange(Int(m.mate_start), Int(m.names)).text(
            Span(self._pool[].fields.names)
        )

    def sequence[
        b: ImmOrigin
    ](ref[b] self) -> AlignmentSequence[
        type_of(Span(self._pool[].fields.bases)).origin, SAM
    ]:
        """Borrow decoded query bases without copying."""
        ref pool = self._pool[]
        var start = Int(pool.index[self._index - 1].bases)
        var end = Int(pool.index[self._index].bases)
        return Self.Sequence[b](Span(pool.fields.bases)[start:end], end - start)

    def quality[
        b: ImmOrigin
    ](ref[b] self) -> AlignmentQuality[
        type_of(Span(self._pool[].fields.scores)).origin, False
    ]:
        """Borrow decoded Phred scores in query order."""
        ref pool = self._pool[]
        var start = Int(pool.index[self._index - 1].scores)
        var end = Int(pool.index[self._index].scores)
        return Self.Quality[b](Span(pool.fields.scores)[start:end])

    def cigar[
        b: ImmOrigin
    ](ref[b] self) -> DecodedCigar[
        type_of(Span(self._pool[].fields.ops)).origin
    ]:
        """Borrow decoded operations in alignment order."""
        ref pool = self._pool[]
        ref m = pool.index[self._index]
        var start = Int(pool.index[self._index - 1].ops)
        return DecodedCigar(
            Span(pool.fields.ops)[start : Int(m.ops)],
            _CigarStats(Int(m.ops) - start, m.query, m.span),
        )

    def tags[
        b: ImmOrigin
    ](ref[b] self) -> DecodedTags[origin_of(self._pool[].fields.tags)]:
        """Borrow the auxiliary fields on this row."""
        ref pool = self._pool[]
        var start = Int(pool.index[self._index - 1].tags)
        var end = Int(pool.index[self._index].tags)
        return DecodedTags(Pointer(to=pool.fields.tags), start, end)


# Cumulative field ends. Mate may refer to this row's reference.
@fieldwise_init
struct _RowEnds(ImplicitlyCopyable):
    var core: _Core
    var query: Int
    var span: Int
    var name: UInt32
    var ref_end: UInt32
    var mate_start: UInt32
    var names: UInt32
    var bases: UInt32
    var scores: UInt32
    var ops: UInt32
    var tags: UInt32


struct DecodedAlignmentBatch(Movable, Sized):
    """Keep decoded rows in pooled storage for repeated field access.

    Use a native SamBatch or BamBatch to keep the encoded representation.
    A decoded batch owns its field pools and survives the next batch read.
    Rows borrow those pools. To retain just one row, append it to another
    decoded batch before reusing this one.
    """

    var _groups: List[_DecodedPool]

    def __init__(out self):
        """Create an empty batch ready to receive alignment records."""
        self._groups = List[_DecodedPool]()

    def __getitem__(self, i: Int) raises -> type_of(self._row(0, 0)):
        """Borrow a zero-based row in logarithmic time in the group count. Keep
        the batch alive while reading its fields.
        """
        if i < 0 or i >= len(self):
            raise Error("Invalid decoded batch index")
        var lo = 0
        var hi = len(self._groups) - 1
        while lo < hi:
            var mid = (lo + hi) // 2
            if self._groups[mid].end <= i:
                lo = mid + 1
            else:
                hi = mid
        return self._row(lo, i - (self._groups[lo - 1].end if lo else 0))

    def __iter__(ref[_] self) -> _DecodedRows[origin_of(self)]:
        """Iterate over borrowed rows in input order."""
        return _DecodedRows(Pointer(to=self), 0, 0)

    def __len__(self) -> Int:
        """Count alignment records in the batch."""
        return self._groups[len(self._groups) - 1].end if len(
            self._groups
        ) else 0

    def clear(mut self):
        """Keep the first field pool for reuse and release additional groups."""
        while len(self._groups) > 1:
            _ = self._groups.pop()
        if len(self._groups):
            ref pool = self._groups[0]
            pool.end = 0
            pool.fields.clear()
            var zero = pool.index[0]
            pool.index.resize(1, zero)

    def append(mut self, row: DecodedAlignment) raises:
        """Validate an edited record and copy its fields into this batch. The
        caller can then reuse the record.
        """
        row.validate()
        self._append_fields(
            row._core(),
            row.qname(),
            row.reference_name(),
            row.mate_reference_name(),
            row.sequence()._bytes,
            row.quality()._bytes,
            row.cigar(),
            row.tags(),
        )

    def append[o: ImmOrigin](mut self, row: DecodedAlignmentView[o]) raises:
        """Copy a borrowed decoded row into this pool without re-encoding it. The
        source batch can then be released.
        """
        self._append_fields(
            row._core(),
            row.qname(),
            row.reference_name(),
            row.mate_reference_name(),
            row.sequence()._bytes,
            row.quality()._bytes,
            row.cigar(),
            row.tags(),
        )

    def _ensure_pool(mut self):
        if not len(self._groups):
            self._groups.append(_DecodedPool())

    def _decode[o: ImmOrigin](mut self, row: SamView[o]) raises:
        row.validate()
        self._ensure_pool()
        _ = row._append_decoded(self._groups[0], row._layout)

    def _decode[
        o: ImmOrigin, h: ImmOrigin
    ](mut self, row: BamView[o, h]) raises:
        var layout = row._checked_layout()
        self._ensure_pool()
        _ = row._append_decoded(self._groups[0], layout)

    def _append_fields(
        mut self,
        core: _Core,
        name: StringSpan,
        reference: StringSpan,
        mate: StringSpan,
        seq: Span[Byte, _],
        qual: Span[Byte, _],
        cigar: DecodedCigar[_],
        tags: DecodedTags[_],
    ) raises:
        self._ensure_pool()
        ref pool = self._groups[len(self._groups) - 1]
        ref fields = pool.fields
        var same = reference == mate
        if (
            max(
                len(fields.names)
                + len(name.as_bytes())
                + len(reference.as_bytes())
                + (0 if same else len(mate.as_bytes())),
                len(fields.bases) + len(seq),
                len(fields.scores) + len(qual),
                len(fields.ops) + len(cigar),
                len(fields.tags.entries) + len(tags),
            )
            > 0xFFFFFFFF
        ):
            raise Error("Decoded row exceeds field pool capacity")
        var q = _save(fields.names, name)
        var r = _save(fields.names, reference)
        var m = r if same else _save(fields.names, mate)
        fields.bases.extend(seq)
        fields.scores.extend(qual)
        fields.ops.extend(cigar._ops)
        for i in range(tags._start, tags._end):
            fields.tags._copy_from(tags._store[], i)
        pool._finish(core, cigar._stats, q, r, m)
        pool.end += 1

    def _row(
        self, group: Int, i: Int
    ) -> DecodedAlignmentView[origin_of(self._groups[0])]:
        return DecodedAlignmentView(Pointer(to=self._groups[group]), i + 1)


@fieldwise_init
struct _DecodedRows[o: ImmOrigin](Movable):
    var batch: Pointer[DecodedAlignmentBatch, Self.o]
    var group: Int
    var i: Int

    def __next__(
        mut self,
    ) raises StopIteration -> type_of(self.batch[]._row(0, 0)):
        """Return the next borrowed row or raise StopIteration at the end."""
        if self.group == len(self.batch[]._groups) or not len(
            self.batch[]._groups[self.group]
        ):
            raise StopIteration()
        var row = self.batch[]._row(self.group, self.i)
        self.i += 1
        if self.i == len(self.batch[]._groups[self.group]):
            self.group += 1
            self.i = 0
        return row


struct _DecodedPool(Movable, Sized):
    # Cumulative row end, assigned when the batch takes this pool.
    var end: Int
    var index: List[_RowEnds]
    var fields: _DecodedFields

    def __init__(out self):
        self.end = 0
        # Entry zero supplies the start offsets for the first row.
        self.index = List[_RowEnds]()
        self.index.append(
            _RowEnds(_Core.missing(), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
        )
        self.fields = _DecodedFields()

    def __len__(self) -> Int:
        return len(self.index) - 1

    def fits[
        e: Int = BAM
    ](self, layout: _Layout, names: Span[Byte, _], data: Span[Byte, _]) -> Bool:
        # A reference name can repeat many times in a small BAM window.
        # Bound cumulative offsets even when the caller lifts the row cap.
        var n = (
            len(self.fields.names)
            + len(layout.name.get(data))
            + len(layout.reference.get(names))
        )
        if not layout._same_reference():
            n += len(layout.mate.get(names))
        return (
            max(
                n,
                len(self.fields.bases) + layout.sequence_length[e](),
                len(self.fields.scores) + len(layout.scores.get(data)),
                len(self.fields.ops) + layout.stats.count,
                len(self.fields.tags.entries)
                + len(data[layout.tags_start :]) // 4,
            )
            <= 0xFFFFFFFF
        )

    def append[
        e: Int = BAM
    ](mut self, data: Span[Byte, _], names: Span[Byte, _], l: _Layout):
        var name, reference, mate = self.fields.append[e](data, names, l)
        self._finish(l.core, l.stats, name, reference, mate)

    def _finish(
        mut self,
        core: _Core,
        stats: _CigarStats,
        name: ByteRange,
        reference: ByteRange,
        mate: ByteRange,
    ):
        self.index.append(
            _RowEnds(
                core,
                stats.query,
                stats.span,
                UInt32(name.end),
                UInt32(reference.end),
                UInt32(mate.start),
                UInt32(len(self.fields.names)),
                UInt32(len(self.fields.bases)),
                UInt32(len(self.fields.scores)),
                UInt32(len(self.fields.ops)),
                UInt32(len(self.fields.tags.entries)),
            )
        )


def _save(mut names: List[Byte], name: StringSpan) -> ByteRange:
    var start = len(names)
    names.extend(name.as_bytes())
    return ByteRange(start, len(names))


struct _DecodedFields(Movable):
    """Reusable field buffers for a decoded owner or a group of rows."""

    var names: List[Byte]
    var bases: List[Byte]
    var scores: List[Byte]
    var ops: List[CigarOp]
    var tags: _TagStore

    def __init__(out self):
        self.names = List[Byte]()
        self.bases = List[Byte]()
        self.scores = List[Byte]()
        self.ops = List[CigarOp]()
        self.tags = _TagStore()

    def clear(mut self):
        self.names.clear()
        self.bases.clear()
        self.scores.clear()
        self.ops.clear()
        self.tags.clear()

    @inline(.always)
    def append[
        e: Int
    ](
        mut self,
        data: Span[Byte, _],
        references: Span[Byte, _],
        layout: _Layout,
    ) -> Tuple[ByteRange, ByteRange, ByteRange]:
        var name = _save(self.names, layout.name.text(data))
        var reference = _save(self.names, layout.reference.text(references))
        var mate = reference if layout._same_reference() else _save(
            self.names, layout.mate.text(references)
        )
        comptime if e == SAM:
            self.bases.extend(layout.bases.get(data))
            layout.quality_view[e](data)._append_into(self.scores)
        else:
            layout.sequence_view[e](data)._write_packed(
                self.bases, len(self.bases)
            )
            self.scores.extend(layout.scores.get(data))
        for op in layout.cigar_view[e](data):
            self.ops.append(op)

        # Suppress the physical CG only when it supplied the logical CIGAR.
        comptime packed = e != SAM
        var expanded = packed and layout.cigar.start > layout.tags_start
        var tags = AlignmentTags(
            _checked=data[layout.tags_start :], packed=packed
        )
        for field in tags:
            if expanded and field.name() == "CG":
                continue
            self.tags.append(field)
        return name, reference, mate


def _checked_position(value: Optional[Position]) raises -> Int32:
    if case .some(pos) = value:
        if pos.get() > 2147483647:
            raise Error("Position exceeds SAM range")
        return Int32(pos.get() - 1)
    return -1
