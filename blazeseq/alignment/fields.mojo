"""Borrowed logical fields over ASCII or packed alignment data."""

from std.builtin.globals import global_constant
from std.os import abort

from blazeseq.CONSTS import simd_width

comptime SAM = 0
"""Text alignment encoding."""

comptime BAM = 1
"""Packed alignment encoding."""

comptime _ALPHABET = "=ACMGRSVTWYHKDBN"

comptime _PAIRS = _base_pairs()


trait ScoreIterator(Deinitable, Movable):
    """Iterate over numeric scores in stored query order. Use a score cursor for
    incremental validation.
    """
    def __next__(mut self) raises StopIteration -> Byte:
        """Return the next numeric Phred score or raise StopIteration at the
        end.
        """
        ...


trait ScoreCursor(Deinitable, Movable):
    """Check individual scores as you advance. Only clean exhaustion returns None.
    Stopping early leaves later scores unchecked.
    """

    def next_score(mut self) raises AlignmentFieldError -> Optional[Byte]:
        """Read one numeric quality score. Return None at the end and
        propagate decoding errors.
        """
        ...


trait QualityScores(Deinitable, Sized, Writable):
    """Read numeric Phred scores in stored query order.

    Missing qualities have no scores. Check the length before indexing.
    A Phred+33 FASTQ character `I` corresponds to the numeric value 40 here.
    Indexing checks one value. Use `checked()` for repeated access to the
    entire validated field or `cursor()` to check scores as you consume them.
    """

    comptime Iter: ScoreIterator
    """Iterator over numeric Phred scores."""
    comptime Cursor: ScoreCursor
    """Cursor type for reading individual scores with error reporting."""
    comptime Checked: Writable & Sized & Deinitable
    """Quality representation available after successful validation."""

    def __getitem__(self, i: Int) raises -> Byte:
        """Read one numeric Phred score at a zero-based query offset. Check the
        field length first when qualities may be absent.
        """
        ...

    def __iter__(self) raises -> Self.Iter:
        """Iterate over Phred scores in query order."""
        ...

    def checked(self) raises -> Self.Checked:
        """Validate every score and borrow the result for repeated access without
        rescanning the original encoding.
        """
        ...

    def cursor(self) -> Self.Cursor:
        """Start reading numeric scores at the first query base."""
        ...

    def decode_into(self, mut dst: List[Byte]) raises:
        """Replace the destination with numeric scores, clearing it for a
        missing field.
        """
        ...

    def values(self) raises -> Self.Iter:
        """Validate the full field before yielding numeric scores to `enumerate`
        or `zip`.
        """
        return self.__iter__()


trait AlignmentBytes(Deinitable, ImplicitlyCopyable, Sized, Writable):
    """Read an ASCII base or a numeric Phred score by index."""

    def __getitem__(self, i: Int) raises -> Byte:
        """Read one byte at a zero-based offset. An index outside the stored bytes
        raises an error.
        """
        ...

    def _byte_at(self, i: Int) -> Byte:
        """Read a decoded value at a known valid index."""
        ...

    def __iter__(self) -> _ByteIter[Self]:
        """Iterate over ASCII bases or numeric Phred scores in stored order."""
        return _ByteIter[Self](self, 0)

    def decode_into(self, mut dst: List[Byte]):
        """Replace dst with decoded values, clearing it for a missing field."""
        dst.clear()
        dst.reserve(len(self))
        for value in self:
            dst.append(value)


trait AlignmentBases(AlignmentBytes):
    """Validated sequence bases in stored order, including packed BAM."""

    pass


trait CigarIterator(Deinitable, Movable):
    """Yield typed operations in CIGAR order. One iteration step covers a whole
    run, regardless of its length.
    """

    def __next__(mut self) raises StopIteration -> CigarOp:
        """Read the next operation.

        Returns:
            An independent length and operation kind.

        Raises:
            StopIteration after the last operation.
        """
        ...


trait CigarCursor(Deinitable, Movable):
    """Decode operations incrementally. Advance to exhaustion to check the total
    query length against the sequence.
    """

    def next_op(mut self) raises AlignmentFieldError -> Optional[CigarOp]:
        """Decode one CIGAR operation. Return None at the end and propagate
        decoding errors.
        """
        ...


trait CigarOperations(Deinitable, Sized, Writable):
    """Logical CIGAR operations available to generic alignment consumers.

    For `3M2I` there are two operations, five query bases and three reference
    bases. Use `checked()` for validated statistics. A cursor can yield a
    valid prefix before encountering an invalid operation or a final
    query-length mismatch.
    """

    comptime Iter: CigarIterator
    """Iterator over logical CIGAR operations."""
    comptime Cursor: CigarCursor
    """Cursor for reading one operation at a time."""
    comptime Checked: Writable & Sized & Deinitable
    """Representation available after CIGAR validation."""

    def __getitem__(self, i: Int) raises -> CigarOp:
        """Index by operation number starting at zero. SAM text requires a scan,
        so iterate for sequential access.
        """
        ...

    def __iter__(self) raises -> Self.Iter:
        """Validate before yielding any operation."""
        ...

    def checked(self) raises -> Self.Checked:
        """Validate the whole CIGAR and keep its statistics for repeated queries
        on the same row.
        """
        ...

    def cursor(self) -> Self.Cursor:
        """Check each operation as it is consumed."""
        ...

    def decode_into(self, mut dst: List[CigarOp]) raises:
        """Replace dst with validated operations. On failure dst still contains
        its previous values.
        """
        ...

    def query_length(self) raises -> Int:
        """Count query bases consumed, including soft clips."""
        ...

    def reference_span(self) raises -> Int:
        """Count reference bases consumed, including skips."""
        ...

    def values(self) raises -> Self.Iter:
        """Validate the whole CIGAR before yielding operations to `enumerate` or
        `zip`.
        """
        return self.__iter__()


enum AlignmentFieldErrorKind(Equatable, TrivialRegisterPassable):
    """Reason a score or CIGAR operation could not be read."""

    case mixed_missing
    """Missing quality markers occur alongside numeric scores."""
    case invalid_score
    """Quality score exceeds the supported range."""
    case invalid_opcode
    """CIGAR operation code is not recognized."""
    case query_length
    """Query-consuming operations disagree with the sequence length."""


@fieldwise_init
struct AlignmentFieldError(Writable):
    """A field-relative error. Length mismatches point one past the last op."""

    var kind: AlignmentFieldErrorKind
    """Score, missing marker, opcode or length failure."""
    var index: Int
    """Zero-based score or operation index, or the operation count at EOF."""
    var observed: Int
    """Offending byte, opcode or consumed query length."""
    var expected: Int
    """Maximum permitted value, required marker or expected query length."""

    def write_to[W: Writer](self, mut writer: W):
        """Describe the field error and its location within the field."""
        match self.kind:
            case .mixed_missing:
                writer.write(
                    t"Inconsistent missing BAM quality at index {self.index}"
                )
            case .invalid_score:
                writer.write(
                    t"Invalid BAM quality score {self.observed} at index"
                    t" {self.index}"
                )
            case .invalid_opcode:
                writer.write(
                    t"Invalid BAM CIGAR opcode {self.observed} at index"
                    t" {self.index}"
                )
            case .query_length:
                writer.write(
                    t"CIGAR and SEQ lengths differ ({self.observed} vs"
                    t" {self.expected})"
                )


@fieldwise_init
struct AlignmentSequence[o: ImmOrigin, encoding: Int](
    AlignmentBases, ImplicitlyCopyable
):
    """Bases in stored orientation. Indexing yields an ASCII byte."""

    var _bytes: Span[Byte, Self.o]
    var _size: Int

    def __getitem__(self, i: Int) raises -> Byte:
        """Read one byte at a zero-based offset. An index outside the stored bytes
        raises an error.
        """
        if i < 0 or i >= self._size:
            raise Error("Invalid base index")
        return self._byte_at(i)

    def __len__(self) -> Int:
        """Return the number of available values."""
        return self._size

    def _byte_at(self, i: Int) -> Byte:
        comptime if Self.encoding != SAM:
            var x = Int(self._bytes[i // 2])
            return StringSpan(_ALPHABET).as_bytes()[
                (x >> ((1 - i % 2) * 4)) & 15
            ]
        return self._bytes[i]

    def decode_into(self, mut dst: List[Byte]):
        """Replace dst with ASCII bases, ignoring the odd BAM padding nibble."""
        comptime if Self.encoding == SAM:
            dst.clear()
            dst.extend(self._bytes)
            return
        self._write_packed(dst, 0)

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same text format as write_to() for this alignment sequence."""
        self.write_to(writer)

    def write_to[w: Writer](self, mut writer: w):
        """Write bases as ASCII text."""
        for i in range(self._size):
            writer.write(chr(Int(self._byte_at(i))))

    def _write_packed(self, mut dst: List[Byte], start: Int):
        dst.resize(start + self._size, 0)
        ref pairs = global_constant[_PAIRS]()
        for i in range(self._size // 2):
            # Two output lanes fit because only complete pairs enter the loop.
            dst.unsafe_ptr().unsafe_store(
                start + 2 * i, pairs[Int(self._bytes[i])]
            )
        if self._size & 1:
            dst[start + self._size - 1] = self._byte_at(self._size - 1)


@fieldwise_init
struct AlignmentQuality[o: ImmOrigin, phred33: Bool](
    AlignmentBytes, ImplicitlyCopyable, QualityScores
):
    """Checked scores over Phred+33 SAM text or numeric BAM and decoded bytes.
    """

    comptime _offset = Byte(33 if Self.phred33 else 0)
    comptime Checked = Self
    """Quality representation available after successful validation."""
    comptime Iter = _ByteIter[Self]
    """Iterator over numeric Phred scores."""
    comptime Cursor = Self.Iter
    """Cursor type for reading individual scores with error reporting."""

    var _bytes: Span[Byte, Self.o]

    def __iter__(self) -> Self.Iter:
        """Iterate over Phred scores in query order."""
        return Self.Iter(self, 0)

    def __getitem__(self, i: Int) raises -> Byte:
        """Read a numeric Phred score at a zero-based query offset. Missing
        qualities and invalid offsets raise.
        """
        if i < 0 or i >= len(self):
            raise Error("Missing quality or invalid quality index")
        return self._byte_at(i)

    def checked(self) -> Self:
        """Return this already validated quality field."""
        return self

    def cursor(self) -> Self.Cursor:
        """Start reading numeric scores at the first query base."""
        return self.__iter__()

    def __len__(self) -> Int:
        """Return the number of available values."""
        return len(self._bytes)

    def _byte_at(self, i: Int) -> Byte:
        return self._bytes[i] - Self._offset

    def decode_into(self, mut dst: List[Byte]):
        """Copy numeric scores or remove the SAM offset in full vectors."""
        dst.clear()
        self._append_into(dst)

    def _append_into(self, mut dst: List[Byte]):
        comptime if not Self.phred33:
            dst.extend(self._bytes)
            return
        var start = len(dst)
        dst.resize(start + len(self), 0)
        var i = 0
        while i + simd_width <= len(self):
            var v = self._bytes.unsafe_ptr().unsafe_load[width=simd_width](i)
            dst.unsafe_ptr().unsafe_store(start + i, v - Self._offset)
            i += simd_width
        while i < len(self):
            dst[start + i] = self._byte_at(i)
            i += 1

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same text format as write_to() for this alignment quality."""
        self.write_to(writer)

    def write_to[w: Writer](self, mut writer: w):
        """Write quality scores as Phred+33 text."""
        for b in self._bytes:
            writer.write(chr(Int(b) - Int(Self._offset) + 33))


@fieldwise_init
struct CigarKind(Equatable, ImplicitlyCopyable, Writable):
    """Operation type shared by SAM text and packed BAM CIGARs."""

    # Compile-time members
    comptime MATCH = Self(77)
    """Alignment match or mismatch (M)."""
    comptime INSERTION = Self(73)
    """Insertion relative to the reference (I)."""
    comptime DELETION = Self(68)
    """Deletion relative to the reference (D)."""
    comptime SKIP = Self(78)
    """Skipped reference region (N)."""
    comptime SOFT_CLIP = Self(83)
    """Clipped bases retained in the query (S)."""
    comptime HARD_CLIP = Self(72)
    """Clipped bases absent from the query (H)."""
    comptime PAD = Self(80)
    """Padding (P)."""
    comptime EQUAL = Self(61)
    """Exact sequence match (=)."""
    comptime MISMATCH = Self(88)
    """Sequence mismatch (X)."""

    # Fields
    var code: Byte
    """ASCII operation symbol."""

    # Factory methods
    @staticmethod
    def _bam(code: Int) -> Self:
        return Self(StringSpan("MIDNSHP=X").as_bytes()[code])

    # Operators
    def __eq__(self, other: Self) -> Bool:
        """Compare operation symbols.

        Args:
            other: Operation kind to compare.

        Returns:
            True when both symbols are identical.
        """
        return self.code == other.code

    # Trait implementations
    def write_repr_to(self, mut writer: Some[Writer]):
        """Format the CIGAR symbol."""
        self.write_to(writer)

    def write_to[w: Writer](self, mut writer: w):
        """Write the one-character operation symbol.

        Parameters:
            w: Destination writer type.

        Args:
            writer: Destination for the formatted text.
        """
        writer.write(chr(Int(self.code)))

    # Public methods
    def consumes_query(self) -> Bool:
        """Return whether this operation advances the query cursor.

        Returns:
            True for M, I, S, = and X.
        """
        return (
            self == Self.MATCH
            or self == Self.INSERTION
            or self == Self.SOFT_CLIP
            or self == Self.EQUAL
            or self == Self.MISMATCH
        )

    def consumes_reference(self) -> Bool:
        """Return whether this operation advances the reference cursor.

        Returns:
            True for M, D, N, = and X.
        """
        return (
            self == Self.MATCH
            or self == Self.DELETION
            or self == Self.SKIP
            or self == Self.EQUAL
            or self == Self.MISMATCH
        )


@fieldwise_init
struct CigarOp(ImplicitlyCopyable, Writable):
    """A decoded operation that can outlive its alignment."""

    var length: Int
    """Run length from the CIGAR."""
    var kind: CigarKind
    """Operation type."""

    def write_repr_to(self, mut writer: Some[Writer]):
        """Format the CIGAR operation."""
        self.write_to(writer)

    def write_to[w: Writer](self, mut writer: w):
        """Write a decimal length followed by the operation symbol.

        Parameters:
            w: Destination writer type.

        Args:
            writer: Destination for the formatted text.
        """
        writer.write(t"{self.length}{self.kind}")


@fieldwise_init
struct AlignmentCigar[o: ImmOrigin, packed: Bool](
    CigarOperations, ImplicitlyCopyable, Writable
):
    """Borrow a validated logical CIGAR over packed BAM words or SAM text."""

    # Compile-time members
    comptime Iter = _CigarIter[Self.o, Self.packed]
    """Iterator over logical CIGAR operations."""
    comptime Checked = Self
    """Representation available after CIGAR validation."""
    comptime Cursor = Self.Iter
    """Cursor for reading one operation at a time."""

    # Fields
    var _bytes: Span[Byte, Self.o]
    var _stats: _CigarStats

    # Operators
    def __getitem__(self, i: Int) raises -> CigarOp:
        """Index by zero-based operation number. Packed words support direct
        access. Repeated indexing scans variable-width SAM text repeatedly.
        """
        if i < 0 or i >= len(self):
            raise Error("Invalid CIGAR index")
        comptime if Self.packed:
            var word = _le32(self._bytes, i * 4)
            return CigarOp(word >> 4, CigarKind._bam(word & 15))
        var it = self.__iter__()
        for _ in range(i):
            _ = it.__next__()
        return it.__next__()

    def __iter__(self) -> Self.Iter:
        """Decode operations lazily from the validated record bytes.

        Returns:
            A fresh iterator borrowing the CIGAR bytes.
        """
        return Self.Iter(self._bytes, 0)

    # Trait implementations
    def checked(self) -> Self:
        """Return this already validated CIGAR."""
        return self

    def cursor(self) -> Self.Cursor:
        """Start reading operations at the beginning of the alignment."""
        return self.__iter__()

    def decode_into(self, mut dst: List[CigarOp]):
        """Replace the destination with decoded operations in alignment
        order.
        """
        dst.clear()
        dst.reserve(len(self))
        for op in self:
            dst.append(op)

    def __len__(self) -> Int:
        """Return the number of logical operations.

        Returns:
            The operation count after resolving long CIGARs.
        """
        return self._stats.count

    def query_length(self) -> Int:
        """Count M, I, S, = and X bases, independent of stored sequence.

        Returns:
            Query length from the CIGAR, or zero when absent.
        """
        return self._stats.query

    def reference_span(self) -> Int:
        """Count M, D, N, = and X bases, with no minimum span.

        Returns:
            The reference span, or zero when absent.
        """
        return self._stats.span

    def write_repr_to(self, mut writer: Some[Writer]):
        """Format the CIGAR as a sequence of lengths and symbols."""
        self.write_to(writer)

    def write_to[w: Writer](self, mut writer: w):
        """Write the decoded CIGAR or an empty string.

        Parameters:
            w: Destination writer type.

        Args:
            writer: Destination for the formatted text.
        """
        comptime if Self.packed:
            for op in self:
                writer.write(op)
        else:
            writer.write(StringSpan(unsafe_from_utf8=self._bytes))


@fieldwise_init
struct _ByteIter[Field: AlignmentBytes](
    IterableOwned,
    Iterator,
    ScoreCursor where conforms_to(Field, QualityScores),
    ScoreIterator,
):
    comptime Element = Byte
    comptime IteratorOwnedType = Self

    var field: Self.Field
    var index: Int

    def __iter__(var self) -> Self:
        """Continue from the current byte position."""
        return self^

    def __next__(mut self) raises StopIteration -> Byte:
        """Read one decoded byte or stop at the end of the field."""
        if self.index >= len(self.field):
            raise StopIteration()
        self.index += 1
        return self.field._byte_at(self.index - 1)

    def next_score(
        mut self,
    ) raises AlignmentFieldError -> Optional[Byte] where conforms_to(
        Self.Field, QualityScores
    ):
        """Return the next Phred score or None at the end of the field."""
        try:
            return self.__next__()
        except:
            return None


@fieldwise_init
struct _CigarStats(ImplicitlyCopyable):
    var count: Int
    var query: Int
    var span: Int

    def add(mut self, kind: CigarKind, length: Int):
        self.count += 1
        if kind.consumes_query():
            self.query += length
        if kind.consumes_reference():
            self.span += length


@fieldwise_init
struct _CigarIter[o: ImmOrigin, packed: Bool, decoded: Bool = False](
    CigarCursor, CigarIterator, IterableOwned, Iterator
):
    comptime Element = CigarOp
    comptime IteratorOwnedType = Self

    var data: Span[CigarOp, Self.o] if Self.decoded else Span[Byte, Self.o]
    var offset: Int

    def __iter__(var self) -> Self:
        """Continue from the current operation."""
        return self^

    def __next__(mut self) raises StopIteration -> CigarOp:
        """Decode the next operation or stop at the end of the CIGAR."""
        var i = self.offset
        if i >= len(self.data):
            raise StopIteration()
        comptime if Self.decoded:
            self.offset += 1
            return self.data[i]
        elif Self.packed:
            var word = _le32(self.data, i)
            self.offset += 4
            return CigarOp(word >> 4, CigarKind._bam(word & 15))
        else:
            # The checked SAM scanner guarantees a symbol after every run.
            var length = 0
            while 48 <= self.data[i] <= 57:
                length = length * 10 + Int(self.data[i]) - 48
                i += 1
            self.offset = i + 1
            return CigarOp(length, CigarKind(self.data[i]))

    def next_op(mut self) raises AlignmentFieldError -> Optional[CigarOp]:
        """Return None only at exhaustion of the validated operations."""
        try:
            return self.__next__()
        except:
            return None


def _letter(c: Byte) -> Bool:
    return (65 <= c and c <= 90) or (97 <= c and c <= 122)


def _valid_sequence(data: Span[Byte, _]) -> Bool:
    """Check SAM sequence content after handling the missing-field marker."""
    var i = 0
    while i + simd_width <= len(data):
        var v = data.unsafe_ptr().unsafe_load[width=simd_width](i)
        var lower = v | 32
        if ((lower.lt(97) | lower.gt(122)) & v.ne(61) & v.ne(46)).reduce_or():
            return False
        i += simd_width
    for ch in data[i:]:
        if not _letter(ch) and ch != 61 and ch != 46:
            return False
    return True


def _valid_tag_name(first: Byte, second: Byte) -> Bool:
    return _letter(first) and (_letter(second) or 48 <= second <= 57)


@inline(.always)
def _le32(data: Span[Byte, _], p: Int) -> Int:
    # Callers validate the field before access. Check the complete range
    # here so inlining does not leave four separate span bounds checks.
    if p < 0 or p > len(data) - 4:
        abort("Internal error: incomplete 32-bit alignment field")
    return Int(
        UInt32.from_bytes[endian=.little](
            [data[p], data[p + 1], data[p + 2], data[p + 3]]
        )
    )


def _base_pairs() -> Array[SIMD[DType.uint8, 2], 256]:
    # One packed byte selects two ASCII bases in storage order.
    var alphabet = StringSpan(_ALPHABET).as_bytes()
    var pairs = Array[SIMD[DType.uint8, 2], 256](fill=0)
    for i in range(256):
        pairs[i] = SIMD[DType.uint8, 2](alphabet[i >> 4], alphabet[i & 15])
    return pairs^
