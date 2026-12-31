"""Bounded BAM fields. Only validated spans reach infallible iterators."""

from blazeseq.alignment.fields import (
    AlignmentCigar,
    AlignmentFieldError,
    AlignmentQuality,
    CigarCursor,
    CigarKind,
    CigarOp,
    CigarOperations,
    QualityScores,
    ScoreCursor,
    _ByteIter,
    _le32,
)

from .decode import _cigar_stats, _score_count


@fieldwise_init
struct _Scores[o: ImmOrigin](ScoreCursor):
    var _data: Span[Byte, Self.o]
    var _i: Int

    @inline(.always)
    def next_score(mut self) raises AlignmentFieldError -> Optional[Byte]:
        """Check each score before consuming it. Preserve the failing index."""
        if self._i == len(self._data):
            return None
        if self._i == 0 and self._data[0] == 255:
            # Missing QUAL is empty only when every byte is 255.
            for j in range(1, len(self._data)):
                if self._data[j] != 255:
                    raise AlignmentFieldError(
                        .mixed_missing, j, Int(self._data[j]), 255
                    )
            self._i = len(self._data)
            return None
        var q = _score(self._data[self._i], self._i)
        self._i += 1
        return q


@fieldwise_init
struct _BamQuality[o: ImmOrigin](ImplicitlyCopyable, QualityScores):
    """Borrow numeric scores. Indexing checks the requested byte in O(1)."""

    comptime Checked = AlignmentQuality[Self.o, phred33=False]
    comptime Iter = _ByteIter[Self.Checked]
    comptime Cursor = _Scores[Self.o]

    var _data: Span[Byte, Self.o]

    def write_repr_to(self, mut writer: Some[Writer]):
        """Use the same text format as write_to() for this BAM quality."""
        self.write_to(writer)

    def write_to(self, mut writer: Some[Writer]):
        """Format the quality field for display."""
        try:
            writer.write(self.checked())
        except e:
            writer.write(t"<invalid quality: {e}>")

    def __getitem__(self, i: Int) raises -> Byte:
        """Read one numeric Phred score at a zero-based query offset. Check the
        field length first when qualities may be absent.
        """
        if i < 0 or i >= len(self._data):
            raise Error("Missing quality or invalid quality index")
        var q = self._data[i]
        if self._data[0] == 255:
            if q != 255:
                raise Error("Inconsistent missing BAM quality")
            raise Error("Missing quality or invalid quality index")
        return _score(q, i)

    def __iter__(self) raises -> Self.Iter:
        """Iterate over Phred scores in query order."""
        return self.checked().__iter__()

    def __len__(self) -> Int:
        """Logical length from the missing marker. Use checked() to verify it.
        """
        if len(self._data) and self._data[0] == 255:
            return 0
        return len(self._data)

    def checked(self) raises -> Self.Checked:
        """Check missingness and the entire score range using the SIMD validator.
        """
        return Self.Checked(self._data[: _score_count(self._data)])

    def cursor(self) -> Self.Cursor:
        """Start reading numeric scores at the first query base."""
        return Self.Cursor(self._data, 0)

    def decode_into(self, mut dst: List[Byte]) raises:
        """Replace the destination with numeric scores, clearing it for a
        missing field.
        """
        self.checked().decode_into(dst)


@fieldwise_init
struct _Ops[o: ImmOrigin](CigarCursor):
    var _data: Span[Byte, Self.o]
    var _expected: Int
    var _i: Int
    var _query: Int

    @inline(.always)
    def next_op(mut self) raises AlignmentFieldError -> Optional[CigarOp]:
        """Decode one operation at a time. Advance through exhaustion to check the
        total query length.
        """
        if self._i == len(self._data) // 4:
            if self._i and self._expected and self._query != self._expected:
                raise AlignmentFieldError(
                    .query_length, self._i, self._query, self._expected
                )
            return None
        var op = _op(self._data, self._i)
        if op.kind.consumes_query():
            self._query += op.length
        self._i += 1
        return op


@fieldwise_init
struct _BamCigar[o: ImmOrigin](CigarOperations, ImplicitlyCopyable):
    """Borrow logical BAM operations after resolving the CG placeholder."""

    comptime Checked = AlignmentCigar[Self.o, packed=True]
    comptime Iter = Self.Checked.Iter
    comptime Cursor = _Ops[Self.o]

    var _data: Span[Byte, Self.o]
    var _expected: Int

    def write_repr_to(self, mut writer: Some[Writer]):
        """Format the CIGAR as a sequence of lengths and symbols."""
        self.write_to(writer)

    def write_to(self, mut writer: Some[Writer]):
        """Format operations as CIGAR text."""
        try:
            writer.write(self.checked())
        except e:
            writer.write(t"<invalid CIGAR: {e}>")

    def __getitem__(self, i: Int) raises -> CigarOp:
        """Read a packed operation at a zero-based operation index. Use checked
        traversal for whole-field validation.
        """
        if i < 0 or i >= len(self):
            raise Error("Invalid CIGAR index")
        return _op(self._data, i)

    def __iter__(self) raises -> Self.Iter:
        """Iterate over operations in alignment order."""
        return self.checked().__iter__()

    def __len__(self) -> Int:
        """Count operations, independent of the number of bases consumed."""
        return len(self._data) // 4

    def checked(self) raises -> Self.Checked:
        """Return a reusable borrow with validated, cached CIGAR statistics."""
        var stats = _cigar_stats(self._data, self._expected)
        return Self.Checked(self._data, stats)

    def query_length(self) raises -> Int:
        """Count query bases consumed by the CIGAR."""
        return self.checked().query_length()

    def reference_span(self) raises -> Int:
        """Count reference bases consumed by the CIGAR."""
        return self.checked().reference_span()

    def cursor(self) -> Self.Cursor:
        """Start reading operations at the beginning of the alignment."""
        return Self.Cursor(self._data, self._expected, 0, 0)

    def decode_into(self, mut dst: List[CigarOp]) raises:
        """Decode operations into reusable storage in alignment order. Use a
        cursor to process them without materializing a list.
        """
        self.checked().decode_into(dst)


@inline(.always)
def _score(value: Byte, index: Int) raises AlignmentFieldError -> Byte:
    if value > 93:
        if value == 255:
            raise AlignmentFieldError(.mixed_missing, index, 255, 93)
        raise AlignmentFieldError(.invalid_score, index, Int(value), 93)
    return value


@inline(.always)
def _op(data: Span[Byte, _], index: Int) raises AlignmentFieldError -> CigarOp:
    # Both callers bound the word index before multiplying it.
    var word = _le32(data, index * 4)
    var code = word & 15
    if code > 8:
        raise AlignmentFieldError(.invalid_opcode, index, code, 8)
    return CigarOp(word >> 4, CigarKind._bam(code))
