"""Record-relative scan state survives compaction and allocation changes."""

from blazeseq.io import BufferedReader, Readable
from blazeseq.fastq.scan import (
    RecordOffsets,
    SearchPhase,
    _scan_record_masks,
    _validate_fastq_structure_fast,
)
from blazeseq.errors import ParseError, FastxErrorCode


struct BufferedSource[R: Readable](Movable):
    """Growable FASTQ input buffer with record numbering and failure
    tracking.
    """
    var reader: BufferedReader[Self.R]
    """Buffered bytes available to the record scanner."""
    var maximum: Int
    """Upper limit for buffer growth in bytes."""
    var number: Int
    """Count of records consumed for diagnostic numbering."""
    var failed: Bool
    """Whether scanning has stopped following an error."""

    def __init__(
        out self, var reader: Self.R, capacity: Int, maximum: Int
    ) raises:
        """Take a reader at its current position. Both buffer sizes count bytes.
        Set the maximum at least as large as the initial size.
        """
        self.reader = BufferedReader(reader^, capacity)
        self.maximum = maximum
        self.number = 0
        self.failed = False

    def error(self, message: String) -> ParseError:
        """Attach the next record number, line number and byte position to a
        parse error.
        """
        return ParseError(
            message,
            self.number + 1,
            4 * self.number + 1,
            Int64(self.reader.stream_position()),
        )

    @inline(.always)
    def scan(mut self) raises ParseError -> Optional[RecordOffsets]:
        """Locate the four FASTQ lines in buffered input. Return None at EOF
        and stop on malformed or oversized input.
        """
        if self.failed:
            raise self.error("Reader stopped after an earlier failure")
        self.failed = True
        var offsets = RecordOffsets()
        var phase = SearchPhase.HEADER
        var size = len(self.reader)
        var (done, initial, state, code) = _scan_record_masks(
            self.reader.view(), offsets, phase, 0
        )
        offsets = initial
        phase = state
        while not done:
            if self.reader.is_eof():
                if not size:
                    self.failed = False
                    return None
                if phase != SearchPhase.QUAL or size == offsets.qual_start:
                    raise self.error(FastxErrorCode.UNEXPECTED_EOF.message())
                offsets.record_end = size
                code = _validate_fastq_structure_fast(
                    self.reader.view(), offsets
                )
                break
            var resume = size
            try:
                if size == self.reader.capacity():
                    if size < self.maximum:
                        self.reader.grow_buffer(size, self.maximum)
                    elif (
                        phase != SearchPhase.QUAL
                        or not self.reader._probe_terminal_eof()
                    ):
                        raise Error(FastxErrorCode.BUFFER_AT_MAX.message())
                _ = self.reader.compact_and_fill()
            except e:
                raise self.error(String(e))
            size = len(self.reader)
            done, offsets, phase, code = _scan_record_masks(
                self.reader.view(), offsets, phase, resume
            )
        if code != FastxErrorCode.OK:
            raise self.error(code.message())
        # A bare "+\n" has no repeated description to compare.
        if offsets.qual_start - offsets.sep_start > 2:
            var data = self.reader.view()
            var plus = data[offsets.sep_start + 1 : offsets.qual_start - 1]
            if len(plus) and plus[len(plus) - 1] == 13:
                plus = plus[: len(plus) - 1]
            if len(plus):
                var header = data[1 : offsets.seq_start - 1]
                if len(header) and header[len(header) - 1] == 13:
                    header = header[: len(header) - 1]
                if header != plus:
                    raise self.error(
                        "Repeated description differs from header. Use a bare "
                        "+ or repeat the exact header text without its @."
                    )
        self.failed = False
        return offsets
