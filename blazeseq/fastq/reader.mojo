"""Streaming FASTQ with a single reusable input buffer."""

from std.pathlib import Path
from blazeseq.CONSTS import DEFAULT_CAPACITY, MAX_CAPACITY
from blazeseq.errors import ParseError, FastxErrorCode
from blazeseq.fastq.quality_schema import QualitySchema, _parse_schema
from blazeseq.fastq.record import FastqView, FastqRecord, Validator
from blazeseq.fastq.record_batch import FastqBatch, DEFAULT_BATCH_SIZE
from blazeseq.fastq.sources import BufferedSource
from blazeseq.io.readers import Reader, FileReader


struct FastqReader[
    R: Reader = FileReader, *,
    check_ascii: Bool = False,
    check_quality: Bool = False,
    grow: Bool = False,
](Movable):
    """Use FastqReader(path) or inject a Reader. Validation flags specialize code."""
    var src: BufferedSource[Self.R, Self.grow]
    var quality_schema: QualitySchema
    var _batch_size: Int

    def __init__(
        out self, var reader: Self.R, schema: String = "generic", *,
        capacity: Int = DEFAULT_CAPACITY, max_capacity: Int = MAX_CAPACITY,
        batch_size: Int = DEFAULT_BATCH_SIZE,
    ) raises:
        if capacity <= 0 or max_capacity < capacity or batch_size <= 0:
            raise Error("Invalid FASTQ capacity, maximum or batch size")
        self.src = BufferedSource[Self.R, Self.grow](reader^, capacity, max_capacity)
        self.quality_schema = _parse_schema(schema)
        self._batch_size = batch_size

    def __init__(
        out self: FastqReader[FileReader, check_ascii=Self.check_ascii, check_quality=Self.check_quality, grow=Self.grow],
        path: String, *, schema: String = "generic",
        capacity: Int = DEFAULT_CAPACITY, max_capacity: Int = MAX_CAPACITY,
        batch_size: Int = DEFAULT_BATCH_SIZE,
    ) raises:
        self = type_of(self)(FileReader(Path(path)), schema, capacity=capacity,
                             max_capacity=max_capacity, batch_size=batch_size)

    def has_more(self) -> Bool:
        return self.src.has_more()
