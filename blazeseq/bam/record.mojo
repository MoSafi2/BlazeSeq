"""Encoded BAM rows and independent records."""

from blazeseq.alignment.fields import BAM
from blazeseq.alignment.record import AlignmentRecord, AlignmentView, _Core

from blazeseq.io import ByteRange

from .decode import _BamBounds

comptime BamRecord = AlignmentRecord[BAM]
"""An independent BAM record with reusable storage."""

comptime BamView[
    o: ImmOrigin, h: ImmOrigin = o, retained: Bool = False
] = AlignmentView[o, h, BAM, retained]
"""A borrowed BAM row, valid until the reader advances."""


def _copy_bam[
    o: ImmOrigin, h: ImmOrigin, e: Int, r: Bool
](mut dst: List[Byte], row: AlignmentView[o, h, e, r]) -> ByteRange:
    """Append the body followed by RNAME and a distinct RNEXT."""
    comptime assert e == BAM
    var names = row._references
    var reference = row._ref_slice(False).get(names)
    var core = row._core()
    var mate = names[:0]
    if core.ref_id != core.mate_id:
        mate = row._ref_slice(True).get(names)
    var end = len(row._data)
    var split = end + len(reference)
    dst.reserve(split + len(mate))
    dst.extend(row._data)
    dst.extend(reference)
    if len(mate):
        dst.extend(mate)
    return ByteRange(end, split)


def _empty_bam() -> Tuple[List[Byte], _BamBounds, ByteRange]:
    """Minimal unmapped BAM body with absent name, sequence and qualities."""
    var data = List[Byte](length=34, fill=0)
    for j in range(8):
        data[j] = 255
        data[20 + j] = 255
    data[8] = 2
    data[9] = 255
    data[14] = 4
    data[32] = 42
    return data^, _BamBounds(34, 34, 34, 34), ByteRange(34, 34)


comptime _BamNames[
    h: ImmOrigin, retained: Bool
] = ByteRange if retained else Span[ByteRange, h]


def _bam_name[retained: Bool, h: ImmOrigin](
    core: _Core, names: _BamNames[h, retained], end: Int, mate: Bool
) -> ByteRange:
    """Return an empty range for missing or invalid IDs until validation."""
    comptime if retained:
        if mate and core.ref_id != core.mate_id:
            return ByteRange(names.end, end)
        return names
    else:
        var id = core.mate_id if mate else core.ref_id
        if id < 0 or id >= len(names):
            return ByteRange(0, 0)
        return names[id]
