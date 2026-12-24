"""Encoded SAM rows and independent records."""

from blazeseq.alignment.fields import SAM, _CigarStats
from blazeseq.alignment.record import (
    AlignmentRecord,
    AlignmentView,
    _Layout,
    _Core,
)
from blazeseq.io import ByteRange

comptime SamRecord = AlignmentRecord[SAM]
"""An independent SAM record with reusable storage."""

comptime SamView[o: ImmOrigin, retained: Bool = False] = AlignmentView[
    o, retained=retained
]
"""A borrowed SAM row, valid until the reader advances."""


def _empty_sam() -> _Layout:
    var empty = ByteRange(0, 0)
    return _Layout(
        empty,
        empty,
        empty,
        _CigarStats(0, 0, 0),
        empty,
        empty,
        empty,
        0,
        _Core.missing(),
    )
