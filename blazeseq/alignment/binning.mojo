"""Internal BGZF binning independent of alignment record encoding."""

from blazeseq.io import VirtualOffset
from .query import _Chunk


@fieldwise_init
struct _Bin(ImplicitlyCopyable):
    var number: Int
    var first: Int
    var limit: Int


@fieldwise_init
struct IndexMetadata(ImplicitlyCopyable):
    """Optional per-reference statistics stored in a BAI or CSI pseudo-bin."""

    var start: VirtualOffset
    """First record on this reference."""
    var end: VirtualOffset
    """Exclusive end of the last record on this reference."""
    var mapped: UInt64
    """Mapped record count."""
    var unmapped: UInt64
    """Unmapped records assigned to this reference, excluding the unplaced tail."""


@fieldwise_init
struct _Reference(Movable):
    var bins: List[_Bin]
    var chunks: List[_Chunk]
    var linear: List[UInt64]
    var metadata: Optional[IndexMetadata]
