"""Index operations for BGZF-compressed SAM."""

from blazeseq.alignment.index import _Index, _IndexBuilder, AlignmentRegion
from blazeseq.alignment.binning import AlignmentIndexMetadata

comptime SamIndex = _Index[True]
comptime SamIndexBuilder = _IndexBuilder[True]
comptime SamRegion = AlignmentRegion
comptime SamIndexMetadata = AlignmentIndexMetadata
