"""Index operations for BGZF-compressed BAM."""

from blazeseq.alignment.index import _Index, _IndexBuilder, AlignmentRegion
from blazeseq.alignment.binning import AlignmentIndexMetadata

comptime BamIndex = _Index[False]
comptime BamIndexBuilder = _IndexBuilder[False]
comptime BamRegion = AlignmentRegion
comptime BamIndexMetadata = AlignmentIndexMetadata
