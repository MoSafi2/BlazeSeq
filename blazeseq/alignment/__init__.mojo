"""Shared SAM and BAM records, flags and headers."""

from .query import AlignmentQueryPlan
from blazeseq.features import Region
from .index import Index, IndexBuilder, IndexFormat
from .binning import IndexMetadata
from .modifications import (
    BaseModificationGroup,
    FundamentalBase,
    ModificationCodes,
    ModificationError,
    ModificationErrorKind,
    ModificationLetters,
    ModificationStatus,
    ModificationStrand,
    parse_base_modifications,
)
from .record import Alignment, AlignmentFlags, AlignmentView, AlignmentRecord
from .header import (
    AlignmentHeader,
    AlignmentHeaderRecord,
    AlignmentHeaderField,
    AlignmentReference,
)
from .tags import AlignmentTags, AlignmentTag, AlignmentArray
from .fields import (
    BAM,
    SAM,
    AlignmentBases,
    AlignmentFieldError,
    AlignmentFieldErrorKind,
    QualityScores,
    ScoreCursor,
    CigarCursor,
    CigarKind,
    CigarOp,
    AlignmentCigar,
    CigarOperations,
    CigarIterator,
)
from .decoded import DecodedAlignment, DecodedAlignmentView, DecodedCigar
from .decoded_tags import DecodedTag, DecodedTags
from .projection import AlignedBlock, AlignedPair
from .pileup import Pileup, PileupColumn, PileupEntry
