"""Shared SAM and BAM records, flags and headers."""

from blazeseq.features import Region

from .binning import IndexMetadata
from .decoded import (
    DecodedAlignment,
    DecodedAlignmentBatch,
    DecodedAlignmentView,
    DecodedCigar,
)
from .decoded_tags import DecodedTag, DecodedTags
from .fields import (
    AlignmentBases,
    AlignmentCigar,
    AlignmentFieldError,
    AlignmentFieldErrorKind,
    BAM,
    CigarCursor,
    CigarIterator,
    CigarKind,
    CigarOp,
    CigarOperations,
    QualityScores,
    SAM,
    ScoreCursor,
)
from .header import (
    AlignmentHeader,
    AlignmentHeaderField,
    AlignmentHeaderRecord,
    AlignmentReference,
)
from .index import Index, IndexBuilder, IndexFormat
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
from .pileup import Pileup, PileupColumn, PileupEntry
from .projection import AlignedBlock, AlignedPair
from .query import AlignmentQueryPlan
from .record import Alignment, AlignmentFlags
from .tags import AlignmentArray, AlignmentTag, AlignmentTags
from blazeseq.bam.record import BamRecord, BamView
from blazeseq.sam.record import SamRecord, SamView
