"""Shared SAM and BAM records, flags and headers."""

from .query import AlignmentQueryPlan
from .modifications import BaseModificationGroup, ModificationStatus
from .record import Alignment, AlignmentFlags, AlignmentView, AlignmentRecord
from .header import (
    AlignmentHeader,
    AlignmentHeaderRecord,
    AlignmentHeaderField,
    AlignmentReference,
)
from .tags import AlignmentTags, AlignmentTag, AlignmentArray
from .fields import (
    CigarKind,
    CigarOp,
    AlignmentCigar,
    CigarOperations,
    CigarIterator,
)
from .decoded import DecodedAlignment, DecodedCigar
from .decoded_tags import DecodedTag, DecodedTags
