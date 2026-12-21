"""Shared SAM and BAM records, flags and headers."""

from .record import Alignment, AlignmentFlags, AlignmentView, AlignmentRecord
from .header import AlignmentHeader
from .tags import AlignmentTags, AlignmentTag, AlignmentArray
