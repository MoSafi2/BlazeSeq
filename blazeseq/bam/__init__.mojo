"""Sequential and indexed BAM input over BGZF members."""

from .reader import BamReader, BamQuery
from .batch import AlignmentBatch, DecodedBatch
