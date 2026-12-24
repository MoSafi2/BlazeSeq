"""Sequential and indexed BAM input over BGZF members."""

from .batch import AlignmentBatch, DecodedBatch
from .reader import BamQuery, BamReader
from .record import BamRecord, BamView
