"""Sequential and indexed BAM input over BGZF members."""

from .batch import AlignmentBatch, DecodedBatch
from .encoded import BamBatchView
from .device import DeviceBamBatch, StagedBamBatch
from .gather import DeviceBamGather
from .device_fields import (
    DeviceBamBatchView,
    DeviceBamView,
    DeviceBamSequence,
    DeviceBamCigar,
    DeviceBamTag,
)
from .device_reader import BamDeviceBatches
from .reader import BamQuery, BamReader
from .record import BamRecord, BamView
