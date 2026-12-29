"""Read and write sequencing records with BlazeSeq.

Read FASTQ, FASTA, FAI, BED, GFF3, GTF, SAM, BAM and delimited rows.
Use next_view() for borrowed fields and next_record() for owned records.
Both return None at clean EOF and raise ParseError on read failure.
Tabular views parse fields lazily. Call validate() for complete checks.
Explicit views() and records() loops report errors to stderr and stop.
FASTQ and BAM support batch traversal and GPU transfer.

SamReader and BamReader share alignment views and owned records.
Use SamWriter, BamWriter or open_writer(path, header) for alignment output.

Write plain or gzip output with a scoped writer. Consume each view
before advancing the reader.

```mojo
from blazeseq import FastqReader, open_writer

def main() raises:
    var reader = FastqReader("input.fastq")
    with open_writer("output.fastq.gz") as writer:
        while case .some(row) = reader.next_view():
            writer.write(row)
```
"""

from blazeseq.fastq.record import FastqRecord, FastqView
from blazeseq.fastq.reader import FastqReader
from blazeseq.features import Position, Interval, Region, Strand
from blazeseq.features.attributes import AttributeIndex
from blazeseq.fasta import FastaRecord, FastaView, FastaReader
from blazeseq.fai import FaiRecord, FaiView, FaiReader
from blazeseq.fastq.record_batch import (
    FastqBatch,
    DeviceFastqBatch,
    Fastq,
    StagedFastqBatch,
    upload_batch_to_device,
    stage_batch_to_host,
    move_staged_to_device,
    download_device_batch_to_staged,
)
from blazeseq.bed import (
    BedReader,
    BedRecord,
    BedView,
    BedWriter,
    ItemRgb,
)
from blazeseq.gtf import (
    GtfReader,
    GtfRecord,
    GtfView,
    GtfStrand,
    GtfAttributes,
)
from blazeseq.gff import (
    Gff3Reader,
    Gff3Record,
    Gff3View,
    Gff3Strand,
    Gff3Attributes,
    SequenceRegion,
)

from blazeseq.io import (
    BgzfReader,
    VirtualOffset,
    BgzfBackend,
    FileReader,
    MemoryReader,
    GZFile,
    Reader,
    Tellable,
    Seekable,
    EOFError,
    LineIteratorError,
    BufferedReader,
    BufferedWriter,
    LineIterator,
    Writer,
    WriterBackend,
    FileWriter,
    WriterHandle,
    Compression,
    GzipEncoder,
    open_writer,
    DelimitedRecord,
    DelimitedView,
    DelimitedReader,
)
from blazeseq.fastq.paired import PairedFastqReader, PairError

from blazeseq.fastq.device import Seq, Qual, Both
from blazeseq.fastq.packed import PackedDnaView, Encoding
from blazeseq.fastq.device_reader import DeviceBatches

from blazeseq.alignment import (
    Alignment,
    Pileup,
    PileupColumn,
    PileupEntry,
    AlignedBlock,
    AlignedPair,
    AlignmentQueryPlan,
    Index,
    IndexFormat,
    IndexBuilder,
    IndexMetadata,
    AlignmentHeader,
    AlignmentHeaderRecord,
    AlignmentHeaderField,
    AlignmentReference,
    AlignmentFlags,
    BaseModificationGroup,
    FundamentalBase,
    ModificationCodes,
    ModificationError,
    ModificationErrorKind,
    ModificationLetters,
    ModificationStatus,
    ModificationStrand,
    parse_base_modifications,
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
    AlignmentTag,
    AlignmentTags,
    AlignmentArray,
    DecodedAlignment,
    DecodedAlignmentBatch,
    DecodedAlignmentView,
    DecodedCigar,
    DecodedTag,
    DecodedTags,
)
from blazeseq.sam import SamBatch, SamReader, SamQuery, SamRecord, SamView
from blazeseq.bam import (
    BamReader,
    BamQuery,
    BamRecord,
    BamView,
    BamBatch,
    BamBatchView,
    StagedBamBatch,
    DeviceBamBatch,
    DeviceBamGather,
    DeviceBamBatchView,
    DeviceBamView,
    DeviceBamSequence,
    DeviceBamCigar,
    DeviceBamTag,
    BamDeviceBatches,
)

from blazeseq.alignment.writer import SamWriter, BamWriter
