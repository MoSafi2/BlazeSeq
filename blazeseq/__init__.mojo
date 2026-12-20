"""Read and write sequencing records with BlazeSeq.

Read FASTQ, FASTA, FAI, BED, GFF3 and GTF. Use a FASTQ view for the
current record, an owned record to keep its fields or a columnar batch
for reuse and GPU transfer. Checked FASTQ reads return None at EOF
and raise ParseError on failure. Single-reader iterators report errors
and stop.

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
from blazeseq.fasta import FastaRecord, FastaReader
from blazeseq.fai import FaiRecord, FaiView, FaiReader
from blazeseq.fastq.record_batch import (
    FastqBatch,
    DeviceFastqBatch,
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
    Strand,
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
    FileReader,
    MemoryReader,
    GZFile,
    Reader,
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
    DelimitedReader,
)
from blazeseq.fastq.paired import PairedFastqReader, PairError

from blazeseq.fastq.device import Full, Seq, Qual, Both
from blazeseq.fastq.packed import PackedDnaView, Encoding
from blazeseq.fastq.device_reader import DeviceBatches
