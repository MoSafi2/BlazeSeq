from blazeseq.io.compression import GzipReader
from blazeseq.io.bgzf import BgzfReader, VirtualOffset
from blazeseq.io.bgzf_backend import BgzfBackend
from blazeseq.io.readers import (
    Reader,
    Tellable,
    Seekable,
    ByteSink,
    read_into_span,
    FileReader,
    MemoryReader,
    GZFile,
)
from blazeseq.io.writers import (
    Writer,
    WriterBackend,
    FileWriter,
    WriterHandle,
)
from blazeseq.io.buffered import (
    EOFError,
    LineIteratorError,
    BufferedReader,
    BufferedWriter,
    LineIterator,
)
from blazeseq.io.byte_range import ByteRange
from blazeseq.io.delimited import (
    DelimitedRecord,
    DelimitedReader,
    DelimitedView,
)

from blazeseq.io.output import Compression, open_writer
from blazeseq.io.encode import GzipEncoder
