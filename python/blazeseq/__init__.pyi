"""Type stub for blazeseq: ensures 'reader' and other exports are known to type checkers."""

from collections.abc import Iterator
from typing import Protocol

class FastqRecordProtocol(Protocol):
    """Protocol for a single FASTQ record (read identifier, sequence, quality)."""

    @property
    def id(self) -> str:
        """Read identifier (without the leading '@')."""
        ...

    @property
    def sequence(self) -> str:
        """Sequence line (bases)."""
        ...

    @property
    def quality(self) -> str:
        """Quality line (encoded quality scores)."""
        ...

    def __len__(self) -> int:
        """Return the sequence length (number of bases)."""
        ...

    @property
    def phred_scores(self) -> list[int]:
        """Phred quality scores as a Python list of integers."""
        ...

class FastqBatchProtocol(Protocol):
    """Protocol for a batch of FASTQ records."""

    def num_records(self) -> int:
        """Return the number of records in the batch."""
        ...

    def get_record(self, index: int) -> FastqRecordProtocol:
        """Return the record at the given index (0-based)."""
        ...

    def __iter__(self) -> Iterator[FastqRecordProtocol]:
        """Iterate over records in the batch."""
        ...

class ReaderProtocol(Protocol):
    def next_record(self) -> FastqRecordProtocol: ...
    def next_batch(self, max_records: int) -> FastqBatchProtocol: ...
    def __iter__(self) -> Iterator[FastqRecordProtocol]: ...
    def __next__(self) -> FastqRecordProtocol: ...
    @property
    def records(self) -> Iterator[FastqRecordProtocol]: ...
    @property
    def batches(self) -> Iterator[FastqBatchProtocol]: ...
    def batches_with_size(self, batch_size: int) -> Iterator[FastqBatchProtocol]: ...

class FastqBatch(FastqBatchProtocol): ...

class FastqReader(ReaderProtocol):
    def __init__(
        self,
        path: str,
        quality_schema: str = ...,
        threads: int = ...,
        *,
        capacity: int = ...,
        max_capacity: int = ...,
    ) -> None: ...

def reader(
    path: str,
    quality_schema: str = ...,
    threads: int = ...,
    *,
    capacity: int = ...,
    max_capacity: int = ...,
) -> FastqReader: ...
def mojoc_path() -> str: ...
def mojopkg_path() -> str: ...

FastqRecord: type[FastqRecordProtocol]
