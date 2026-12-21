"""
BlazeSeq Python bindings — high-performance FASTQ parsing.

Install from PyPI (wheels only):
    pip install blazeseq

Usage:
    import blazeseq
    p = blazeseq.reader("file.fastq")  # quality_schema defaults to "generic"
    for rec in p.records:
        print(rec.id, rec.sequence)
    for batch in p.batches:
        for rec in batch:
            ...
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Iterator, Protocol, cast

from blazeseq._loader import _get_extension_module

_mod: Any = _get_extension_module()

# Default batch size for reader.batches iteration
_DEFAULT_BATCH_SIZE = 100


# ---------------------------------------------------------------------------
# Protocol definitions for type checkers (extension types are dynamic at runtime)
# ---------------------------------------------------------------------------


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
    """Single-pass FASTQ operations. All access modes share the same position."""

    def next_record(self) -> FastqRecordProtocol:
        """Return the next read. Clean EOF raises StopIteration and malformed data propagates an exception."""
        ...

    def next_batch(self, max_records: int) -> FastqBatchProtocol:
        """Read at most max_records reads. Use a positive limit. Only clean EOF raises StopIteration."""
        ...

    def __iter__(self) -> Iterator[FastqRecordProtocol]:
        """Iterate the remaining reads from the current position."""
        ...

    def __next__(self) -> FastqRecordProtocol:
        """Read one record. Only clean EOF raises StopIteration."""
        ...

    @property
    def records(self) -> Iterator[FastqRecordProtocol]:
        """Iterate the remaining reads individually."""
        ...

    @property
    def batches(self) -> Iterator[FastqBatchProtocol]:
        """Iterate batches of up to 100 records. The final batch may be smaller."""
        ...

    def batches_with_size(self, batch_size: int) -> Iterator[FastqBatchProtocol]:
        """Iterate groups of up to batch_size reads. Choose a positive size to bound the number of records per group."""
        ...


def _get_prop(raw: Any, name: str) -> Any:
    """Get attribute from extension record; call if method (so id/sequence/quality/phred_scores work as properties)."""
    val = getattr(raw, name)
    return val() if callable(val) else val


def _wrap_record(raw: Any) -> FastqRecordProtocol:
    """Wrap extension FastqRecord so id, sequence, quality, phred_scores are Python properties."""
    return _FastqRecordWrapper(raw)


class _FastqRecordWrapper:
    """Wraps extension FastqRecord and exposes id, sequence, quality, phred_scores as properties."""

    __slots__ = ("_raw",)

    def __init__(self, raw: Any) -> None:
        self._raw = raw

    @property
    def id(self) -> str:
        return _get_prop(self._raw, "id")

    @property
    def sequence(self) -> str:
        return _get_prop(self._raw, "sequence")

    @property
    def quality(self) -> str:
        return _get_prop(self._raw, "quality")

    @property
    def phred_scores(self) -> list[int]:
        return _get_prop(self._raw, "phred_scores")

    def __len__(self) -> int:
        return int(self._raw.__len__())

    def __getattr__(self, name: str) -> Any:
        return getattr(self._raw, name)


class FastqBatch:
    """An owned group of reads. Iterate it to access individual records without collecting the entire input."""

    def __init__(self, raw: Any) -> None:
        """Wrap a native batch. Use FastqReader.next_batch to obtain a batch from a file."""
        self._raw = raw

    def num_records(self) -> int:
        """Return the number of reads in this batch."""
        return self._raw.num_records()

    def get_record(self, index: int) -> FastqRecordProtocol:
        """Access a record by zero-based index within this batch."""
        return _wrap_record(self._raw.get_record(index))

    def __iter__(self) -> Iterator[FastqRecordProtocol]:
        # Keep the owning batch alive throughout iteration.
        """Yield every record in order while keeping its batch alive."""
        for index in range(self.num_records()):
            yield self.get_record(index)


class FastqReader:
    """Read plain or compressed FASTQ by content. Only EOF stops iteration."""

    def __init__(
        self,
        path: str,
        quality_schema: str = "generic",
        threads: int = 1,
        *,
        capacity: int = 256 * 1024,
        max_capacity: int = 256 * 1024**2,
    ):
        """Open a path using the selected quality schema. Capacity limits apply to the buffered input in bytes."""
        self._raw = _mod.reader(
            str(path), quality_schema, threads, capacity, max_capacity
        )

    def __iter__(self) -> FastqReader:
        """Iterate the remaining reads from the current position."""
        return self

    def __next__(self) -> FastqRecordProtocol:
        """Read one record. Only clean EOF raises StopIteration."""
        return self.next_record()

    def next_record(self) -> FastqRecordProtocol:
        """Return the next read. Clean EOF raises StopIteration and malformed data propagates an exception."""
        record = self._raw.next_record()
        if record is None:
            raise StopIteration
        return _wrap_record(record)

    def next_batch(self, max_records: int) -> FastqBatch:
        """Read at most max_records reads. Use a positive limit. Only clean EOF raises StopIteration."""
        batch = self._raw.next_batch(max_records)
        if batch is None:
            raise StopIteration
        return FastqBatch(batch)

    @property
    def records(self) -> FastqReader:
        """Iterate the remaining reads individually."""
        return self

    @property
    def batches(self) -> Iterator[FastqBatch]:
        """Iterate batches of up to 100 records. The final batch may be smaller."""
        return self.batches_with_size(_DEFAULT_BATCH_SIZE)

    def batches_with_size(self, batch_size: int) -> Iterator[FastqBatch]:
        """Iterate groups of up to batch_size reads. Choose a positive size to bound the number of records per group."""
        while True:
            try:
                batch = self.next_batch(batch_size)
            except StopIteration:
                return
            yield batch


def reader(
    path: str,
    quality_schema: str = "generic",
    threads: int = 1,
    *,
    capacity: int = 256 * 1024,
    max_capacity: int = 256 * 1024**2,
) -> FastqReader:
    """Open one FASTQ stream. Paths may point to plain or gzip input. Pass threads above one for parallel decoding on seekable gzip files."""
    return FastqReader(
        path, quality_schema, threads, capacity=capacity, max_capacity=max_capacity
    )


def mojoc_path() -> str:
    """Return the directory containing the precompiled ``blazeseq.mojoc``.

    Use this from Mojo projects to import the package installed via pip:
    mojo build -I $(python -c 'import blazeseq; print(blazeseq.mojoc_path())') your_app.mojo

    """
    return str(Path(__file__).resolve().parent / "mojoc")


def mojopkg_path() -> str:
    """Compatibility alias for :func:`mojoc_path`."""
    return mojoc_path()


# Re-export extension types (runtime); for type checkers, use the Protocol types above
FastqRecord: type[FastqRecordProtocol] = cast(
    type[FastqRecordProtocol], _mod.FastqRecord
)

__all__ = [
    "reader",
    "FastqReader",
    "FastqRecord",
    "FastqBatch",
    "ReaderProtocol",
    "FastqBatchProtocol",
    "FastqRecordProtocol",
    "mojoc_path",
    "mojopkg_path",
]
