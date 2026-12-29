"""Shared input for the multicore FASTQ benchmarks."""

from blazeseq import FastqBatch

# Limit the memory used by a batch of 40 kb reads.
comptime CPU_ROWS = 1024


def sequences(
    batch: FastqBatch,
) -> List[type_of(batch[0].sequence().as_bytes())]:
    """Borrow spans before entering non-raising parallel workers."""
    var reads = List[type_of(batch[0].sequence().as_bytes())](
        capacity=len(batch)
    )
    for row in batch:
        reads.append(row.sequence().as_bytes())
    return reads^
