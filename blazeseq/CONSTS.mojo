"""Central constants for BlazeSeq. General consts live here; quality-schema-specific
symbols are in blazeseq.fastq.quality_schema."""
from std.sys.info import simd_width_of

# Size units
comptime KB = 1024
"""Bytes in one kibibyte (1024)."""
comptime MB = 1024 * KB
"""Bytes in one mebibyte."""
comptime GB = 1024 * MB
"""Bytes in one gibibyte."""

# FASTQ/FASTA line markers (ASCII codes)
comptime USE_SIMD = True
"""Compile-time switch for vectorized scanning."""
comptime read_header: UInt8 = 64  # ord("@")
"""ASCII @ marker introducing a FASTQ header."""
comptime quality_header: UInt8 = 43  # ord("+")
"""ASCII + marker separating sequence and quality lines."""
comptime new_line: UInt8 = 10  # ord("\n")
"""ASCII line feed byte."""
comptime carriage_return: UInt8 = 13  # ord("\r")
"""ASCII carriage return byte used in CRLF endings."""
comptime fasta_header: UInt8 = 62  # ord(">")
"""ASCII greater-than marker introducing a FASTA header."""

# Sentinel error message for end-of-stream; used by parser/buffered iterators to stop iteration.
comptime EOF = "EOF"
"""End-of-input diagnostic sentinel."""

# SIMD and dtype
comptime simd_width: Int = simd_width_of[UInt8]()
"""Native vector width in byte lanes."""
comptime U8: DType = .uint8
"""Unsigned byte data type for vector operations."""

# Buffer and capacity
comptime DEFAULT_CAPACITY = 256 * KB
"""Default initial buffer size in bytes."""
comptime FASTQ_MAX_CAPACITY = 256 * MB
"""Default growth limit for FASTQ input buffers in bytes."""
comptime MAX_SHIFT = 30
"""Binary exponent defining the general buffer size limit."""
comptime MAX_CAPACITY = 2**MAX_SHIFT
"""General buffer growth limit in bytes."""
