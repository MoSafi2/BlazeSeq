from blazeseq.fastq.record import FastqRecord
from blazeseq.fastq.quality_schema import QualitySchema, generic_schema
import std.random as random
from std.time import perf_counter_ns

comptime QUAL_LOWER: Int64 = 33
comptime QUAL_UPPER: Int64 = 126


def generate_fastq_record(
    length: Int, schema: QualitySchema = generic_schema
) raises -> FastqRecord:
    var DNA_BASES = ["A", "T", "G", "C", "N"]
    var HEADER = "@"

    var seq = String(capacity_bytes=length)
    var qual = String(capacity_bytes=length)

    random.seed(Int(perf_counter_ns()) % (2**32))

    var last_base = Int64(len(DNA_BASES) - 1)
    for _ in range(length):
        var index = Int(random.random_si64(min=0, max=last_base))
        var letter = DNA_BASES[index]
        seq += letter
        var chr_ = Int(random.random_si64(min=QUAL_LOWER, max=QUAL_UPPER))
        qual += chr(chr_)
    return FastqRecord(HEADER, seq, qual, schema)


def main() raises:
    print(generate_fastq_record(50))
