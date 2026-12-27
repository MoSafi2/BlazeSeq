from std.sys import argv
from std.time import perf_counter_ns
from std.pathlib import Path
from blazeseq.io.readers import FileReader
from blazeseq.fasta.reader import FastaReader
from blazeseq.bed.reader import BedReader
from blazeseq.fai.reader import FaiReader
from blazeseq.gff.reader import Gff3Reader
from blazeseq.gtf.reader import GtfReader


def main() raises:
    var mode = String(argv()[1])
    var path = String(argv()[2])
    var n = Int(argv()[3])
    if mode == "fasta-records":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = FastaReader[FileReader](FileReader(Path(path)))
            for row in reader.records():
                count += 1
                digest += len(row)
            print(mode, trial, count, digest, perf_counter_ns() - start)
    if mode == "bed-views":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = BedReader[3, FileReader](FileReader(Path(path)))
            for row in reader.views():
                count += 1
                digest += Int(row.chrom_end())
                if n == 1:
                    print("columns", row.num_fields())
            print(mode, trial, count, digest, perf_counter_ns() - start)
    if mode == "bed-records":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = BedReader[3, FileReader](FileReader(Path(path)))
            for row in reader.records():
                count += 1
                digest += Int(row.chrom_end())
            print(mode, trial, count, digest, perf_counter_ns() - start)
    if mode == "fai-views":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = FaiReader[FileReader](FileReader(Path(path)))
            for row in reader.views():
                count += 1
                digest += Int(row.length())
            print(mode, trial, count, digest, perf_counter_ns() - start)
    if mode == "fai-records":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = FaiReader[FileReader](FileReader(Path(path)))
            for row in reader.records():
                count += 1
                digest += len(row)
            print(mode, trial, count, digest, perf_counter_ns() - start)
    if mode == "gff-views":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = Gff3Reader[FileReader](FileReader(Path(path)))
            for row in reader.views():
                count += 1
                digest += Int(row.end())
            print(mode, trial, count, digest, perf_counter_ns() - start)
    if mode == "gff-records":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = Gff3Reader[FileReader](FileReader(Path(path)))
            for row in reader.records():
                count += 1
                digest += Int(row.end())
            print(mode, trial, count, digest, perf_counter_ns() - start)
    if mode == "gtf-views":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = GtfReader[FileReader](FileReader(Path(path)))
            for row in reader.views():
                count += 1
                digest += Int(row.end())
            print(mode, trial, count, digest, perf_counter_ns() - start)
    if mode == "gtf-records":
        for trial in range(n):
            var count = 0
            var digest = 0
            var start = perf_counter_ns()
            var reader = GtfReader[FileReader](FileReader(Path(path)))
            for row in reader.records():
                count += 1
                digest += Int(row.end())
                if n == 1:
                    print(
                        "gene",
                        row.Attributes.gene_id.to_string(),
                        "|",
                        row.Attributes.transcript_id.to_string(),
                    )
            print(mode, trial, count, digest, perf_counter_ns() - start)
