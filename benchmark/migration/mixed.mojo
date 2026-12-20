from blazeseq.fastq.reader import FastqReader
from std.sys import argv
from std.time import perf_counter_ns


def main() raises:
    for trial in range(26):
        var path = String(argv()[1 + trial % 2])
        var count = 0
        var digest = 0
        var start = perf_counter_ns()
        var reader0 = FastqReader(path)
        for row in reader0.views():
            count += 1
            digest += len(row)
        var took = perf_counter_ns() - start
        print("path", trial, "views()", count, digest, took)
        count = 0
        digest = 0
        start = perf_counter_ns()
        var reader1 = FastqReader(path)
        for row in reader1.records():
            count += 1
            digest += len(row)
        took = perf_counter_ns() - start
        print("path", trial, "records()", count, digest, took)
        count = 0
        digest = 0
        start = perf_counter_ns()
        var reader2 = FastqReader(path)
        for row in reader2.batches(4096):
            count += len(row)
            digest += row.seq_len()
        took = perf_counter_ns() - start
        print("path", trial, "batches(4096)", count, digest, took)
        count = 0
        digest = 0
        start = perf_counter_ns()
        var reader3 = FastqReader(path)
        for row in reader3.batches(2):
            count += len(row)
            digest += row.seq_len()
        took = perf_counter_ns() - start
        print("path", trial, "batches(2)", count, digest, took)
