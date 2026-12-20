from blazeseq.fastq import PairedFastqReader
from blazeseq.io import MemoryReader


def main() raises:
    var reader = PairedFastqReader(MemoryReader(""), MemoryReader(""))
    for pair in reader:
        print(pair)
