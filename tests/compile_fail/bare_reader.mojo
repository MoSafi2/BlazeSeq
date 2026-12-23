from blazeseq import BedReader, MemoryReader


def main() raises:
    var reader = BedReader[3, MemoryReader](MemoryReader("x\t0\t1\n"))
    for _ in reader:
        pass
