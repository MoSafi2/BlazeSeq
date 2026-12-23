from blazeseq import SamReader, MemoryReader, VirtualOffset


def main() raises:
    var r = SamReader(MemoryReader(""))
    r.seek(VirtualOffset(0))
