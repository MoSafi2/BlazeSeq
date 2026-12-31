from blazeseq.fastq import PairedFastqReader
from blazeseq.io import BytesIO


def main() raises:
    var row = "@x\nA\n+\nI\n"
    var p = PairedFastqReader(BytesIO(row + row), BytesIO(row))
    with p as pairs:
        for a, b in pairs:
            for x, y in pairs:
                print(x.id(), y.id())
            print(a.id(), b.id())
