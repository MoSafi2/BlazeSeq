from blazeseq import BedReader, BytesIO


def main() raises:
    var reader = BedReader[3, BytesIO](BytesIO("x\t0\t1\n"))
    for _ in reader:
        pass
