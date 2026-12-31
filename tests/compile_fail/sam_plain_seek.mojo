from blazeseq import SamReader, BytesIO, VirtualOffset


def main() raises:
    var r = SamReader(BytesIO(""))
    r.seek(VirtualOffset(0))
