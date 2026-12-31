from blazeseq import SamReader, BytesIO


def main() raises:
    var r = SamReader(BytesIO("r\t4\t*\t0\t0\t*\t*\t0\t0\tA\t!\n"))
    var seq = r.next_view().value().sequence()
    _ = r.next_view()
    print(seq)
