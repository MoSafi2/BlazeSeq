from blazeseq import BamBatchView


def main() raises:
    var data = List[Byte]()
    var offsets: List[Int64] = [0]
    var batch = BamBatchView(Span(data), Span(offsets))
    offsets.append(42)
    print(len(batch))
