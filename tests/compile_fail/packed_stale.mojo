from blazeseq import PackedDnaView, Encoding


def main():
    var words = List[UInt32](fill=0, length=2)
    var view = PackedDnaView[Encoding.dna2, _](words[:], 1)
    words.clear()
    print(view[0])
