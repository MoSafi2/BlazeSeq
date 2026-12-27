from blazeseq import SamReader, Index


def main() raises:
    var sam = SamReader("reads.sam.gz")
    _ = Index.build(sam)
