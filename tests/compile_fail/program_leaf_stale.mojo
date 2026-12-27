from blazeseq import SamReader


def main() raises:
    var reader = SamReader("reads.sam")
    var leaves = reader.header().program_leaves()
    _ = reader.next_view()
    print(leaves[0].kind())
