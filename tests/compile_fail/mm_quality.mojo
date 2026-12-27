from blazeseq import Alignment, SamReader, parse_base_modifications


def check[A: Alignment](ref row: A) raises:
    _ = parse_base_modifications("C+m,0;", row.quality(), reverse=False)


def main() raises:
    var reader = SamReader("reads.sam")
    check(reader.next_view().value())
