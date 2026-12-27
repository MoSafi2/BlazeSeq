from blazeseq import SamReader


def main() raises:
    var reader = SamReader("reads.sam")
    var text = reader.header().raw_text()
    _ = reader.next_view()
    print(len(text))
