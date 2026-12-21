from blazeseq import SamReader


def main() raises:
    var reader = SamReader("reads.sam")
    var sample = reader.header().read_group("rg").value().get("SM").value()
    _ = reader.next_view()
    print(sample)
