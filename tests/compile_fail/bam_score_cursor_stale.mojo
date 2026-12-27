from blazeseq import BamReader


def main() raises:
    var reader = BamReader("reads.bam")
    var scores = reader.next_view().value().quality().cursor()
    _ = reader.next_view()
    print(Bool(scores.next_score()))
