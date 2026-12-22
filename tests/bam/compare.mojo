"""Compare all mandatory BAM fields to a samtools rendering in lockstep.

    samtools view -h --no-PG -o reference.sam input.bam
    pixi run mojo run -I . tests/bam/compare.mojo input.bam reference.sam

Optional tags have different binary and text encodings and are tested separately.
"""

from blazeseq import BamReader, SamReader, BgzfBackend
from blazeseq.CONSTS import DEFAULT_CAPACITY
from std.sys import argv
from std.testing import assert_equal, assert_true


def compare(
    bam_path: String,
    sam_path: String,
    capacity: Int = DEFAULT_CAPACITY,
    backend: BgzfBackend = .auto,
) raises -> Int:
    var bam = BamReader(bam_path, capacity=capacity, backend=backend)
    var sam = SamReader(sam_path, capacity=capacity)
    assert_equal(bam.header().reference_count(), sam.header().reference_count())
    for i in range(bam.header().reference_count()):
        assert_equal(
            bam.header().reference(i).value().name,
            sam.header().reference(i).value().name,
        )
        assert_equal(bam.header().lengths[i], sam.header().lengths[i])
    var count = 0
    while case .some(b) = bam.next_view():
        var other = sam.next_view()
        if not other:
            raise Error("SAM ended before BAM record ", count + 1)
        var s = other.value()
        try:
            assert_equal(String(b.qname()), String(s.qname()))
            assert_equal(b.flags().bits, s.flags().bits)
            assert_equal(String(b.reference_name()), String(s.reference_name()))
            assert_equal(b.position().or_else(-1), s.position().or_else(-1))
            assert_equal(
                String(b.mate_reference_name()), String(s.mate_reference_name())
            )
            assert_equal(
                b.mate_position().or_else(-1), s.mate_position().or_else(-1)
            )
            assert_equal(
                b.mapping_quality().or_else(255),
                s.mapping_quality().or_else(255),
            )
            assert_equal(b.template_length(), s.template_length())
            assert_equal(
                String(b.cigar().checked()), String(s.cigar().checked())
            )
            assert_equal(String(b.sequence()), String(s.sequence()))
            assert_equal(
                String(b.quality().checked()), String(s.quality().checked())
            )
            assert_equal(b.sequence_length(), s.sequence_length())
            for i in range(b.sequence_length()):
                assert_equal(b.sequence()[i], s.sequence()[i])
            for i in range(len(b.quality())):
                assert_equal(b.phred(i), s.phred(i))
        except e:
            raise Error(
                "Mismatch at record ",
                count + 1,
                " (",
                String(b.qname()),
                "): ",
                e,
            )
        count += 1
    assert_true(not sam.next_view(), "SAM contains extra records")
    return count


def main() raises:
    if len(argv()) != 3:
        raise Error("Expected input.bam and reference.sam")
    print(compare(String(argv()[1]), String(argv()[2])), "records matched")
