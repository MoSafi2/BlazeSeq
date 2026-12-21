"""Compare complete query results, including duplicates and order."""
from std.sys import argv
from blazeseq import BamReader, SamReader, Index, Region
from blazeseq.alignment.cursor import _QuerySource
from blaze import emit


def run[R: _QuerySource & Deinitable](var reader: R) raises:
    var args = argv()
    var index: Index
    if args[3] == "build":
        var start = reader.tell()
        index = Index.build(reader)
        reader.seek(start)
    else:
        index = Index(args[3])
    var regions = List[Region]()
    for i in range(4, len(args), 3):
        var region = Region(args[i], Int(args[i + 1]), Int(args[i + 2]))
        regions.append(region.copy())
        var hits = reader.query(index, region)
        while case .some(row) = hits.next_view():
            emit(row)
        print("#")
    var merged = reader.query_many(index, regions)
    while case .some(row) = merged.next_view():
        emit(row)
    print("#")
    var tail = reader.query_unmapped(index)
    while case .some(row) = tail.next_view():
        emit(row)
    print("#")


def main() raises:
    var args = argv()
    if args[1].endswith(".bam"):
        run(BamReader(args[1], workers=Int(args[2])))
    else:
        run(SamReader.open_bgzf(args[1], workers=Int(args[2])))
