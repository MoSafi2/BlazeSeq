def scan[stage: Int](mut r: BamReader[Input]) raises:
    var rows = 0
    var ids = 0
    var starts = 0
    var ops = 0
    var ends = 0
    var skips = 0
    var refs = 0
    var left = 0
    var right = 0
    var introns = Dict[Tuple[Int, Int, Int], Int]()
    external_call["stamp", NoneType]()
    while case .some(row) = r.next_view():
        if Int(row.flags().bits) & 0x904:
            continue
        comptime if stage < 5:
            rows += 1
        comptime if stage >= 1:
            var tid = row.reference_id().value()
            var pos = row.position().value()
            comptime if stage < 5:
                ids += tid
                starts += pos
            comptime if stage >= 2:
                for op in row.cigar():
                    comptime if stage < 5:
                        ops += 1
                    comptime if stage >= 3:
                        if op.kind == CigarKind.SKIP:
                            var end = pos + op.length
                            comptime if stage < 5:
                                skips += 1
                                refs += tid
                                left += pos
                                right += end
                            comptime if stage >= 4:
                                ref count = introns.setdefault((tid, pos, end), 0)
                                count += 1
                    if op.kind.consumes_reference():
                        pos += op.length
                comptime if stage < 5:
                    ends += pos
    external_call["stamp", NoneType]()
    print(rows, ids, starts, ops, ends, skips, refs, left, right)
    for k in introns:
        print(k[0], k[1], k[2], introns[k])
    external_call["stamp", NoneType]()


def main() raises:
    var args = argv()
    var stage = Int(args[2])
    var slots = List[Chunk](capacity=16)
    for _ in range(16):
        slots.append(Chunk(True))
    var gate = external_call["gate_new", Int]()
    var link = Link(
        gate, slots.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    )
    var jobs = List[Producer]()
    jobs.append(
        Producer(BgzfReader(FileReader(Path(args[1])), workers=Int(args[3]) - 1), link)
    )
    var pool = _Pool(jobs^, 2)
    pool.submit(0, True)
    var r = BamReader(decoded=Input(link, -1, 0))
    comptime for i in range(6):
        if stage == i:
            scan[i](r)
    link.finish()
    pool.wait(0)
    pool.close()
    external_call["gate_delete", NoneType](gate)
    _ = slots^
