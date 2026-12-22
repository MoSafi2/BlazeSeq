from blazeseq.io import BgzfReader, FileReader, ByteSink, Reader
from blazeseq.io._pool import _Task, _Pool
from blazeseq import AlignmentBatch
from std.ffi import external_call
from std.pathlib import Path
from std.os import abort


# Standalone experiment for verified local files. Fail fast on input errors.
# Join all participants before releasing shared slots or the gate.
struct Chunk(Movable):
    var data: List[Byte]
    var size: Int
    var rows: List[AlignmentBatch]

    def __init__(out self, compressed: Bool):
        self.data = List[Byte](length=65537 if compressed else 0, fill=0)
        self.size = 0
        self.rows = List[AlignmentBatch](capacity=8)


@fieldwise_init
struct Link(ImplicitlyCopyable):
    var gate: Int
    var slots: Pointer[Chunk, MutUntrackedOrigin]

    def pop(self, lane: Int) -> Int:
        return external_call["gate_pop", Int](self.gate, lane)

    def push(self, lane: Int, i: Int):
        external_call["gate_push", NoneType](self.gate, lane, i)

    def finish(self):
        external_call["gate_end", NoneType](self.gate)


@fieldwise_init
struct Producer(_Task):
    var src: BgzfReader[FileReader]
    var link: Link

    def run(mut self):
        try:
            while self.src._advance():
                if not self.src._end:
                    continue
                var i = self.link.pop(0)
                if i < 0:
                    break
                ref chunk = self.link.slots.unsafe_offset(i)[]
                swap(chunk.data, self.src._out)
                chunk.size = self.src._end
                self.link.push(1, i)
        except e:
            abort(String(e))
        self.link.finish()


@fieldwise_init
struct Input(Reader):
    comptime requires_init = False
    var link: Link
    var slot: Int
    var offset: Int

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        if self.slot < 0:
            self.slot = self.link.pop(1)
            if self.slot < 0:
                return
            self.offset = 0
        ref chunk = self.link.slots.unsafe_offset(self.slot)[]
        var n = min(dst.remaining(), chunk.size - self.offset)
        dst.extend(Span(chunk.data)[self.offset : self.offset + n])
        self.offset += n
        if self.offset == chunk.size:
            self.link.push(0, self.slot)
            self.slot = -1


@fieldwise_init
struct Consumer(_Task):
    var summary: Summary
    var link: Link

    def run(mut self):
        try:
            while True:
                var i = self.link.pop(1)
                if i < 0:
                    return
                ref chunk = self.link.slots.unsafe_offset(i)[]
                for j in range(len(chunk.rows)):
                    for row in chunk.rows[j]:
                        self.summary.add(row)
                chunk.rows.clear()
                self.link.push(0, i)
        except e:
            abort(String(e))


def main() raises:
    var args = argv()
    var n = Int(args[3])
    var mode = args[4]
    var summary = Summary(args[2])
    var slots = List[Chunk](capacity=16)
    for _ in range(16):
        slots.append(Chunk(mode == "B"))
    var gate = external_call["gate_new", Int]()
    var link = Link(
        gate, slots.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    )
    if mode == "B":
        var jobs = List[Producer]()
        jobs.append(
            Producer(BgzfReader(FileReader(Path(args[1])), workers=n - 1), link)
        )
        var pool = _Pool(jobs^, 2)
        pool.submit(0, True)
        try:
            var r = BamReader(decoded=Input(link, -1, 0))
            while case .some(row) = r.next_view():
                summary.add(row)
        except e:
            abort(String(e))
        link.finish()
        pool.wait(0)
        pool.close()
    else:
        var k = 1 if mode == "C" else 2
        var jobs = List[Consumer]()
        for _ in range(k):
            jobs.append(Consumer(Summary(args[2]), link))
        var pool = _Pool(jobs^, k + 1)
        var r = BamReader(args[1], workers=n - k)
        var stream = r^.batches()
        for i in range(k):
            pool.submit(i, True)
        try:
            var done = False
            while not done:
                var i = link.pop(0)
                ref chunk = link.slots.unsafe_offset(i)[]
                for _ in range(8):
                    guard case .some(var batch) = stream.next_batch() else:
                        done = True
                        break
                    chunk.rows.append(batch^)
                link.push(1, i)
        except e:
            abort(String(e))
        link.finish()
        for i in range(k):
            pool.wait(i)
            ref part = pool.slot(i).summary
            for j in range(len(part.counts)):
                summary.counts[j] += part.counts[j]
            for j in range(4):
                summary.bases[j] += part.bases[j]
            for key in part.junctions:
                ref v = summary.junctions.setdefault(key, 0)
                v += part.junctions[key]
        pool.close()
    external_call["gate_delete", NoneType](gate)
    _ = slots^
    summary.emit()
