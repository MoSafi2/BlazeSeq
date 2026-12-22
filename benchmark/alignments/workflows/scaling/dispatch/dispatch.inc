from blazeseq.io.bgzf import _Slot


@fieldwise_init
struct Shared(ImplicitlyCopyable):
    var queue: Int
    var slots: Pointer[_Slot, MutUntrackedOrigin]
    var capacity: Int
    var batch: Bool

    def head(self) -> Int:
        return external_call["ordered", Int](self.queue)

    def release(self, i: Int):
        external_call["release_slot", NoneType](self.queue, i)


@fieldwise_init
struct Inflate(_Task):
    var shared: Shared

    def run(mut self):
        var s = self.shared
        while True:
            var first = 0
            var count = external_call["get_job", Int](
                s.queue, Pointer(to=first)
            )
            if count == 0:
                return
            for j in range(count):
                var i = (first + j) % s.capacity
                s.slots.unsafe_offset(i)[].run()
                if not s.batch:
                    external_call["complete", NoneType](s.queue, i)
            if s.batch:
                external_call["complete_batch", NoneType](s.queue, first, count)


@fieldwise_init
struct Feed(_Task):
    var src: BgzfReader[FileReader]
    var shared: Shared
    var link: Link
    var width: Int
    var producer_retires: Bool

    def transfer(self) -> Bool:
        var i = self.shared.head()
        if i < 0:
            return False
        ref member = self.shared.slots.unsafe_offset(i)[]
        if member.error:
            abort(member.error)
        if member.size:
            var dst = self.link.pop(0)
            ref chunk = self.link.slots.unsafe_offset(dst)[]
            swap(chunk.data, member.output)
            chunk.size = member.size
            self.link.push(1, dst)
        self.shared.release(i)
        return True

    def run(mut self):
        var s = self.shared
        var next = 0
        var eof = False
        try:
            while not eof:
                var reserved = 0
                var count = 0
                var packed = 0
                if not s.batch:
                    while not external_call["claim", Int](
                        s.queue, self.width, Int(not self.producer_retires)
                    ):
                        _ = self.transfer()
                    reserved = self.width
                while count < self.width:
                    var (size, n) = self.src._next_frame()
                    if not size:
                        eof = True
                        break
                    if s.batch:
                        if packed + size > 131072:
                            break
                        _ = external_call["claim", Int](s.queue, 1, 1)
                        reserved += 1
                    s.slots.unsafe_offset(next)[].load(
                        self.src._input.take(size), n
                    )
                    next = (next + 1) % s.capacity
                    count += 1
                    packed += size
                external_call["publish", NoneType](
                    s.queue, reserved, count, Int(eof)
                )
        except e:
            abort(String(e))
        if self.producer_retires:
            while self.transfer():
                pass
            self.link.finish()


@fieldwise_init
struct OrderedInput(Reader):
    comptime requires_init = False
    var shared: Shared
    var slot: Int
    var offset: Int

    def read_into(mut self, mut dst: Some[ByteSink]) raises:
        while self.slot < 0:
            self.slot = self.shared.head()
            if self.slot < 0:
                return
            ref head = self.shared.slots.unsafe_offset(self.slot)[]
            if head.error:
                abort(head.error)
            if not head.size:
                self.shared.release(self.slot)
                self.slot = -1
            self.offset = 0
        ref slot = self.shared.slots.unsafe_offset(self.slot)[]
        var n = min(dst.remaining(), slot.size - self.offset)
        dst.extend(Span(slot.output)[self.offset : self.offset + n])
        self.offset += n
        if self.offset == slot.size:
            self.shared.release(self.slot)
            self.slot = -1


def scan[R: Reader](mut r: BamReader[R], mut summary: Summary) raises:
    guard case .some(row) = r.next_view() else:
        raise Error("Expected nonempty BAM")
    external_call["first_record", NoneType]()
    summary.add(row)
    while case .some(other) = r.next_view():
        summary.add(other)


def main() raises:
    var args = argv()
    var n = Int(args[3])
    var producer = args[4] == "B"
    var group = Int(args[5])
    var capacity = Int(args[6])
    if (
        n < 4
        or capacity < 1
        or group < 0
        or group > capacity
        or (producer and group == 0)
    ):
        raise Error("Invalid pool dimensions")
    var summary = Summary(args[2])
    external_call["begin_open", NoneType]()
    var src = BgzfReader(FileReader(Path(args[1])), workers=1)
    var storage = List[_Slot](capacity=capacity)
    for _ in range(capacity):
        storage.append(_Slot(src.backend()))
    var queue = external_call["queue_new", Int](capacity)
    var shared = Shared(
        queue,
        storage.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
        capacity,
        group == 0,
    )
    var chunks = List[Chunk](capacity=16)
    for _ in range(16):
        chunks.append(Chunk(producer))
    var gate = external_call["gate_new", Int]()
    var link = Link(
        gate, chunks.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
    )
    var jobs = List[Inflate]()
    for _ in range(n - 2):
        jobs.append(Inflate(shared))
    var workers = _Pool(jobs^, n - 1)
    var tasks = List[Feed]()
    tasks.append(
        Feed(src^, shared, link, group if group else capacity, producer)
    )
    var feeder = _Pool(tasks^, 2)
    for i in range(n - 2):
        workers.submit(i, True)
    feeder.submit(0, True)
    try:
        if producer:
            var reader = BamReader(decoded=Input(link, -1, 0))
            scan(reader, summary)
        else:
            var reader = BamReader(decoded=OrderedInput(shared, -1, 0))
            scan(reader, summary)
    except e:
        abort(String(e))
    feeder.wait(0)
    feeder.close()
    for i in range(n - 2):
        workers.wait(i)
    workers.close()
    external_call["queue_delete", NoneType](queue)
    external_call["gate_delete", NoneType](gate)
    _ = storage^
    _ = chunks^
    summary.emit()
