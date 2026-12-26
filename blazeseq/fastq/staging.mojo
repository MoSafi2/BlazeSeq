"""Bounded pinned slots for stream-ordered FASTQ uploads."""

from max.gpu.host import DeviceContext, DeviceBuffer, HostBuffer, DeviceEvent
from std.sys import size_of
from blazeseq.fastq.device import _Layout, _Buffers, _dtype
from blazeseq.fastq.packed import Encoding, _pack, _elements
from blazeseq.fastq.record import FastqView


# Pack whole groups incrementally so scratch stays bounded even on long reads.
comptime _PACK_BLOCK = 256 * 1024


def _sum(a: Int, b: Int) raises -> Int:
    if a < 0 or b < 0 or b > Int.max - a:
        raise Error("FASTQ staging size overflow")
    return a + b


def _bytes[d: DType](count: Int) raises -> Int:
    if count < 0 or count > Int.max // size_of[d]():
        raise Error("FASTQ column size overflow")
    return count * size_of[d]()


def _grow(cap: Int, required: Int) -> Int:
    if cap >= required:
        return cap
    if cap > Int.max // 2:
        return required
    return max(2 * cap, required)


struct _Column[d: DType](Movable):
    var storage: Optional[HostBuffer[Self.d]]

    def __init__(out self):
        self.storage = None

    def capacity(self) -> Int:
        return len(self.storage.value()) if self.storage else 0

    def reserve(
        mut self,
        ctx: DeviceContext,
        required: Int,
        used: Int,
        mut available: Int,
    ) raises -> Bool:
        var old = self.capacity()
        if required <= old:
            return True
        var target = _grow(old, required)
        # Flush a partial slot if geometric growth cannot fit alongside
        # the live buffer. Exact-size growth here can recopy a large column
        # for every remaining row. Empty slots start with old == 0.
        if target > available // size_of[Self.d]():
            return False
        var next = ctx.enqueue_create_host_buffer[Self.d](target)
        if used:
            next.as_span()[:used].copy_from(
                self.storage.value().as_span()[:used]
            )
        self.storage = next^
        available -= _bytes[Self.d](target - old)
        return True

    def upload(
        self, ctx: DeviceContext, dst: DeviceBuffer[Self.d], n: Int
    ) raises:
        if n > self.capacity() or n > len(dst):
            raise Error("Invalid transfer range")
        if n:
            ctx.enqueue_copy(
                dst.create_sub_buffer[Self.d](0, n),
                self.storage.value().create_sub_buffer[Self.d](0, n),
            )


struct _Slot[B: _Layout](Movable):
    var seq: _Column[_dtype[Self.B.encoding]]
    var qual: _Column[.uint8]
    var ids: _Column[.uint8]
    var ends: _Column[.int64]
    var id_ends: _Column[.int64]
    var rows: Int
    var bases: Int
    var names: Int
    var event: DeviceEvent
    var inflight: Bool

    def __init__(out self, ctx: DeviceContext) raises:
        self.seq = _Column[_dtype[Self.B.encoding]]()
        self.qual = _Column[.uint8]()
        self.ids = _Column[.uint8]()
        self.ends = _Column[.int64]()
        self.id_ends = _Column[.int64]()
        self.rows = 0
        self.names = 0
        self.bases = 0
        self.event = ctx.create_event()
        self.inflight = False

    def wait(mut self) raises:
        if self.inflight:
            self.event.synchronize()
            self.inflight = False

    def allocated(self) -> Int:
        return (
            self.seq.capacity() * size_of[_dtype[Self.B.encoding]]()
            + self.qual.capacity()
            + self.ids.capacity()
            + 8 * (self.ends.capacity() + self.id_ends.capacity())
        )

    def required(self, rows: Int, bases: Int, names: Int) raises -> Int:
        var size = _bytes[.int64](rows)
        comptime if Self.B.has_ids:
            size = _sum(_sum(size, size), names)
        comptime if Self.B.has_qual:
            size = _sum(size, bases)
        comptime if Self.B.has_seq:
            size = _sum(
                size,
                _bytes[_dtype[Self.B.encoding]](
                    _elements[Self.B.encoding](bases)
                ),
            )
        return size

    @inline(.always)
    def reserve(
        mut self, ctx: DeviceContext, limit: Int, bases: Int, names: Int
    ) raises -> Bool:
        var rows = _sum(self.rows, 1)
        # The pinned budget can only increase. Recheck it only on growth.
        if (
            rows <= self.ends.capacity()
            and (
                not Self.B.has_ids
                or (
                    rows <= self.id_ends.capacity()
                    and names <= self.ids.capacity()
                )
            )
            and (not Self.B.has_qual or bases <= self.qual.capacity())
            and (
                not Self.B.has_seq
                or (_elements[Self.B.encoding](bases) <= self.seq.capacity())
            )
        ):
            return True
        return self._grow_columns(ctx, limit, rows, bases, names)

    @inline(.never)
    def _grow_columns(
        mut self,
        ctx: DeviceContext,
        limit: Int,
        rows: Int,
        bases: Int,
        names: Int,
    ) raises -> Bool:
        var needed = self.required(rows, bases, names)
        if needed > limit:
            return False
        # An empty slot has no live data. Discard its old shape if it cannot
        # accommodate the new row. The first allocation then fits exactly.
        if self.rows == 0:
            self.seq.storage = None
            self.qual.storage = None
            self.ids.storage = None
            self.ends.storage = None
            self.id_ends.storage = None
        var free = limit - self.allocated()
        if not self.ends.reserve(ctx, rows, self.rows, free):
            return False
        comptime if Self.B.has_ids:
            if not self.id_ends.reserve(ctx, rows, self.rows, free):
                return False
            if not self.ids.reserve(ctx, names, self.names, free):
                return False
        comptime if Self.B.has_qual:
            if not self.qual.reserve(ctx, bases, self.bases, free):
                return False
        comptime if Self.B.has_seq:
            comptime e = Self.B.encoding
            # Preserve only completed blocks across allocation. Their words
            # are already packed. The remaining bases are still in scratch.
            var live = self.bases
            comptime if e != Encoding.raw:
                live = _elements[e](self.bases - self.bases % _PACK_BLOCK)
            if not self.seq.reserve(ctx, _elements[e](bases), live, free):
                return False
        return True

    @inline(.always)
    def insert(mut self, row: FastqView, mut scratch: List[Byte]):
        var end = self.bases + len(row)
        comptime if Self.B.has_ids:
            var name = row._id_bytes()
            if len(name):
                self.ids.storage.value().as_span()[
                    self.names : self.names + len(name)
                ].copy_from(name)
            self.names += len(name)
            self.id_ends.storage.value().as_span()[self.rows] = Int64(
                self.names
            )
        comptime if Self.B.has_qual:
            if len(row):
                self.qual.storage.value().as_span()[self.bases : end].copy_from(
                    row._quality_bytes()
                )
        comptime if Self.B.has_seq:
            comptime if Self.B.encoding == Encoding.raw:
                if len(row):
                    rebind[HostBuffer[.uint8]](
                        self.seq.storage.value()
                    ).as_span()[self.bases : end].copy_from(
                        row._sequence_bytes()
                    )
            else:
                var src = row._sequence_bytes()
                if len(src) < _PACK_BLOCK - len(scratch):
                    scratch.extend(src)
                else:
                    self._flush_blocks(src, scratch)
        self.ends.storage.value().as_span()[self.rows] = Int64(end)
        self.rows += 1
        self.bases = end

    @inline(.never)
    def _flush_blocks(mut self, src: Span[Byte, _], mut scratch: List[Byte]):
        comptime assert _PACK_BLOCK > 0 and _PACK_BLOCK % 32 == 0
        comptime e = Self.B.encoding
        var words = rebind[HostBuffer[.uint32]](self.seq.storage.value())
        var start = self.bases - len(scratch)
        var pos = 0
        if len(scratch):
            pos = _PACK_BLOCK - len(scratch)
            scratch.extend(src[:pos])
            _pack[e](scratch[:], words.as_span()[_elements[e](start) :])
            scratch.clear()
            start += _PACK_BLOCK
        while len(src) - pos >= _PACK_BLOCK:
            _pack[e](
                src[pos : pos + _PACK_BLOCK],
                words.as_span()[_elements[e](start) :],
            )
            start += _PACK_BLOCK
            pos += _PACK_BLOCK
        scratch.extend(src[pos:])

    def pack(mut self, scratch: List[Byte]):
        comptime if Self.B.encoding != Encoding.raw:
            if len(scratch):
                comptime e = Self.B.encoding
                var words = rebind[HostBuffer[.uint32]](
                    self.seq.storage.value()
                )
                var first = _elements[e](self.bases - len(scratch))
                _pack[e](scratch[:], words.as_span()[first:])

    def upload(
        mut self, ctx: DeviceContext, dst: _Buffers[Self.B.encoding]
    ) raises:
        # Keep the source alive through every enqueued copy, even if a later
        # submission fails before an event can be recorded.
        var stream = ctx.stream()
        try:
            self.ends.upload(ctx, dst.ends.value(), self.rows)
            comptime if Self.B.has_ids:
                self.ids.upload(ctx, dst.ids.value(), self.names)
                self.id_ends.upload(ctx, dst.id_ends.value(), self.rows)
            comptime if Self.B.has_seq:
                self.seq.upload(
                    ctx,
                    dst.sequence.value(),
                    _elements[Self.B.encoding](self.bases),
                )
            comptime if Self.B.has_qual:
                self.qual.upload(ctx, dst.quality.value(), self.bases)
            stream.record_event(self.event)
            self.inflight = True
        except err:
            stream.synchronize()
            raise err^

    def prepare(
        self,
        ctx: DeviceContext,
        mut dst: _Buffers[Self.B.encoding],
        budget: Int,
    ) raises:
        # Count only replacement allocations. Existing buffers remain live in
        # the caller until all replacement handles are ready.
        var left = budget
        var seq_n = _elements[Self.B.encoding](self.bases)
        var extra = max(
            0, budget - self.required(self.rows, self.bases, self.names)
        )
        _ensure(ctx, dst.ends, self.rows, left, extra)
        comptime if Self.B.has_ids:
            _ensure(ctx, dst.id_ends, self.rows, left, extra)
            _ensure(ctx, dst.ids, self.names, left, extra)
        comptime if Self.B.has_seq:
            _ensure(ctx, dst.sequence, seq_n, left, extra)
        comptime if Self.B.has_qual:
            _ensure(ctx, dst.quality, self.bases, left, extra)


def _ensure[
    d: DType
](
    ctx: DeviceContext,
    mut dst: Optional[DeviceBuffer[d]],
    n: Int,
    mut left: Int,
    mut extra: Int,
) raises:
    var old = len(dst.value()) if dst else 0
    if dst and old >= n:
        return
    var cap = _grow(old, n)
    if cap - n > extra // size_of[d]():
        cap = n
    var size = _bytes[d](cap)
    if size > left:
        raise Error("Insufficient device memory for FASTQ column")
    dst = ctx.enqueue_create_buffer[d](cap)
    left -= size
    extra -= _bytes[d](cap - n)
