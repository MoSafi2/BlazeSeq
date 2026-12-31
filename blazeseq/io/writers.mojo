"""Checked byte output and scoped buffering for all record formats."""

from std.memory import ArcPointer
from std.pathlib import Path
from blazeseq.CONSTS import DEFAULT_CAPACITY


trait WriterBackend(Deinitable, Movable):
    """A synchronous destination. Never retain the input span."""

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        """Accept a positive prefix of nonempty input, or raise."""
        ...

    def flush(mut self) raises:
        """Make pending output available without ending the stream."""
        pass

    def close(mut self) raises:
        """Finish a healthy stream. Release resources separately on failure."""
        pass


def _complete(
    mut dst: Some[WriterBackend], data: Span[Byte, _], mut acknowledged: Int
) raises:
    var offset = 0
    while offset < len(data):
        var n = dst.write_once(data[offset:])
        if n <= 0 or n > len(data) - offset:
            raise Error("Invalid write_once count ", n)
        offset += n
        acknowledged += n


struct FileWriter(WriterBackend):
    """Own a file opened for output. Opening an existing path truncates it
    immediately, even before the first write.
    """

    var _file: Optional[FileHandle]

    def __init__(out self, path: String) raises:
        """Open a string path for output, truncating any existing contents. Use a
        borrowed file overload of `open_writer()` to control opening yourself.
        """
        self._file = open(path, "w")

    def __init__(out self, path: Path) raises:
        """Open a filesystem path for output. Existing contents are truncated on
        open.
        """
        self = Self(String(path))

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        """Attempt one file write and return the accepted byte count. Retry
        the remaining suffix after a short write.
        """
        if not self._file:
            raise Error("File already closed")
        return self._file.value().write_once(data)

    def close(mut self) raises:
        """Close the output file and propagate any failure."""
        if self._file:
            var file = self._file.take()
            file^.close()


@fieldwise_init
struct _BorrowedFile[o: MutOrigin](WriterBackend):
    var file: Pointer[FileHandle, Self.o]

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        return self.file[].write_once(data)


@fieldwise_init
struct _Memory[o: MutOrigin](WriterBackend):
    var data: Pointer[List[Byte], Self.o]

    def write_once(mut self, data: Span[Byte, _]) raises -> Int:
        self.data[].extend(data)
        return len(data)


struct _State[S: WriterBackend](Movable):
    var backend: Optional[Self.S]
    var pending: List[Byte]
    var limit: Int
    var acknowledged: Int
    var failure: Optional[Error]
    var active: Bool

    def __init__(out self, var backend: Self.S, capacity: Int):
        self.backend = backend^
        self.pending = List[Byte](capacity=capacity)
        self.limit = capacity
        self.acknowledged = 0
        self.failure = None
        self.active = False

    def check(self) raises:
        if self.failure:
            raise self.failure.value().copy()
        if not self.active:
            raise Error("Writer scope is closed")

    def drain(mut self) raises:
        _complete(self.backend.value(), self.pending[:], self.acknowledged)
        self.pending.clear()

    def accept(mut self, data: Span[Byte, _]) raises:
        self.check()
        try:
            if len(data) > self.limit - len(self.pending):
                self.drain()
            if len(data) > self.limit:
                _complete(self.backend.value(), data, self.acknowledged)
            else:
                self.pending.extend(data)
        except err:
            self.failure = err^
            raise self.failure.value().copy()

    def flush(mut self) raises:
        self.check()
        try:
            self.drain()
            self.backend.value().flush()
        except err:
            self.failure = err^
            raise self.failure.value().copy()

    def finish(mut self) raises:
        self.active = False
        # Drop even a failed backend on exit. Never replay a partial write.
        var dst = self.backend.take()
        if self.failure:
            raise self.failure.value().copy()
        _complete(dst, self.pending[:], self.acknowledged)
        self.pending.clear()
        dst.close()


@fieldwise_init
struct _Formatter[S: WriterBackend, o: MutOrigin](Writer):
    """Bridge the nonraising std Writer protocol for a single checked call."""

    var state: Pointer[_State[Self.S], Self.o]

    def write_string(mut self, text: StringSpan):
        if not self.state[].failure:
            try:
                self.state[].accept(text.as_bytes())
            except err:
                # accept stored the first error. The enclosing write reports it.
                pass


struct WriterHandle[S: WriterBackend](Movable):
    """Checked output available inside a BufferedWriter scope.

    Obtain the handle through `with open_writer(destination) as writer`.
    A write may only fill the buffer. Check for success after scope exit,
    when the backend has accepted the final bytes. After the first output
    failure, writes and flushes raise that error without retrying.

    A successful flush drains current buffered data. Scope exit still needs to
    finish the backend and can fail.
    """

    var _state: ArcPointer[_State[Self.S]]

    def __init__(out self, var state: ArcPointer[_State[Self.S]]):
        """Share the writer state for scoped output. Obtain a handle by
        entering a BufferedWriter.
        """
        self._state = state^

    def write[*Ts: Writable](mut self, *items: *Ts) raises:
        """Serialize values exactly as supplied, without separators."""
        self._state[].check()
        var fmt = _Formatter(Pointer(to=self._state[]))
        comptime for i in range(items.__len__()):
            items[i].write_to(fmt)
            self._state[].check()

    def write_bytes(mut self, data: Span[Byte, _]) raises:
        """Write a borrowed span. The caller can reuse it on return."""
        self._state[].accept(data)

    def write_bytes(mut self, data: List[Byte]) raises:
        """Write a byte list without taking ownership."""
        self.write_bytes(data[:])

    def flush(mut self) raises:
        """Drain pending bytes and synchronize the backend, keeping it open."""
        self._state[].flush()

    def bytes_written(self) -> Int:
        """Count uncompressed source bytes acknowledged by the backend. Pending
        buffered bytes are excluded. This count can differ from the compressed
        file size.
        """
        return self._state[].acknowledged

    def capacity(self) -> Int:
        """Return the buffer size in bytes."""
        return self._state[].limit

    def available_space(self) -> Int:
        """Return the space left before the next drain."""
        return self.capacity() - len(self._state[].pending)


struct BufferedWriter[S: WriterBackend](Movable):
    """Single-use output scope for a custom backend.

    Use `with BufferedWriter(backend^) as writer`. Normal exit drains
    pending bytes and closes the backend. A body exception also triggers
    completion if the writer is healthy. It remains the primary error.
    An output failure stops all further attempts to send bytes.

    A write can succeed before reaching the backend. Flush when an
    intermediate result must reach it. Scope exit completes the stream.

    ```mojo
    from blazeseq import open_writer

    var output = List[UInt8]()
    with open_writer(output) as writer:
        writer.write("AC")
        writer.flush()
        writer.write("GT")
    print(len(output))  # 4
    ```
    """

    # A moved-out handle must observe closure without dereferencing a dead scope.
    var _state: ArcPointer[_State[Self.S]]

    def __init__(
        out self, var backend: Self.S, *, capacity: Int = DEFAULT_CAPACITY
    ) raises:
        """Transfer the backend to this single-use scope. Capacity counts buffered
        bytes. A successful write can remain pending until flush or scope exit.
        """
        if capacity <= 0:
            raise Error("Writer capacity must be positive")
        self._state = ArcPointer(_State(backend^, capacity))

    def __enter__(mut self) raises -> WriterHandle[Self.S]:
        """Return a handle for writing within this scope."""
        if self._state[].active or not self._state[].backend:
            raise Error("Writer scope already used")
        self._state[].active = True
        return WriterHandle(self._state.copy())

    def __exit__(mut self) raises:
        """Finish output on normal exit, reporting any deferred failure."""
        self._state[].finish()

    def __exit__[E: Movable](mut self, error: E) -> Bool:
        """Attempt to finish output while preserving the original exception."""
        try:
            self._state[].finish()
        except:
            # Preserve the exception already unwinding the body.
            pass
        return False
