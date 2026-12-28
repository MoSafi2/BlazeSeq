"""Standalone minimizer rules and streaming CPU implementation."""

comptime K = 15
comptime W = 10
comptime WIDTH = K + W - 1


def mix(x: UInt64) -> UInt64:
    """SplitMix64 finalizer, with wrapping unsigned multiplies."""
    var z = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ^ (z >> 27)) * 0x94D049BB133111EB
    return z ^ (z >> 31)


def base(c: Byte) -> UInt64:
    # Input has already been checked for uppercase ACGTN.
    var b = (c >> 1) & 3
    return UInt64(b ^ (b >> 1))


struct Sketch(Movable):
    """Concatenated sketches, delimited by exclusive end offsets."""

    var hashes: List[UInt64]
    var positions: List[UInt32]
    var ends: List[Int]

    def __init__(out self):
        self.hashes = []
        self.positions = []
        self.ends = []

    def clear(mut self):
        self.hashes.clear()
        self.positions.clear()
        self.ends.clear()

    def append(mut self, h: UInt64, pos: Int):
        self.hashes.append(h)
        self.positions.append(UInt32(pos))

    def extract(mut self, seq: Span[Byte, _]):
        """Rolling canonical codes and a circular monotone deque."""
        comptime assert 0 < K <= 31 and W > 0
        var f: UInt64 = 0
        var r: UInt64 = 0
        var valid = 0
        var head = 0
        var size = 0
        var hashes = Array[UInt64, W](fill=0)
        var positions = Array[Int, W](fill=0)
        var last = -1
        for i in range(len(seq)):
            if seq[i] == 78:
                valid = 0
                size = 0
                continue
            var b = base(seq[i])
            f = ((f << 2) | b) & ((1 << (2 * K)) - 1)
            r = (r >> 2) | ((3 - b) << (2 * K - 2))
            valid += 1
            if valid < K:
                continue
            var pos = i + 1 - K
            var h = mix(min(f, r))
            if size and positions[head] <= pos - W:
                head = (head + 1) % W
                size -= 1
            while size and hashes[(head + size - 1) % W] >= h:
                size -= 1
            var tail = (head + size) % W
            hashes[tail] = h
            positions[tail] = pos
            size += 1
            if valid >= WIDTH and positions[head] != last:
                last = positions[head]
                self.append(hashes[head], last)
        self.ends.append(len(self.hashes))
