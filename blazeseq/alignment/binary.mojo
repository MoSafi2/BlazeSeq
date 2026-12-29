"""Little-endian integers used in BAM and its sidecars."""


@inline(.always)
def put[n: Int](mut data: List[Byte], value: Int):
    """Append the low n bytes of an integer in little-endian order."""
    comptime for i in range(n):
        data.append(Byte(value >> (8 * i)))


def size32(mut data: List[Byte], n: Int) raises:
    """Append a nonnegative length as four little-endian bytes. Reject values
    outside the signed 32-bit range.
    """
    if n < 0 or n > 2147483647:
        raise Error("Alignment length exceeds signed 32-bit range")
    put[4](data, n)
