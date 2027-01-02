"""BlazeSeq next to other callers of the same C functions.

Mojo accepts one signature per C function in a program. These calls are
declared as the C headers and other Mojo packages do, so a declaration in
BlazeSeq that differs makes this file fail to build.
"""

from std.ffi import external_call
from std.testing import TestSuite, assert_equal
from blazeseq import BamReader, BytesIO
from test_boundaries import body, frame, header, member


def _rows(workers: Int) raises -> Int:
    var data = member(header())
    for _ in range(20):
        data.extend(member(frame(body())))
    var stream = BamReader(BytesIO(data^), workers=workers).batches()
    var seen = 0
    while case .some(var batch) = stream.next_batch():
        seen += len(batch)
    return seen


def test_workers_next_to_pthreads() raises:
    var attr = Array[UInt64, 16](fill=0)
    var mutex = Array[UInt64, 16](fill=0)
    var condition = Array[UInt64, 16](fill=0)
    var a = attr.unsafe_ptr()
    var m = mutex.unsafe_ptr()
    var c = condition.unsafe_ptr()
    assert_equal(external_call["pthread_mutexattr_init", Int32](a), 0)
    assert_equal(external_call["pthread_mutex_init", Int32](m, a), 0)
    assert_equal(external_call["pthread_mutexattr_destroy", Int32](a), 0)
    assert_equal(external_call["pthread_condattr_init", Int32](a), 0)
    assert_equal(external_call["pthread_cond_init", Int32](c, a), 0)
    assert_equal(external_call["pthread_condattr_destroy", Int32](a), 0)
    assert_equal(_rows(workers=4), 20)
    assert_equal(external_call["pthread_cond_destroy", Int32](c), 0)
    assert_equal(external_call["pthread_mutex_destroy", Int32](m), 0)


def test_buffer_next_to_memmove() raises:
    var source: Array[Byte, 3] = [1, 2, 3]
    var target = Array[Byte, 3](fill=0)
    _ = external_call["memmove", MutPointer[NoneType, MutUntrackedOrigin]](
        target.unsafe_ptr(), source.unsafe_ptr(), len(source)
    )
    assert_equal(target[2], 3)
    assert_equal(_rows(workers=1), 20)


def main() raises:
    TestSuite.discover_tests[__functions_in_module()]().run()
