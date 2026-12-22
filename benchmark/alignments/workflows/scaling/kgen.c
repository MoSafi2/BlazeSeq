// The Mojo driver uses KGEN directly. Keep these logical requests separate
// from libc activity, which can include allocator and runtime internals.
#define _GNU_SOURCE
#include <dlfcn.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
static void *(*real_alloc)(size_t, size_t);
static pthread_once_t once = PTHREAD_ONCE_INIT;
static _Atomic uint64_t count, bytes, blocks, block_bytes;
static void resolve(void) {
  real_alloc = dlsym(RTLD_NEXT, "KGEN_CompilerRT_AlignedAlloc");
  if (!real_alloc)
    abort();
}
void *KGEN_CompilerRT_AlignedAlloc(size_t alignment, size_t n) {
  pthread_once(&once, resolve);
  count++;
  bytes += n;
  if (n >= 65536 && n <= 65664) {
    blocks++;
    block_bytes += n;
  }
  return real_alloc(alignment, n);
}
__attribute__((destructor)) static void report(void) {
  fprintf(stderr, "alloc %lu %lu %lu %lu\n", count, bytes, blocks, block_bytes);
}
