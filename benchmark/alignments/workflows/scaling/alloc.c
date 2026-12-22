// Linux/glibc-only allocation probe. Count requested sizes at API entry.
// Thread-local counters avoid a shared hot cache line in malloc.
#include <errno.h>
#include <stdatomic.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
extern void *__libc_malloc(size_t);
extern void *__libc_calloc(size_t, size_t);
extern void *__libc_realloc(void *, size_t);
extern void *__libc_memalign(size_t, size_t);

typedef struct __attribute__((aligned(128))) {
  uint64_t count, bytes, blocks, block_bytes;
} Totals;
static Totals workers[256];
static _Atomic unsigned next;
static _Thread_local Totals *current;

static inline void add(size_t size) {
  if (!current) {
    unsigned i = atomic_fetch_add(&next, 1);
    if (i >= 256)
      abort();
    current = &workers[i];
  }
  current->count++;
  current->bytes += size;
  if (size >= 65536 && size <= 65664) {
    current->blocks++;
    current->block_bytes += size;
  }
}
void *malloc(size_t n) {
  add(n);
  return __libc_malloc(n);
}
void *calloc(size_t n, size_t size) {
  add(n * size);
  return __libc_calloc(n, size);
}
void *realloc(void *ptr, size_t n) {
  add(n);
  return __libc_realloc(ptr, n);
}
void *aligned_alloc(size_t a, size_t n) {
  add(n);
  return __libc_memalign(a, n);
}
int posix_memalign(void **ptr, size_t a, size_t n) {
  if (a < sizeof(void *) || a & (a - 1))
    return EINVAL;
  add(n);
  void *p = __libc_memalign(a, n);
  if (!p)
    return ENOMEM;
  *ptr = p;
  return 0;
}
__attribute__((destructor)) static void report(void) {
  Totals all = {0};
  for (unsigned i = 0; i < next; ++i) {
    all.count += workers[i].count;
    all.bytes += workers[i].bytes;
    all.blocks += workers[i].blocks;
    all.block_bytes += workers[i].block_bytes;
  }
  fprintf(stderr, "alloc %lu %lu %lu %lu\n", all.count, all.bytes, all.blocks,
          all.block_bytes);
}
