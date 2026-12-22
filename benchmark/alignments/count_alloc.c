// Linux with Mojo 1.3.0 only, see --emit llvm for the KGEN signature.
// Count references from the linked Mojo objects, excluding shared libraries.
#include <stdint.h>
#include <stdio.h>
#include <inttypes.h>

static uint64_t calls, bytes, frees;
extern void *__real_KGEN_CompilerRT_AlignedAlloc(uint64_t, uint64_t);
extern void __real_KGEN_CompilerRT_AlignedFree(void *);

void *__wrap_KGEN_CompilerRT_AlignedAlloc(uint64_t align, uint64_t size) {
    ++calls;
    bytes += size;
    return __real_KGEN_CompilerRT_AlignedAlloc(align, size);
}

void __wrap_KGEN_CompilerRT_AlignedFree(void *p) {
    ++frees;
    __real_KGEN_CompilerRT_AlignedFree(p);
}

__attribute__((destructor)) static void report(void) {
    fprintf(stderr, "%" PRIu64 " %" PRIu64 " %" PRIu64 "\n", calls, frees, bytes);
}
