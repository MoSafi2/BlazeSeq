// Diagnostic build only. One ordered caller. Workers update totals under
// the pool lock or with relaxed atomics for independent pool lifetimes.
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <time.h>

typedef int64_t i64;
static _Atomic i64 sums[32], calls[32], depth[130];
i64 probe_time(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec * 1000000000LL + t.tv_nsec;
}
void probe_add(i64 id, i64 value) {
  atomic_fetch_add_explicit(&sums[id], value, memory_order_relaxed);
  atomic_fetch_add_explicit(&calls[id], 1, memory_order_relaxed);
}
void probe_depth(i64 queued, i64 pending) {
  atomic_fetch_add_explicit(&depth[queued], 1, memory_order_relaxed);
  probe_add(9, pending);
}
__attribute__((destructor)) static void report(void) {
  const char *names[] = {"inflate_ns",
                         "worker_sleep_ns",
                         "caller_wait_ns",
                         "assist_ns",
                         "admit_ns",
                         "framing_ns",
                         "compressed_bytes",
                         "inflated_bytes",
                         "copy_bytes",
                         "pending_head",
                         "split_bytes",
                         "consumer_ns",
                         "sample_view_ns",
                         "sample_handler_ns",
                         NULL,
                         "retire_ns",
                         "batch_rows",
                         "inflight",
                         "copy_ns",
                         NULL,
                         "emit_ns"};
  for (unsigned i = 0; i < sizeof(names) / sizeof(*names); i++)
    if (names[i])
      fprintf(stderr, "%s %ld %ld\n", names[i], (long)sums[i], (long)calls[i]);
  for (int i = 0; i < 130; i++)
    if (depth[i])
      fprintf(stderr, "queue_%d %ld 1\n", i, (long)depth[i]);
}
