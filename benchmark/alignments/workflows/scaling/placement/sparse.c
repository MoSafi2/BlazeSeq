#define _GNU_SOURCE
#include <sched.h>
// Same insertion points as cpu.c. Only sample CPU time around ~1/64 jobs.
// Worker condition waits and empty returns are counted without clock reads.
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>
typedef struct __attribute__((aligned(128))) {
  long tid, jobs, sampled, sample_cpu, waits, empty, start, end;
  uint32_t state;
  long cores[56];
} Stats;
static Stats rows[128];
static _Atomic unsigned count;
static _Thread_local Stats *me;
static long cpu(void) {
  struct timespec t;
  if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t))
    abort();
  return t.tv_sec * 1000000000L + t.tv_nsec;
}
static Stats *stats(void) {
  if (!me) {
    unsigned i = atomic_fetch_add(&count, 1);
    if (i >= 128)
      abort();
    me = rows + i;
    me->tid = syscall(SYS_gettid);
    me->state = (uint32_t)me->tid;
  }
  return me;
}
void job_start(void) {
  Stats *p = stats();
  p->state = p->state * 1664525u + 1013904223u;
  if (!(p->state >> 26))
    p->start = cpu();
}
void job_end(void) {
  if (!(me->state >> 26)) {
    me->sample_cpu += cpu() - me->start;
    me->sampled++;
  }
  me->jobs++;
  int core = sched_getcpu();
  if (core < 0 || core >= 56)
    abort();
  me->cores[core]++;
}
void no_work(void) { stats()->empty++; }
void worker_exit(void) { stats()->end = cpu(); }
int timed_wait(pthread_cond_t *cond, pthread_mutex_t *mutex) {
  stats()->waits++;
  return pthread_cond_wait(cond, mutex);
}
int timed_lock(pthread_mutex_t *mutex) { return pthread_mutex_lock(mutex); }
int timed_signal(pthread_cond_t *cond) { return pthread_cond_signal(cond); }
__attribute__((destructor)) static void report(void) {
  if (me)
    me->end = cpu();
  for (unsigned i = 0; i < count; i++) {
    Stats p = rows[i];
    for (int j = 0; j < 56; j++)
      if (p.cores[j])
        fprintf(stderr, "core %d %ld\n", j, p.cores[j]);
    fprintf(stderr, "sparse %ld %ld %ld %ld %ld %ld %ld\n",
            (long)(p.tid == getpid()), p.end, p.jobs, p.sampled, p.sample_cpu,
            p.waits, p.empty);
  }
}
