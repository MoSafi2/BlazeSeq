// Linux-only. One cache-aligned counter set per participating thread.
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>

typedef struct __attribute__((aligned(128))) {
  long tid, jobs, job_cpu, waits, wait_cpu, empty, locks, lock_cpu, signals,
      signal_cpu, start, end;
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
  }
  return me;
}
void job_start(void) { stats()->start = cpu(); }
void job_end(void) {
  me->job_cpu += cpu() - me->start;
  me->jobs++;
}
void no_work(void) { stats()->empty++; }
void worker_exit(void) { stats()->end = cpu(); }
int timed_wait(pthread_cond_t *cond, pthread_mutex_t *mutex) {
  Stats *p = stats();
  long t = cpu();
  int ret = pthread_cond_wait(cond, mutex);
  p->wait_cpu += cpu() - t;
  p->waits++;
  return ret;
}
int timed_lock(pthread_mutex_t *mutex) {
  Stats *p = stats();
  long t = cpu();
  int ret = pthread_mutex_lock(mutex);
  p->lock_cpu += cpu() - t;
  p->locks++;
  return ret;
}
int timed_signal(pthread_cond_t *cond) {
  Stats *p = stats();
  long t = cpu();
  int ret = pthread_cond_signal(cond);
  p->signal_cpu += cpu() - t;
  p->signals++;
  return ret;
}
__attribute__((destructor)) static void report(void) {
  if (me)
    me->end = cpu();
  for (unsigned i = 0; i < count; i++) {
    Stats p = rows[i];
    fprintf(stderr, "pool %ld %ld %ld %ld %ld %ld %ld %ld %ld %ld %ld\n",
            (long)(p.tid == getpid()), p.end, p.jobs, p.job_cpu, p.waits,
            p.wait_cpu, p.empty, p.locks, p.lock_cpu, p.signals, p.signal_cpu);
  }
}
