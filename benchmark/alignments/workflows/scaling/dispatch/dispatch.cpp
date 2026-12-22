// Benchmark only. One producer, N workers, one ordered retiree. Slots remain
// charged from reservation until release. Work groups may wrap the slot ring.
#include <cassert>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <mutex>
#include <vector>
using I = intptr_t;
struct Job {
  I start, size;
};
struct Queue {
  std::mutex mu;
  std::condition_variable space, done, work;
  const I cap;
  std::vector<Job> jobs;
  std::vector<unsigned char> ready;
  I head = 0, next = 0, pending = 0, used = 0, submitted = 0, retired = 0,
    groups = 0;
  I sleeps = 0, empty = 0, headwait = 0, need = 0;
  bool closed = false, waiting = false;
  Queue(I n) : cap(n), jobs(n), ready(n) {}
};
extern "C" Queue *queue_new(I n) { return new Queue(n); }
// B can retire a member instead of blocking for space. P waits for the caller.
extern "C" I claim(Queue *q, I n, I can_block) {
  std::unique_lock lock(q->mu);
  if (q->used + n > q->cap && !can_block)
    return 0;
  q->need = n;
  q->space.wait(lock, [&] { return q->used + n <= q->cap; });
  q->need = 0;
  q->used += n;
  return 1;
}
extern "C" void publish(Queue *q, I reserved, I n, I eof) {
  std::lock_guard lock(q->mu);
  q->used -= reserved - n;
  if (n) {
    q->jobs[(q->head + q->pending++) % q->cap] = {q->next, n};
    q->next = (q->next + n) % q->cap;
    q->submitted += n;
    ++q->groups;
    q->work.notify_one();
  }
  if (eof) {
    q->closed = true;
    q->work.notify_all();
    q->done.notify_one();
  }
}
extern "C" I get_job(Queue *q, I *start) {
  std::unique_lock lock(q->mu);
  while (!q->pending && !q->closed) {
    ++q->sleeps;
    q->work.wait(lock);
    if (!q->closed && !q->pending)
      ++q->empty;
  }
  if (!q->pending)
    return 0;
  auto j = q->jobs[q->head];
  q->head = (q->head + 1) % q->cap;
  --q->pending;
  *start = j.start;
  return j.size;
}
extern "C" void complete(Queue *q, I i) {
  std::lock_guard lock(q->mu);
  assert(!q->ready[i]);
  q->ready[i] = 1;
  if (q->waiting && q->retired % q->cap == i)
    q->done.notify_one();
}
extern "C" I ordered(Queue *q) {
  std::unique_lock lock(q->mu);
  I i = q->retired % q->cap;
  while (!q->ready[i]) {
    if (q->closed && q->retired == q->submitted)
      return -1;
    q->waiting = true;
    ++q->headwait;
    q->done.wait(lock);
    q->waiting = false;
  }
  return i;
}
extern "C" void release_slot(Queue *q, I i) {
  std::lock_guard lock(q->mu);
  assert(q->retired % q->cap == i && q->ready[i]);
  q->ready[i] = 0;
  ++q->retired;
  --q->used;
  if (q->need && q->used + q->need <= q->cap)
    q->space.notify_one();
}
extern "C" void queue_delete(Queue *q) {
  assert(!q->used && !q->pending && q->retired == q->submitted && q->closed);
  fprintf(stderr, "queue %ld %ld %ld %ld %ld\n", q->submitted, q->groups,
          q->sleeps, q->empty, q->headwait);
  delete q;
}
extern "C" void complete_batch(Queue *q, I start, I n) {
  std::lock_guard lock(q->mu);
  for (I j = 0; j < n; ++j) {
    I i = (start + j) % q->cap;
    assert(!q->ready[i]);
    q->ready[i] = 1;
  }
  if (q->waiting && q->ready[q->retired % q->cap])
    q->done.notify_one();
}
