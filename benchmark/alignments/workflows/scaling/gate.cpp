// Fixed-capacity ownership exchange for the out-of-tree probes.
// A slot belongs to exactly one participant between pop and push.
#include <condition_variable>
#include <cstdint>
#include <mutex>
struct Gate {
  std::mutex lock;
  std::condition_variable cv[2];
  struct Ring {
    int ids[16], head = 0, size = 0;
    void push(int i) { ids[(head + size++) % 16] = i; }
    int pop() {
      int i = ids[head];
      head = (head + 1) % 16;
      --size;
      return i;
    }
  } ring[2];
  bool done = false;
  Gate() {
    for (int i = 0; i < 16; ++i)
      ring[0].push(i);
  }
};
extern "C" Gate *gate_new() { return new Gate; }
extern "C" intptr_t gate_pop(Gate *g, intptr_t lane) {
  std::unique_lock<std::mutex> hold(g->lock);
  auto &r = g->ring[lane];
  g->cv[lane].wait(hold, [&] { return g->done || r.size; });
  if (g->done && (!lane || !r.size))
    return -1;
  return r.pop();
}
extern "C" void gate_push(Gate *g, intptr_t lane, intptr_t i) {
  std::unique_lock<std::mutex> hold(g->lock);
  g->ring[lane].push(i);
  hold.unlock();
  g->cv[lane].notify_one();
}
extern "C" void gate_end(Gate *g) {
  std::lock_guard<std::mutex> hold(g->lock);
  g->done = true;
  for (auto &c : g->cv)
    c.notify_all();
}
extern "C" void gate_delete(Gate *g) { delete g; }
