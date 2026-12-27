// CUDA consumer for the Mojo BGZF producer. No nvCOMP or compressed snapshot.
#include "fastq_device.cuh"
#ifdef SORT_BENCH
#include "coordinate_sort.cuh"
#endif

#ifdef PAIRED_BENCH
#include "paired_gzip.cuh"
static std::unique_ptr<PairWriter> pairs;
#else
static FILE* sink = nullptr;
static long emitted = 0;
#endif
static void write_bytes(const ByteT* data, size_t n) {
#ifdef PAIRED_BENCH
    pairs->write(data, n);
#else
    require(fwrite(data, 1, n, sink) == n, "FASTQ write failed");
    emitted += n;
#endif
}

__global__ void resume_records(State* state, U refs) {
    // Offset zero is the empty marker for sparse compaction.
    *state = {1, refs, 0, 0, 0, 0};
}

struct Pipeline {
    std::unique_ptr<Fastq> fastq;
    U capacity, max_size, slots;
    Stream stream;
    Buffer<ByteT,true> pinned[2];
    std::vector<ByteT> pageable;
    Buffer<ByteT> data[2];
    Buffer<U> anchors, sparse, starts, result;
    Buffer<State> state{1};
    Buffer<State,true> info{1};
    Buffer<U,true> staging;
    std::vector<U> output;
    size_t scratch = 0;
    std::unique_ptr<Buffer<ByteT>> temp;
    int mode = 0, pending = -1;
    U tail = 0, last_size = 0, refs = 0, carries = 0, retries = 0;
    bool need_header = true, verify_copy = false;

    Pipeline(U cap, size_t rows) : capacity(cap), max_size(2 * cap + 1),
        slots(max_size / 36 + 1), pinned{Buffer<ByteT,true>(cap), Buffer<ByteT,true>(cap)},
        pageable(cap), data{Buffer<ByteT>(max_size),Buffer<ByteT>(max_size)},
        anchors((max_size + TILE - 1) / TILE), sparse(slots), starts(slots),
        result(slots), staging(slots) {
        check(cub::DeviceSelect::If(nullptr, scratch, sparse.p, starts.p,
              &state.p->rows, int(slots), Present{}, stream.s));
        temp = std::make_unique<Buffer<ByteT>>(scratch);
        output.reserve(rows);
        check(cudaStreamSynchronize(stream.s));
    }
    ~Pipeline() { cudaStreamSynchronize(stream.s); }

    void begin(int m) {
        verify_copy = m >= 7;
        mode = m % 7;
        pending = -1;
        carries = retries = tail = refs = last_size = 0;
        need_header = true;
        output.clear();
    }

    void retire() {
        if (pending < 0) return;
        auto s = stream.s;
        check(cudaStreamSynchronize(s));
#ifdef SORT_BENCH
        int completed = pending;
#endif
        pending = -1;
        if (mode < 4) return;
        State st = *info.p;
        if (need_header && st.error == 1) {
            // A partial header will be retried from byte zero. A malformed
            // header must fail at the carry bound or at EOF.
            tail = last_size;
        } else {
            require(!st.error, "Invalid BAM layout or unsupported CIGAR");
            need_header = false;
            refs = st.refs;
            tail = st.tail;
            retries += st.fallback;
            require(st.rows >= 0 && U(st.rows) <= slots, "Invalid row count");
#ifdef SORT_BENCH
            if (sorter && st.rows) {
                sorter->append(data[completed].p, starts.p, st, last_size, s);
            } else
#endif
            if (fastq && *fastq->bytes.p) {
                size_t bytes = *fastq->bytes.p;
                check(cudaMemcpyAsync(fastq->host.p, fastq->device.p, bytes, cudaMemcpyDeviceToHost, s));
                check(cudaStreamSynchronize(s));
                write_bytes(fastq->host.p, bytes);
            } else if (!fastq && st.rows) {
                check(cudaMemcpyAsync(staging.p, result.p, st.rows * sizeof(U),
                                      cudaMemcpyDeviceToHost, s));
                check(cudaStreamSynchronize(s));
                output.insert(output.end(), staging.p, staging.p + st.rows);
            }
        }
        require(tail <= capacity, "Header or record exceeds carry capacity");
        carries += tail != 0;
    }

    void submit(int i, U n) {
        if (mode < 2) return;
        retire();
        auto s = stream.s;
        ByteT* dst = data[i].p;
        U prefix = need_header ? 0 : 1;
        if (tail)
            check(cudaMemcpyAsync(dst + prefix, data[1-i].p + last_size - tail, tail,
                                  cudaMemcpyDeviceToDevice, s));
        check(cudaMemcpyAsync(dst + prefix + tail, pinned[i].p, n, cudaMemcpyHostToDevice, s));
        pending = i;
        if (verify_copy && mode < 4) {
            check(cudaStreamSynchronize(s));
            check(cudaMemcpy(pageable.data(), dst, n, cudaMemcpyDeviceToHost));
            require(!memcmp(pageable.data(), pinned[i].p, n), "H2D verification failed");
        }
        if (mode == 2) retire();
        if (mode < 4) return;
        U size = last_size = prefix + tail + n;
        U tiles = (size + TILE - 1) / TILE;
        U count = size / 36 + 1;
        check(cudaMemsetAsync(sparse.p, 0, count * sizeof(U), s));
        if (need_header) {
            check(cudaMemsetAsync(state.p, 0, sizeof(State), s));
            header<<<1,1,0,s>>>(dst, size, state.p);
        } else resume_records<<<1,1,0,s>>>(state.p, refs);
        find_anchors<<<tiles,512,0,s>>>(dst, size, state.p, anchors.p);
        walk<<<(tiles+127)/128,128,0,s>>>(dst, size, state.p, anchors.p, tiles, sparse.p, true);
        repair<<<1,512,0,s>>>(dst, size, state.p, sparse.p, count, true);
        check(cudaGetLastError());
        check(cub::DeviceSelect::If(temp->p, scratch, sparse.p, starts.p,
                                   &state.p->rows, int(count), Present{}, s));
        // Launch the upper bound to avoid waiting on the row count here.
        U grid = (count + 255) / 256;
        if (fastq) fastq->enqueue(dst, starts.p, state.p, count, s);
        if (mode == 4) evaluate<0><<<grid,256,0,s>>>(dst, starts.p, state.p, result.p);
        if (mode == 5) evaluate<1><<<grid,256,0,s>>>(dst, starts.p, state.p, result.p);
        if (mode == 6) evaluate<2><<<grid,256,0,s>>>(dst, starts.p, state.p, result.p);
        check(cudaGetLastError());
        check(cudaMemcpyAsync(info.p, state.p, sizeof(State), cudaMemcpyDeviceToHost, s));
    }
};

// One benchmark instance per process. Never propagate a C++ exception through Mojo.
static std::unique_ptr<Pipeline> pipeline;
template<class F> long guarded(F f) {
    try { f(); return 0; }
    catch (const std::exception& e) { fprintf(stderr, "%s\n", e.what()); return -1; }
}
extern "C" long allocate_windows(long capacity, long bytes) {
    return guarded([&] {
        require(bytes > 0 && bytes % 12 == 0, "Invalid CPU reference");
        pipeline = std::make_unique<Pipeline>(capacity, bytes / 12);
    });
}
extern "C" void release_windows() { pipeline.reset(); }
extern "C" void begin_windows(long mode) { pipeline->begin(mode); }
extern "C" ByteT* target(long i) {
    return pipeline->mode ? pipeline->pinned[i].p : pipeline->pageable.data();
}
extern "C" long submit_window(long i, long n) {
    return guarded([&] { pipeline->submit(i, n); });
}
extern "C" long drain_windows() {
    return guarded([] {
        pipeline->retire();
        if (pipeline->mode >= 4)
            require(!pipeline->need_header && !pipeline->tail, "Truncated BAM stream");
    });
}
extern "C" long carry_count() { return pipeline->carries; }
extern "C" long fallback_count() { return pipeline->retries; }
extern "C" long verify_windows(const ByteT* reference, long bytes) {
    auto& p = *pipeline;
    if (p.mode < 4) return 0;
    size_t length = p.output.size() * sizeof(U);
    if (length * 3 != size_t(bytes) ||
        memcmp(reference + (p.mode-4) * length, p.output.data(), length)) return -1;
    return p.output.size();
}

extern "C" long allocate_fastq(long capacity) {
    return guarded([&] {
        pipeline = std::make_unique<Pipeline>(capacity, 0);
        auto& p = *pipeline;
        p.fastq = std::make_unique<Fastq>(p.slots, p.max_size, p.stream.s);
    });
}
extern "C" long open_fastq(const char* path, long len, long gpu) {
    return guarded([&] {
        if (gpu) { pipeline->begin(0); pipeline->mode = 7; }
#ifdef PAIRED_BENCH
        pairs = std::make_unique<PairWriter>();
        pairs->open(std::string(path, len));
#else
        emitted = 0;
        sink = fopen(std::string(path, len).c_str(), "wb");
        require(sink, "Cannot open FASTQ output");
#endif
    });
}
extern "C" long write_fastq(const ByteT* src, long n) {
    return guarded([&] { write_bytes(src, n); });
}
extern "C" long close_fastq() {
#ifdef PAIRED_BENCH
    if (!pairs) return -1;
    auto writer = std::move(pairs);
    if (guarded([&] { writer->finish(); })) return -1;
    return writer->bytes;
#else
    if (!sink) return -1;
    auto* out = sink;
    sink = nullptr;
    return fclose(out) == 0 ? emitted : -1;
#endif
}

#ifdef SORT_BENCH
extern "C" long begin_sort(long cap) {
    return guarded([&] {
        pipeline = std::make_unique<Pipeline>(cap, 0);
        pipeline->mode = 8;
        sorter = std::make_unique<CoordinateSort>();
    });
}
extern "C" long finish_sort() {
    return guarded([] { sorter->finish(pipeline->stream.s); });
}
extern "C" ByteT* sort_data() { return sorter->host.data(); }
extern "C" U* sort_order() { return sorter->order.data(); }
extern "C" long sort_time_ns() { return sorter->sort_ns; }
extern "C" long sort_bytes() { return sorter->bytes; }
extern "C" long sort_rows() { return sorter->rows; }
extern "C" void close_sort() { pipeline.reset(); sorter.reset(); }
#endif
