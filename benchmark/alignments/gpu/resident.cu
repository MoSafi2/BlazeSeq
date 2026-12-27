// Single translation unit so the sort and encoder share device allocations.
#define SORT_BENCH
#include "hybrid.cu"
#include "deflate.cu"

__global__ void lengths(const ByteT* data, const U* order, U rows, U* positions) {
    U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < rows) positions[i] = 4 + le(data + order[i], 4);
}

// One warp per row. Records crossing a member or batch boundary remain intact
// in the logical output stream, which is sliced only after the gather.
__global__ void gather(const ByteT* data, const U* order, U rows,
                       const U* positions, ByteT* out) {
    U i = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    if (i >= rows) return;
    auto src = data + order[i];
    U n = 4 + le(src, 4);
    for (U j = threadIdx.x % 32; j < n; j += 32)
        out[positions[i]+j] = src[j];
}

struct Resident {
    Buffer<ByteT> sorted;
    Encoder encoder;
    U total, cursor = 0, pending = 0;
    Resident(U bytes, int algo, U slots)
        : sorted(bytes), encoder(slots, algo, true), total(bytes) {}

    void assemble(const ByteT* h, U size) {
        auto s = encoder.stream.s;
        U rows = sorter->rows;
        Buffer<U> positions(rows);
        size_t bytes = 0;
        check(cub::DeviceScan::ExclusiveSum(nullptr, bytes, positions.p, positions.p, rows, s));
        Buffer<ByteT> temp(bytes);
        check(cudaMemcpyAsync(sorted.p, h, size, cudaMemcpyHostToDevice, s));
        lengths<<<(rows+255)/256,256,0,s>>>(sorter->data.p, sorter->starts.p, rows, positions.p);
        check(cudaGetLastError());
        check(cub::DeviceScan::ExclusiveSum(temp.p, bytes, positions.p, positions.p, rows, s));
        gather<<<(rows+7)/8,256,0,s>>>(sorter->data.p, sorter->starts.p, rows,
                                      positions.p, sorted.p + size);
        check(cudaGetLastError());
        check(cudaStreamSynchronize(s));
    }
    void launch() {
        U bytes = std::min(total-cursor, encoder.slots*block);
        pending = (bytes+block-1)/block;
        if (bytes) encoder.compress(sorted.p+cursor, bytes);
        cursor += bytes;
    }
    // The following batch may reuse device scratch immediately. Keep its
    // lengths separate from the host offsets consumed by the Mojo writer.
    std::vector<U> offsets;
    long next() {
        if (!pending) return 0;
        U count = pending;
        encoder.finish(count);
        offsets.assign(encoder.index.p, encoder.index.p+count+1);
        launch();
        return count;
    }
};
static std::unique_ptr<Resident> run;
extern "C" long device_sort() {
    return guarded([] { sorter->finish(pipeline->stream.s, false); });
}
extern "C" long assemble(const ByteT* h, long size, long algo, long slots) {
    return guarded([&] {
        require(size > 0 && size <= 32<<20 && algo >= 1 && algo <= 2 &&
                slots >= 1 && slots <= 2048, "Invalid resident configuration");
        run = std::make_unique<Resident>(size+sorter->bytes, algo, slots);
        run->assemble(h, size);
        run->launch();
    });
}
extern "C" long next_batch() {
    long n = 0;
    if (guarded([&] { n = run->next(); })) return -1;
    return n;
}
extern "C" U* batch_offsets() { return run->offsets.data(); }
extern "C" ByteT* batch_data() { return run->encoder.result.p; }
extern "C" void close_resident() { run.reset(); close_sort(); }
