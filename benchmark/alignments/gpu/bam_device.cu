// Device-only framing, layout decoding and per-row computation after BGZF.
#include "bgzf_device.cuh"
#include "bam_kernels.cuh"

std::vector<ByteT> load(const char* path) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    require(in && in.tellg() > 0, "Empty or inaccessible input");
    std::vector<ByteT> data(static_cast<size_t>(in.tellg()));
    require(bool(in.seekg(0).read(reinterpret_cast<char*>(data.data()), data.size())), "Short read");
    return data;
}

double elapsed(Clock::time_point start, Clock::time_point end) {
    return std::chrono::duration<double, std::milli>(end - start).count();
}

int main(int argc, char** argv) try {
    require(argc == 4, "Usage: bam_device input.bam trials reference.bin");
    int trials = std::stoi(argv[2]);
    require(trials > 0, "Invalid trials");
    const auto expected = load(argv[3]);
    auto init_start = Clock::now();
    const auto file = load(argv[1]);
    const auto cpu = preflight(file);
    auto verified = Clock::now();
    require(cpu.size() <= 0x7fffffffu, "Experiment limited to 2 GiB decoded");
    U size = cpu.size(), tiles = (size + TILE - 1) / TILE, slots = size / 36 + 1;
    init_crc();
    Buffer<ByteT> data(size);
    Buffer<U> anchors(tiles), sparse(slots), starts(slots), results(slots);
    Buffer<U,true> host(slots);
    Buffer<State> state(1);
    Buffer<State,true> info(1);
    Stream parse;
    auto s = parse.s;
    size_t scratch = 0;
    check(cub::DeviceSelect::If(nullptr, scratch, sparse.p, starts.p, &state.p->rows,
                                 int(slots), Present{}, s));
    Buffer<ByteT> temp(scratch);
    Slot a(1024), b(1024);
    a.contiguous = b.contiguous = data.p;
    Slot* streams[] = {&a, &b};
    Direct direct(WINDOW);
    std::vector<ByteT> unused;
    check(cudaDeviceSynchronize());
    auto ready = Clock::now();
    puts("task,trial,rows,batches,fallback,wall_ms,decode_ms,frame_ms,compute_return_ms");
    for (int trial = 0; trial <= trials; trial++) for (int order = 0; order < 3; order++) {
        int task = (order + trial) % 3;
        double times[6] = {};
        size_t pos = 0, out = 0, index = 0;
        auto begin = Clock::now();
        Source source(file, unused, argv[1]);
        while (pos < file.size() || direct.remaining) {
            auto& slot = *streams[index++ % 2];
            slot.retire(cpu, false, times);
            slot.send_direct(source, pos, out, false, direct, WINDOW);
            out += slot.bytes;
        }
        for (auto slot : streams) slot->retire(cpu, false, times);
        require(out == size && source.input.peek() == EOF, "Bad decoded length or file changed");
        auto decoded = Clock::now();
        check(cudaMemsetAsync(state.p, 0, sizeof(State), s));
        check(cudaMemsetAsync(sparse.p, 0, slots * sizeof(U), s));
        header<<<1,1,0,s>>>(data.p, size, state.p);
        find_anchors<<<tiles,512,0,s>>>(data.p, size, state.p, anchors.p);
        walk<<<(tiles+127)/128,128,0,s>>>(data.p, size, state.p, anchors.p, tiles, sparse.p);
        repair<<<1,512,0,s>>>(data.p, size, state.p, sparse.p, slots);
        check(cudaGetLastError());
        check(cub::DeviceSelect::If(temp.p, scratch, sparse.p, starts.p, &state.p->rows,
                                    int(slots), Present{}, s));
        check(cudaMemcpyAsync(info.p, state.p, sizeof(State), cudaMemcpyDeviceToHost, s));
        check(cudaStreamSynchronize(s));
        require(!info.p->error && info.p->rows > 0, "Invalid or empty BAM structure");
        U rows = info.p->rows;
        auto framed = Clock::now();
        U grid = (rows + 255) / 256;
        if (task == 0) evaluate<0><<<grid,256,0,s>>>(data.p, starts.p, state.p, results.p);
        if (task == 1) evaluate<1><<<grid,256,0,s>>>(data.p, starts.p, state.p, results.p);
        if (task == 2) evaluate<2><<<grid,256,0,s>>>(data.p, starts.p, state.p, results.p);
        check(cudaGetLastError());
        check(cudaMemcpyAsync(info.p, state.p, sizeof(State), cudaMemcpyDeviceToHost, s));
        size_t bytes = rows * sizeof(U);
        check(cudaMemcpyAsync(host.p, results.p, bytes, cudaMemcpyDeviceToHost, s));
        check(cudaStreamSynchronize(s));
        auto end = Clock::now();
        require(!info.p->error, "Unsupported or invalid CIGAR");
        require(expected.size() == 3 * bytes &&
                !memcmp(host.p, expected.data() + task * bytes, bytes), "CPU/GPU row mismatch");
        if (!trial && !order)
            fprintf(stderr, "snapshot_preflight_ms,device_setup_ms,first_filter_ms,total_ms\n"
                    "%.6f,%.6f,%.6f,%.6f\n", elapsed(init_start, verified),
                    elapsed(verified, ready), elapsed(begin, end), elapsed(init_start, end));
        if (trial) printf("%d,%d,%u,%zu,%u,%.6f,%.6f,%.6f,%.6f\n", task, trial, rows,
                          index, info.p->fallback, elapsed(begin,end), elapsed(begin,decoded),
                          elapsed(decoded,framed), elapsed(framed,end));
    }
} catch (const std::exception& e) {
    fprintf(stderr, "%s\n", e.what());
    return 1;
}
