#include "bgzf_device.cuh"

int main(int argc, char** argv) try {
    bool compare = argc == 4 && !strcmp(argv[3], "--compare");
    require(argc == 3 || compare, "Usage: inflate path.bam trials [--compare]");
    int trials = std::stoi(argv[2]);
    require(trials > 0, "Invalid trials");
    std::ifstream in(argv[1], std::ios::binary | std::ios::ate);
    require(in && in.tellg() > 0, "Cannot read file");
    std::vector<ByteT> file(static_cast<size_t>(in.tellg()));
    require(bool(in.seekg(0).read(reinterpret_cast<char*>(file.data()), file.size())), "Short read");
    const auto reference = preflight(file);
    init_crc();
    std::vector<ByteT> cache(file.size());
    if (compare) printf("prep,batches,host_stage_ms,upload_ms,parse_reply_ms,");
    puts("input,blocks_per_batch,slots,output,trial,blocks,compressed_bytes,decoded_bytes,wall_ms,upload_setup_ms,inflate_ms,crc_pack_ms,return_ms");
    for (int batch : {64, 256, 1024}) {
        if (compare && batch != 1024) continue;
        Direct direct(compare ? 24u << 20 : 1);
        Slot a(batch), b(batch);
        Slot* slots[] = {&a, &b};
        for (int trial = 0; trial <= trials; trial++) {
            for (bool cached : {false,true})
            for (int depth : {1, 2}) for (bool download : {false, true})
            for (int order = 0; order < (compare ? 5 : 1); ++order) {
                int mode = compare ? (order + trial) % 5 : 0;
                U chunk = U(mode) * (8u << 20);
                direct.remaining = 0;
                double times[6] = {};
                double staging = 0;
                size_t batches = 0;
                size_t pos = 0, out = 0, count = 0, index = 0;
                auto start = Clock::now();
                Source source(file, cache, cached ? argv[1] : nullptr);
                while (pos < file.size() || direct.remaining) {
                    auto& slot = *slots[index++ % depth];
                    slot.retire(reference, !trial, times);
                    if (mode >= 1 && mode <= 3)
                        count += slot.send_direct(source, pos, out, download || !trial, direct, chunk);
                    else
                        count += slot.send(source, pos, out, download || !trial, mode == 4);
                    staging += slot.host_ms;
                    batches += slot.bytes != 0;
                    out += slot.bytes;
                }
                for (int j = 0; j < depth; j++) slots[j]->retire(reference, !trial, times);
                if (cached) require(source.input.peek() == EOF, "File grew");
                double ms = std::chrono::duration<double, std::milli>(Clock::now()-start).count();
                require(out == reference.size(), "Length mismatch");
                if (trial && compare)
                    printf("%s,%zu,%.6f,%.6f,%.6f,", mode == 0 ? "host" :
                           mode == 1 ? "gpu8" : mode == 2 ? "gpu16" : mode == 3 ? "gpu24" : "host8",
                           batches, staging, times[4], times[5]);
                if (trial) printf("%s,%d,%d,%s,%d,%zu,%zu,%zu,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                    cached ? "file" : "memory", batch, depth, download ? "host" : "device", trial, count, file.size(),
                    out, ms, times[0], times[1], times[2], times[3]);
            }
        }
    }
} catch (const std::exception& e) {
    fprintf(stderr, "%s\n", e.what());
    return 1;
}
