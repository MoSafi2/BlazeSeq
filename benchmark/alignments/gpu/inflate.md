# GPU BGZF decompression

See the [direct upload comparison](direct.md) for GPU BGZF parsing and preparation.

On the RTX 4070 the fastest tested configuration used two streams with up to 1,024 nonempty BGZF blocks per batch. For the [million-record BAM](README.md#reproduce) this took **42.44 ms to device memory** or **52.05 ms back to the host** from cached storage. The existing BlazeSeq reader took **22.19 ms with 16 workers**. Keep the CPU reader as the default. GPU decoding merits another test with a downstream device consumer and a limited CPU budget.

## Measurements

Median milliseconds over five trials after warmup. Real input was 108,427,513 compressed bytes, 5,582 nonempty members and 363,323,065 decoded bytes. The synthetic input contained 611 nonempty members. All times stop before BAM parsing. [Raw CSVs](results/decode/) include 320 samples.

| Source | CPU 1 | CPU 4 | CPU 8 | CPU 16 | GPU device | GPU host |
|---|---:|---:|---:|---:|---:|---:|
| Real, cached file | 268.97 | 88.79 | 42.79 | 22.19 | 42.44 | 52.05 |
| Real, memory | 266.49 | 87.77 | 44.51 | 25.92 | 36.25 | 44.00 |
| Synthetic, cached file | 11.28 | 5.76 | 3.00 | 2.94 | 3.78 | 5.25 |
| Synthetic, memory | 11.99 | 5.67 | 2.99 | 2.62 | 3.42 | 4.88 |

The CPU columns end in host memory. Compare them with GPU host for the same destination. GPU device includes a small status return. It consumes no decoded data on the host. A downstream GPU pipeline would also need to account for transfer of CPU-decoded data.

| Real, cached file | 1 stream device | 2 streams device | 1 stream host | 2 streams host |
|---|---:|---:|---:|---:|
| 64 blocks | 187.98 | 110.97 | 203.08 | 117.17 |
| 256 blocks | 78.88 | 49.26 | 93.82 | 55.66 |
| 1,024 blocks | 60.38 | 42.44 | 73.55 | 52.05 |

At 1,024 blocks, one stream returning to host measured 4.92 ms upload and setup, 27.39 ms DEFLATE, 5.41 ms CRC and packing, and 13.86 ms return. CUDA event intervals exclude host reads, scanning and staging. Two-stream event intervals overlap and include contention. Use wall time for comparisons.

## Scope and correctness

- [GPU driver](inflate.cu) uses the NVIDIA nvCOMP batched raw DEFLATE API. CPU code scans canonical 18-byte BGZF headers, strips wrappers and copies payloads into aligned pinned storage. Each slot has a CUDA stream and its own scratch space. A GPU kernel builds pointer arrays. Another checks status, decoded length and CRC32, packing each block at its ordered byte offset. Stripes of up to 128 bytes use CRC combination by suffix length.
- Each batch produces a contiguous decoded span, valid until the slot is reused. The benchmark discards it after verification or timing. Warmups compare every byte to libdeflate at the expected stream offset, preserving bytes across member and batch boundaries. No BAM record framing, writer, or public reader integration is included.
- **Trusted benchmark files only.** nvCOMP warns that malformed DEFLATE can cause undefined behavior. Before timing, libdeflate decodes the complete input and validates exact payload consumption, length and CRC. Timed file runs reopen the file, read ahead in 4 MiB increments and compare every compressed byte to that snapshot before GPU submission. Memory runs reuse the snapshot. Empty members are checked in preflight and skipped thereafter. This accepts a canonical subset of BGZF.
- Timings exclude that initial CPU verification, GPU allocation and initialization. They measure repeated processing of known data. A first read would pay the CPU preflight cost. The harness retains two compressed copies and a decoded reference in RAM plus pinned buffers, so use manageable files. It is unsuitable as a streaming reader for arbitrary inputs.
- [CPU driver](inflate_cpu.mojo) drains the existing BgzfReader into a reusable 1 MiB host buffer, checking total length. It includes reader setup and skips MemoryReader input construction in memory timings. Both drivers reuse warm file cache.
- [Fixture tests](test_inflate.py) cover short and full-sized blocks, empty members, partial batches, corrupted headers, payloads, CRCs, lengths and truncation. Compute Sanitizer memcheck reported zero errors on the synthetic BAM.

## Run

Tested with the system CUDA 12.4 nvcc, GCC 13, Linux x86-64, Mojo 1.3, the NVIDIA wheel below, libdeflate and zlib development headers including crc32_combine_gen. The CUDA dependency stays outside the library and Pixi lockfile.

```bash
pixi run alignment-data --records 100000 --rich
uv pip install --target .pixi/alignment-gpu/nv --no-deps nvidia-libnvcomp-cu12==6.1.0.15
NVCC=/usr/bin/nvcc pixi run bash benchmark/alignments/gpu/run_inflate.sh
# Include a trusted real BAM as the optional first argument
NVCC=/usr/bin/nvcc pixi run bash benchmark/alignments/gpu/run_inflate.sh short.bam
python benchmark/alignments/gpu/report_inflate.py
```

The runner builds both binaries, tests edge cases and writes measurements to .pixi/alignment-gpu/decode-run. Set OUT for a separate results directory, TRIALS for repeats, ARCH for the CUDA target (default sm_89), CXX for the host compiler or NVCOMP_ROOT for an existing nvCOMP 6 installation. Pass an output directory to report_inflate.py to summarize a new run.
