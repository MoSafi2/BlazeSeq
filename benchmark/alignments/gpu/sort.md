# GPU coordinate sorting with indexed BAM output

See the [nvCOMP writer experiment](encode.md) for a comparison of GPU and CPU compression using the same sort.

On this shuffled million-record input, CPU samtools completed first. GPU sorting reduced the time spent sorting offsets in BlazeSeq substantially. Writing the output and index took much longer than the sort itself.

| Fresh command | Median wall ms | BAM bytes | BAI bytes |
|---|---:|---:|---:|
| samtools 1.25 sort, 15 extra threads | 578.18 | 112,310,298 | 60,816 |
| BlazeSeq hybrid with CUDA Thrust | 686.65 | 112,307,790 | 64,352 |
| BlazeSeq hybrid with single-thread std::sort | 1,409.09 | 112,307,790 | 64,352 |
| Parabricks 4.5.1-1 --gpusort, release defaults | 25,374.41 | 120,124,567 | 60,968 |
| Parabricks 4.5.1-1 --gpusort, legacy overrides | 25,372.97 | 120,124,595 | 60,968 |

[Three trials per command](results/sort/) on an RTX 4070, driver 580.196.07, i7-13700K. Warm filesystem cache, separate processes through exit including GPU setup, output close and BAI creation. Docker startup, fixture preparation and validation excluded. No forced disk flush. BlazeSeq used 16 BGZF workers. Parabricks configurations are listed below. BlazeSeq and samtools used level 1 compression. Parabricks used its default compressor without --gpuwrite.

## What the timings show

* Parabricks required GPU access. Repeating the same command without Docker GPU passthrough failed after initial input processing with exit 255 and “Could not find accessible GPUs”. NVIDIA process monitoring showed both sort and postsort on the device. A separate 100k synthetic probe failed in phase II with a CUDA error and is excluded.
* Releasing the 4 GB cap and using default threads changed median wall time by only 1.44 ms. The two configurations were measured separately. Parabricks logged phases of roughly 10, 5 and 10 seconds in a run whose initial internal processing timer reported 0.39 seconds. The logs do not establish why, or provide comparable kernel timings. Do not subtract these intervals or extrapolate to larger files.
* Both BlazeSeq runs inflate BGZF on CPU into pinned buffers, frame records on GPU in 32 MiB windows, and download the records and offsets. Only the location of sorting changes. The same comparator orders reference, position, strand, name, flags, MAPQ, mate fields, template length and original offset. Single-thread CPU sort took 739.16 ms versus 17.78 ms for synchronized Thrust sort (41.57×). The complete process improved 2.05×. The CPU comparator run still requires CUDA. Use samtools as the independent multicore CPU control.
* GPU path medians were 97.39 ms setup, 41.45 ms reading and framing, 144.67 ms sorting and downloading **including** the sort, and 334.69 ms validating, writing and indexing. These independent medians omit process startup and teardown. The next measurement to prioritize is output throughput.

## Validation and scope

Seed 67 shuffled 1,000,000 intact record bodies from the local chromosome 11 fixture. Shuffled BAM SHA-256 was `f568e79055cac940eff0bce9703338d6d401314f67f251d06c1ea8497c6b0bf4`. Parabricks took an all-N FASTA matching dictionary order, names and lengths solely for coordinate sorting. It is unsuitable for reference-dependent computations.

The final files passed samtools quickcheck, nondecreasing coordinate checks and exact encoded record multiset comparison including duplicates. The binary reference dictionary and coordinate sort declaration were checked separately from record content. The two BlazeSeq BAMs were byte-identical. Within equal coordinates, 138 BlazeSeq positions and 29,598 samtools positions differed from Parabricks. All four BAI lookups agreed across tools (370, 4,364, 49,206 and 1,000,000 records in command order).

This experiment holds a single run in GPU memory, limited to 512 MiB of decoded record bytes and two million records. It expects a coordinate-sorted fixture with SO:coordinate in the first header line before shuffling. There is no spill or merge path. Full-file Python validation requires several GiB of RAM.

## Reproduce

From the repository root in the Pixi environment with CUDA, g++-13, Docker GPU support and samtools on PATH, run

```bash
bash benchmark/alignments/gpu/run_sort.sh path/to/hg.bam \
    11:60010-70000 11:1000000-1100000 11:5000000-6000000 11
```

Set SAMTOOLS to an explicit samtools path, ARCH to the GPU architecture (default sm_89), and TRIALS to adjust repetitions. Each run retains local input copies, reference, outputs and logs under .pixi/alignment-gpu/sort by default. Share only aggregate CSVs.

## Benchmark profiles and hardware limits

The [4.5.1 system requirements](https://docs.nvidia.com/clara/parabricks/4.5.1/GettingStarted/InstallationRequirements.html) specify at least 16 GB of VRAM and direct single-GPU users to the two-GPU host specification (100 GB RAM and 24 CPU threads). This machine has a 12 GB RTX 4070, about 31 GiB of host RAM and 24 CPU threads. Treat these runs as local latency and correctness checks. They cannot establish representative Parabricks throughput.

The [4.5.1 performance guide](https://docs.nvidia.com/clara/parabricks/4.5.1/GettingStarted/BestPerformance.html) recommends local SSD storage including temporary files. This run uses the same local NVMe filesystem for input, scratch and output. The [bamsort reference](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/bamsort) separates GPU sorting from GPU writing. Verify defaults with the pinned image's `pbrun bamsort --help` because they vary by release.

Select the Parabricks configuration using `PB_PROFILE` when invoking the script.

| Value | GPU sorting | Writing | Host configuration |
|---|---|---|---|
| defaults | enabled | CPU | release defaults, here 10 sort threads, 16 zip threads and 15 GB memory limit |
| legacy | enabled | CPU | original 16 sort threads, 16 zip threads and 4 GB memory limit |
| gpuwrite | enabled | GPU, nvCOMP algorithm 1 | release defaults |

The writer algorithm prioritizes speed. Its numeric value is independent of CPU zlib levels. Compare output sizes alongside elapsed time. Both GPU writer probes (legacy and default host settings) failed during compression. Each requested 5.12 GB with 2.82 GB free. Failed jobs have no timing score.

For a throughput comparison, use hardware meeting the requirements, implement external merging in BlazeSeq, and test increasing input sizes until records per second stabilizes. Use identical input bytes, coordinate ordering and indexing, compare output records and indexed queries, and disclose any differences within ties. Include both Parabricks writer modes, a multicore CPU control and a separate cold-cache series. Rotate tool order across repetitions and report the spread, peak host and device memory, scratch space and output bytes. These are proposed controls for future runs.
