# GPU portability and SAM staging

All tests use Mojo 1.3.0. The portable batch paths use Mojo device contexts,
events and kernels. Public alignment I/O has no nvCOMP or CUDA kernel dependency.
The separate CUDA experiments in this directory still require NVIDIA hardware.

## BAM device coverage

| Target | Evidence | Remaining work |
|---|---|---|
| NVIDIA RTX 4070 | Ran the reader, field, gather and writer suites. | Repeat on other architectures and drivers. |
| AMD gfx942 and gfx1100 | Cross-compiled all four BAM test programs with warnings as errors for each target. | Execute on ROCm hardware. This host has no AMD GPU. |
| Intel UHD Graphics 770 | The host has this GPU. The installed compiler lists no Intel GPU target and rejects `--target-accelerator=spirv64`. | A compatible compiler backend and device runtime are required before these kernels can run. CPU alignment I/O remains available. |

The gather uses 32 consecutive threads per record and block-wide prefix sums.
That grouping does not establish performance on hardware with a different
wavefront size. Compilation alone does not check event ordering, runtime
library compatibility or kernel results.

From the project environment, cross-build with
`bash benchmark/alignments/gpu/check_portability.sh gfx942 gfx1100`.
On a machine with a supported local GPU, run the tests on that device.

```bash
for test in batch fields gather writer; do
    mojo run -I . --Werror -D ASSERT=all "tests/gpu/test_bam_$test.mojo"
done
```

## SAM staging experiment

The [harness](sam_staging.mojo) counts case-insensitive G and C bases per
record in plain SAM. It compares the ordered results for every trial to
the sequential CPU reader. The GPU paths use two pinned slots, stream events
and one thread per record. The full-text kernel scans nine tabs to reach SEQ.
The projected path uses the CPU parser's known sequence range to pack only
the ASCII bases. Both upload Int64 boundaries and return one UInt32 per row.

| Path | Uploaded bytes including offsets | Median ms |
|---|---:|---:|
| SamReader views | 0 | 39.92 |
| SamBatch on CPU | 0 | 45.06 |
| SamBatch with full text on GPU | 52,778,347 | 42.41 |
| SamBatch with sequence only on GPU | 15,800,200 | 40.79 |

[Ten measured trials](results/sam_staging/synthetic.csv) per path after warmup,
rotating order on an i7-13700K and RTX 4070. Input is the rich synthetic
100,000-record fixture with 150-base reads. Timing includes opening the
cached input, CPU parsing, batch construction where applicable, packing,
transfers, kernel execution and result synchronization. Context setup,
preallocation and equality checks are outside timing. The experiment uses
4,096 rows per batch and two 8 MiB data slots. It rejects batches beyond
the slot limit. Result arrays cover the full fixture.

Sequence projection reduced transfer volume by 70% but did not beat CPU
views for this workload. Keep both layouts experimental pending measurements
with a more expensive device consumer or an existing resident pipeline.
The benchmark uses a private sequence span to measure projection. The public
SAM transport surface is `SamBatch.copy_encoded_into` on host storage.

```bash
src=benchmark/alignments/gpu
out=.pixi/alignment-gpu
mkdir -p "$out"
mojo build -I . -I "$src" --Werror "$src/sam_staging.mojo" -o "$out/sam_staging"
"$out/sam_staging" .pixi/alignment-suite/data/synthetic.sam > "$out/sam_staging.csv"
compute-sanitizer --tool memcheck --error-exitcode 42 "$out/sam_staging" tests/test_data/alignment/reads.sam
```
