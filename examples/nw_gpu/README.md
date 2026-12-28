# Check Needleman–Wunsch scores on a GPU

Run from the repository root with Mojo 1.3 or newer, MAX 26.8 or newer
and a compatible GPU.

```bash
pixi run mojo run -I . examples/nw_gpu/main.mojo tests/test_data/fastq_parser/example.fastq
# Expected output: 3 scores verified
```

For the same short and variable-length inputs as the minimizer example,
generate 3 million bases per dataset with Python 3.9 or newer.

```bash
data=$(mktemp -d)
python3 examples/minimizers_gpu/generate.py "$data"
pixi run mojo run -I . examples/nw_gpu/main.mojo "$data/short.fastq" "$data/long.fastq"
# 20000 scores verified
# 183 scores verified
```

Supply one or more stable FASTQ or gzip files containing uppercase ACGTN.
The example opens each file twice and checks every GPU score against an
independent CPU pass. With no arguments it generates one million 40-base
reads in memory. For speed measurements use the
[separate benchmark](../../benchmark/nw_gpu/README.md). It excludes
verification and reports overall and alignment-only speedups.

## GPU speedup over 16 CPU workers

| Input | Reads | Overall | Alignment-only |
|---|---:|---:|---:|
| 150 bp | 20,000,000 | 8.71× | 85.94× |
| 5–40 kb | 186,511 | 10.18× | 23.20× |
| **Geometric mean** | — | **9.41×** | **44.66×** |

These figures use the 3-billion-base workloads on an RTX 4070 and an
i7-13700K. Overall includes FASTQ input and score downloads. Alignment-only
times scoring on inputs already resident on the CPU or GPU.

## Follow one batch

1. [execution.mojo](execution.mojo) requests `Seq[Encoding.dna2n]`
   from `reader.device_batches`. BlazeSeq stages packed bases and
   exclusive read endpoints in pinned memory. Identifiers and qualities
   stay on the host. The adapter can return fewer than 65,536 reads.
2. On the same stream, [nw_kernel](kernels.mojo) assigns one thread per
   read. The host passes `batch.view()` and the kernel uses `reads[tid]`
   even when adjacent reads share a word. The default 40-base reference
   uses an unrolled row. Other lengths use a dynamic loop up to 256.
3. Download only the live scores, synchronize and check each score
   against a CPU implementation using two rows. Report the first
   mismatch by one-based read number. Use `read_into` to reuse the
   device batch after the previous kernel and download have finished.

The reference is `ACGT` repeated ten times. Query length is independent
of reference length. A match earns +1, a mismatch or gap costs 1, and
N matches only N. This computes a global score without traceback.

Run `pixi run test-gpu` for known scores and boundary cases.
Use `pixi run check-gpu` to cross-compile without running on a GPU.
