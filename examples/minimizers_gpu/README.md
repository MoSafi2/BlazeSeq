# Extract minimizers from packed FASTQ on a GPU

This example streams reads into GPU memory, returns a compact list of
(hash, position) pairs per read and checks every pair against a CPU pass.
It needs a compatible GPU and the project's Mojo and MAX environment.
Run from the repository root with Python 3.9 or newer.

```bash
data=$(mktemp -d)
python3 examples/minimizers_gpu/generate.py "$data"
pixi run mojo run -I . examples/minimizers_gpu/main.mojo "$data/short.fastq" "$data/long.fastq"
```

The example verifies 478,154 minimizers from 20,000 short reads and
545,351 from 183 variable-length reads with the generator used for
[the benchmark](../../benchmark/minimizers/README.md). Input generation
is separate so all implementations can open the same uncompressed files.

## Follow one sketch

1. [execution.mojo](execution.mojo) requests `Seq[Encoding.dna2n]` from
   `FastqReader.device_batches`. Only sequence bitplanes and exclusive
   read endpoints go to the GPU. The kernel receives `batch.view()`.
   Use `reads[row]` for the sequence and `reads.start(row)` for its base offset.
2. [kernels.mojo](kernels.mojo) rolls forward and reverse-complement
   codes for each 15-mer. It hashes the smaller code using the SplitMix64
   finalizer. A window of ten consecutive hashes spans 24 bases. Choose
   the rightmost minimum. An N or a read boundary restarts the window.
3. Emit the first selected position and each change thereafter. Positions
   are zero-based k-mer starts within a read. For 25 A bases the two
   windows emit `(0, 9)` and `(0, 10)`. Equal hashes at distinct positions
   survive. Runs shorter than 24 bases produce no entries.
4. Count entries, compute exclusive offsets with a grouped prefix sum,
   then repeat extraction to write directly into the compact output.
   After synchronization, read `i` occupies the half-open range from
   `host[i * parts]` to `host[(i + 1) * parts]` in the downloaded hash
   and position arrays. Equal offsets represent an empty sketch.
5. [cpu.mojo](cpu.mojo) checks the same reads using a monotonic deque.
   The example discards each verified batch before moving on. Change
   the compile-time constants `K` and `W` there to specialize both paths.
   The supplied tests and measurements use 15 and 10.

Short reads use one GPU thread each. When mean read length exceeds
1,000 bases, the kernel splits each read into up to 128 chunks within
the task budget. A chunk owns windows whose last base lies in that
chunk. Replaying the previous window lets it suppress a repeated
minimum without communicating with the preceding thread.

Run `pixi run test-gpu` for GPU checks. The independent enumeration
tests run on a CPU with
`pixi run mojo run -I . tests/fastq/test_minimizers.mojo`.
