# Count minimizer positions benchmark

Compare single-threaded and multicore CPU extraction with two GPU strategies for writing compact sketches. For the single-kernel walkthrough, see the [example](../../examples/minimizers_gpu/main.mojo).

Start in [main.mojo](main.mojo) for the trial order and CPU baseline.
The CPU reuses a `FastqBatch` with `reader.read_into` and borrows sequence
spans for the workers. [execution.mojo](execution.mojo) streams packed
device batches and passes `batch.view()` to [kernels.mojo](kernels.mojo).
Synchronized profiling runs measure individual stages separately from
end-to-end trials.

The serial and parallel CPU runs use the same batches. Both GPU strategies
count the entries in each read or read segment. An exclusive scan turns
those counts into output offsets. One strategy recomputes the entries at
those offsets. The other saves candidates during counting and gathers them
into the final sketch. Verification compares every hash and position in
input order.

## Run locally

Run from the repository root with a supported GPU. The generator creates 150-base reads and variable-length reads of 5–40 kb in a temporary directory.

```bash
set -eu
work=$(mktemp -d)
python3 benchmark/minimizers/generate.py "$work"
pixi run mojo build --Werror -O3 -I . benchmark/minimizers/main.mojo -o "$work/bench"
for name in short long; do
    "$work/bench" "$work/$name.fastq" > "$work/$name.txt"
done
python3 benchmark/minimizers/report.py "$work/short.txt" "$work/long.txt"
```

Add `--full` to the generator for three billion bases per file. Use `--dataset short` or `--dataset long` to generate one input at a time when space is limited.
