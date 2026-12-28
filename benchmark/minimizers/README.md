# Count minimizer positions benchmark

Compare single-threaded and multicore CPU extraction with two GPU strategies for writing compact sketches. For the single-kernel walkthrough, see the [example](../../examples/minimizers_gpu/main.mojo).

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
