Run at the 1A commit on Linux with the default Pixi environment and a fresh dev extension on PYTHONPATH. Save the output alongside `sha256sum pixi.lock`, `lscpu`, `taskset -pc $$` and `pixi run mojo --version`. Keep the same host, affinity and fixture directory across revisions.

```sh
python3 benchmark/migration/fixtures.py /tmp/blaze-input
for i in 1 2 3; do
  pixi run mojo run -O3 -I . benchmark/migration/baseline.mojo /tmp/blaze-input
done
pixi run -e dev python benchmark/migration/python_counts.py /tmp/blaze-input
```

The plain FASTQ workload counts 100,000 rows and prints elapsed nanoseconds for each successful loop.
