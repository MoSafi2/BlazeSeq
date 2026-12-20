Run at the 1A commit on Linux with the default Pixi environment and a fresh dev extension on PYTHONPATH. Save the output alongside `sha256sum pixi.lock`, `lscpu`, `taskset -pc $$` and `pixi run mojo --version`. Keep the same host, affinity and fixture directory across revisions.

```sh
python3 benchmark/migration/fixtures.py /tmp/blaze-input
for i in 1 2 3; do
  pixi run mojo run -O3 -I . benchmark/migration/baseline.mojo /tmp/blaze-input
done
pixi run -e dev python benchmark/migration/python_counts.py /tmp/blaze-input
```

At 7cb7148b with Mojo 1.2.0 (2016d0cd), MAX 26.7.0, i7-13700K CPUs 0–23, default serial settings, build succeeded and CPU tests recorded 548 passes. Both schemas yielded 0 empty and 3 valid records (batch sizes 2 and 1). On a bad header at record 2 direct reads and Python raised, ordinary Mojo records/views stopped after one, and batch iteration lost the partial batch. Truncated quality was accepted by default. Direct reads could raise EOF after a complete final row. Missing paths failed on open. The bulk plain workload counts 100000 rows and prints elapsed nanoseconds for successful loops. This microbenchmark excludes compressed and FASTA timing.
