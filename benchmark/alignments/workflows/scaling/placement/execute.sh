#!/usr/bin/env bash
# Run in the staging directory after transferring the benchmark archive.
set -euo pipefail
sha256sum -c hashes >&2
sha256sum -c placement.sha256 >&2
export LD_LIBRARY_PATH="$PWD/lib"
srun --immediate=30 --cpus-per-task=28 --ntasks=1 --time=00:40:00 --mem=3500M --cpu-bind=none nice -n 10 python3 -B run.py >&2
sha256sum timings.csv threads.csv scheduler.csv > results.sha256
tar -cf - timings.csv threads.csv scheduler.csv results.sha256
