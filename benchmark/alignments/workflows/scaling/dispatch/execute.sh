#!/usr/bin/env bash
set -euo pipefail
sha256sum -c hashes >&2
sha256sum -c dispatch.sha256 >&2
export LD_LIBRARY_PATH="$PWD/lib"
srun --immediate=30 --cpus-per-task=28 --ntasks=1 --time=00:55:00 --mem=3500M --cpu-bind=none nice -n 10 bash -ec '
python3 -B run.py xeon
python3 -B latency.py xeon
python3 -B profile.py xeon
' >&2
sha256sum xeon.csv xeon.latency.csv xeon.profile.csv > results.sha256
tar -cf - xeon.csv xeon.latency.csv xeon.profile.csv results.sha256
