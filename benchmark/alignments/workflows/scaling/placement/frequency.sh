#!/usr/bin/env bash
set -euo pipefail
export LD_LIBRARY_PATH="$PWD/lib"
sha256sum -c sparse.sha256 >&2
srun --immediate=30 --cpus-per-task=28 --ntasks=1 --time=00:07:00 --mem=3500M --cpu-bind=none nice -n 10 python3 -B frequency.py >&2
sha256sum frequency.csv cores.csv > frequency.sha256
tar -cf - frequency.csv cores.csv frequency.sha256
