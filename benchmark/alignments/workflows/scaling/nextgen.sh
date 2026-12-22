#!/usr/bin/env bash
# Run on a dual Broadwell host with Slurm. Stdout carries only the result archive.
set -euo pipefail
umask 077
dir=$(mktemp -d /tmp/blazeseq-rolling.XXXXXXXX)
trap 'rm -rf -- "$dir"' EXIT
cd "$dir"
tar -xf -
bash fetch.sh . >&2
sha256sum -c hashes >&2
export LD_LIBRARY_PATH="$PWD/lib"
srun --immediate=30 --cpus-per-task=28 --ntasks=1 --time=00:40:00 --mem=3500M --cpu-bind=none nice -n 10 bash -ec '
hostname
taskset -pc $$
pmu=none
if perf stat -e cycles:u true; then pmu=cpu; fi
python3 sweep.py "$PWD" xeon.csv --cpus "$(seq -s, 0 27)" --cores 4 8 12 16 24 28 --pmu "$pmu"
taskset -c 4 python3 residency.py --xeon
python3 topology.py
' >&2
mv residency.csv xeon.residency.csv
tar -cf - xeon.csv xeon.residency.csv topology.csv
