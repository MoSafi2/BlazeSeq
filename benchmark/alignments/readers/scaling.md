# BAM throughput per CPU-second

[Main benchmark](README.md) · [HTSlib runs](controls.csv) · [Native runs](scaling-native.csv) · [PacBio runs](scaling-pbsamoa.csv) · [PacBio queue counters](queues.csv)

## Combined chr11 and chr20 throughput

12,381,646 records per pair. For each configuration, sum the two files'
times within each trial, calculate the rates below, then take the median
of each metric over three trials. Worker columns are BGZF + record decode.
No extra record worker means decoding on the caller for the native drivers.

| Mode | Reader | Allowed cores | Workers | M rec/s | M rec/s/allowed core | Mean busy cores | M rec/CPU-s | CPU µs/record |
|---|---|---:|---|---:|---:|---:|---:|---:|
| full | biod | 8 | 4+0 | 2.670 | 0.334 | 2.823 | 0.945 | 1.058 |
| full | blaze | 8 | 4+0 | 2.132 | 0.266 | 2.010 | 1.061 | 0.943 |
| full | htslib | 8 | 4+0 | 6.370 | 0.796 | 2.857 | 2.229 | 0.449 |
| full | noodles | 8 | 4+0 | 4.402 | 0.550 | 2.236 | 1.968 | 0.508 |
| full | pbsamoa | 8 | 2+2 | 1.211 | 0.151 | 2.841 | 0.425 | 2.352 |
| full | pbsamoa | 12 | 4+4 | 1.333 | 0.111 | 3.144 | 0.424 | 2.359 |
| raw | biod | 8 | 4+0 | 5.912 | 0.739 | 4.212 | 1.403 | 0.713 |
| raw | blaze | 8 | 4+0 | 10.179 | 1.272 | 4.258 | 2.394 | 0.418 |
| raw | htslib | 8 | 4+0 | 15.026 | 1.878 | 4.638 | 3.238 | 0.309 |
| raw | noodles | 8 | 4+0 | 15.520 | 1.940 | 4.535 | 3.424 | 0.292 |
| raw | pbsamoa | 8 | 2+0 | 2.989 | 0.374 | 2.830 | 1.056 | 0.947 |
| raw | pbsamoa | 12 | 4+0 | 3.067 | 0.256 | 2.908 | 1.056 | 0.947 |

```text
throughput              = records / wall seconds
per allocated core      = throughput / number of allowed cores
average busy cores      = process CPU seconds / wall seconds
per CPU-second          = records / process CPU seconds
CPU microseconds/record = 1e6 × process CPU seconds / records
```

- **8 cores** — 8 physical performance cores on an i7-13700K, one logical CPU per core.
- **12 cores** — same 8 performance cores plus 4 efficiency cores. Allows room
  for 4 BGZF workers, 4 record workers, I/O, block consumer, producer and caller.
  The raw stage uses no record workers. Affinity sets an upper bound. Linux
  chooses thread placement. A CPU-second on an efficiency core and one on a
  performance core are both counted as one second.
- **Native** — child user + system CPU deltas from `getrusage(RUSAGE_CHILDREN)`,
  process wall time, one command at a time. BioD is Sambamba's bundled library.
- **PacBio** — line-buffered official `bench`, internal wall times, process-wide
  user + system deltas sampled from Linux `/proc/PID/stat` at stage banners
  and result lines (100 ticks/s). These CPU values are approximate. The
  driver checks external timing against the internal clock and fails for
  discrepancies above 50 ms + 3%. Startup and unrelated stages are excluded.
- **Interpretation** — CPU efficiency includes waiting loops that burn CPU,
  allocations and validation. The eight-core comparison holds the CPU mask
  fixed. Comparing the two PacBio rows changes worker count and affinity.
  Compare 4+4 here with 4+4 in the [four-core run](README.md) for a fixed pool size.

At 4+4 workers, expanding affinity from four to twelve cores raised
fully decoded throughput from 1.173 to 1.333 M records/s (+13.6%).
The process consumed 3.14 CPU-seconds per wall second on twelve cores.
On chr11 the median batch read took 2,785 ms and decode took 837 ms.
The counters do not isolate the cost of copying versus synchronization.

## PacBio build and queue behavior

The available [release 20260811](https://github.com/PacificBiosciences/pbsamoa/releases/tag/20260811)
reports `26.2.99 9dd346b`. Its record pipeline differs from the later
`7c84361` source. The later source was not timed. Its Meson wrap points
to an internal pbcopper repository, and the public pbcopper checkout
`a9b1ffa` lacks the required `parallel/ThreadPool.h`.

| Stage | Released binary's source |
|---|---|
| BGZF → record | [ParseBufferedRecords](https://github.com/PacificBiosciences/pbsamoa/blob/9dd346b96045211278e81ebd5c13ef895d4dcaa2/src/Bgzf.cpp#L343-L396) creates one [owning byte copy](https://github.com/PacificBiosciences/pbsamoa/blob/9dd346b96045211278e81ebd5c13ef895d4dcaa2/include/pbsamoa/core/RawRecord.hpp#L227-L238) per record and pushes it into a queue. |
| Record → batch | [ReadBatchFromReader](https://github.com/PacificBiosciences/pbsamoa/blob/9dd346b96045211278e81ebd5c13ef895d4dcaa2/src/BamRawReader.cpp#L26-L69) appends each record's bytes to a contiguous vector and adds an extent. |
| Batch → owned fields | [ProducerLoop](https://github.com/PacificBiosciences/pbsamoa/blob/9dd346b96045211278e81ebd5c13ef895d4dcaa2/src/BamRecordReader.cpp#L249-L305) dispatches field decoding and queues each owned record. |
| Later design | [Batch queue](https://github.com/PacificBiosciences/pbsamoa/blob/7c84361dcae0dcb4f0e74ee11cd5c1c5bae31555/src/Bgzf.cpp#L482) and [direct batch reads](https://github.com/PacificBiosciences/pbsamoa/blob/7c84361dcae0dcb4f0e74ee11cd5c1c5bae31555/src/BamRawReader.cpp#L510-L527). |

The release's BGZF parse timer includes retries on a full output queue.
The stall counters count unsuccessful attempts, including repeated attempts
for a single record. They are neither distinct blocked records nor elapsed
time. Stage timings overlap. Summing them would double-count time.

## Reproduction

Use the [same build and input files](README.md#reproduction).
Adjust `P` and `MIXED` in [scaling.py](scaling.py) for the CPU topology.
Run the two parts sequentially.

```bash
python3 "$src/scaling.py" "$inputs" "$bin" --part pbsamoa >"$work/scaling-pbsamoa.csv" 2>"$work/bench.log"
python3 "$src/queues.py" "$work/bench.log" >"$work/queues.csv"
python3 "$src/scaling.py" "$inputs" "$bin" --part native >"$work/scaling-native.csv"
python3 "$src/efficiency.py" "$work"
```
