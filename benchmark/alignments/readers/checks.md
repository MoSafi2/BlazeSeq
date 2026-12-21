# BAM benchmark cross-checks

[Wall times and build](README.md) · [CPU efficiency](scaling.md) · [Controls](controls.csv) · [Supplementary counts](filtered.csv) · [HTSlib benchmark](test-view.csv)

## Upstream commands on the same inputs

M records/s, median of three paired trials. Each trial processes 12,381,646
records in two sequential scans. Divide total records by summed elapsed
seconds. Run `python3 benchmark/alignments/readers/rates.py` from the root.

| Driver | Independent control | 1 core, driver / control | 4 cores | 8 cores |
|---|---|---:|---:|---:|
| HTSlib packed | samtools 1.25 `view -c` | 3.446 / 3.403 | 10.643 / 10.361 | 15.026 / 15.027 |
| noodles packed | unchanged [bam_count](https://github.com/zaeleus/noodles/blob/a1012653c72767e05a8b9afca6dd2f4f6f907ccb/noodles-bam/examples/bam_count.rs), same lock and libdeflate feature | 3.574 / 3.573 | — | — |
| BioD packed | Sambamba 1.0.1 `view -c` | 1.446 / 1.447 | 5.465 / 5.381 | — |

The paired throughputs differ by at most 2.8% relative to the control.
These commands share each driver's underlying library. They check harness
overhead and workload selection. They do not validate decoded fields.
The [earlier BlazeSeq filter](../parallel.md) also took 2.377/2.167 s on one
core versus 2.412/2.213 s here for checked views. The filter and revision differ.

## Published read benchmark

[HTSlib paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7931820/),
[supplementary Table S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC7931820.1/giab007_supplemental_file.docx),
BAM read columns. The supplementary flag forces parsing during Sambamba's
SAM count. For BAM the flag is in the core. Neither command needs expanded bases.

| Command | Published MB/s, serial → 16 threads | Local input MB/s, serial → 16 workers | Local M records/s |
|---|---:|---:|---:|
| HTSlib `test_view -B` | 121.44 → 656.01 | 372 → 3,281 | 3.451 → 30.427 |
| Sambamba `view -F supplementary -c` | 68.81 → 701.76 | 156 → 1,997 | 1.447 → 18.519 |
| samtools `view -c -f 2048` | — | 367 → 3,502 | 3.403 → 32.476 |

- Table S5 used HTSlib 1.10, Sambamba 0.7.1 and chromosome 1 on a RAM disk.
  The serial ranking agrees. At 16 workers the ranking reverses.
  Software, codecs, hardware, compression ratio and record sizes limit comparisons.
- Local MB/s uses 1,335,021,564 compressed bytes per pair and decimal MB.
  Serial uses CPU 8 and zero extra workers. Parallel uses 8 P + 8 E cores,
  16 workers plus caller. Both flag counts returned zero on each complete
  scan. HTSlib's benchmark mode emits no count. Its exit status was checked.
  The 16-worker test_view paired times ranged from 0.391 to 0.445 s.
- The [noodles discussion](https://github.com/zaeleus/noodles/discussions/313)
  compares different record APIs and downstream work on ENCFF394BGT.
  Its timings cannot establish a full-decode target for these files.
- [PacBio's merge benchmark](https://github.com/PacificBiosciences/pbsamoa#readme)
  reports 136 s for pbsamoa and 508 s for samtools at 20 threads on 16
  HiFi inputs. Sorted merge and owned short-read decoding exercise different
  paths. The [release tested here](scaling.md#pacbio-build-and-queue-behavior)
  supplied its own bench timings. No independent full-decode control was available.
