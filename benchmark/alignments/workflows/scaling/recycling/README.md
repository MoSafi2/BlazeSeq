# BAM window recycling

[Reader implementation](../../../../../docs/alignment-phase3.md) · [Full trials](runs.csv) · [KGEN allocations](alloc.csv) · [Retained batches](retained.csv)

The previous batch reader is `515060c2`. The new batch reader recycles three ordinary lists on final window release and allocates 65,537 bytes for a full BGZF output buffer. Both use the same 32-byte descriptor. Views use the new build. All three use the same [summary code](../../blaze.mojo). HTSlib 1.25 and noodles-bam 0.101.0 use the existing comparison binaries.

One process at a time on an i7-13700K. The first four or all eight physical CPUs from 8,6,10,12,2,4,14,0 constrain each process including helpers. All drivers request P workers. BlazeSeq counts the caller in P and has one extra feeder. Warm ATAC, RNA and ONT BAMs, Mojo 1.3.0 with -O3 -g2. Sorted output digests must match saved references. Each cell reports median wall seconds over three interleaved full scans, excluding trial zero. Percentage changes use geometric means of paired median ratios across six tasks. Negative means lower cost. Small differences are uncertain with three runs.

The separate retention test collects bursts of eight or 64 whole batches then consumes them in reverse order. The histogram is order independent. The allocator probe counts cumulative requests in a separate eight-core pass. Its byte counts do not measure peak RSS or memory bandwidth.

### 4 cores

| Workflow | previous | batch | views | hts | noodles |
|---|---:|---:|---:|---:|---:|
| flags | 1.060 | 1.015 | 1.018 | 1.247 | 1.060 |
| fragments | 1.043 | 1.008 | 1.011 | 1.259 | 1.076 |
| mapq | 2.064 | 1.968 | 1.957 | 2.653 | 2.161 |
| junctions | 2.159 | 2.061 | 2.032 | 2.712 | 2.220 |
| hp1 | 1.844 | 1.804 | 1.799 | 1.989 | 1.798 |
| yield | 1.829 | 1.802 | 1.802 | 1.979 | 1.815 |

| Change from previous | Elapsed | CPU | Peak RSS |
|---|---:|---:|---:|
| batch | -3.44% | -3.48% | +4.50% |
| views | -3.68% | -3.69% | +3.31% |
| hts | +17.83% | +12.45% | -61.30% |
| noodles | +1.20% | -3.67% | -35.11% |

### 8 cores

| Workflow | previous | batch | views | hts | noodles |
|---|---:|---:|---:|---:|---:|
| flags | 0.545 | 0.524 | 0.529 | 0.645 | 0.488 |
| fragments | 0.546 | 0.527 | 0.521 | 0.666 | 0.533 |
| mapq | 1.066 | 1.012 | 1.009 | 1.384 | 1.053 |
| junctions | 1.345 | 1.258 | 1.253 | 1.433 | 1.258 |
| hp1 | 0.815 | 0.797 | 0.799 | 1.004 | 0.884 |
| yield | 0.808 | 0.797 | 0.795 | 0.998 | 0.873 |

| Change from previous | Elapsed | CPU | Peak RSS |
|---|---:|---:|---:|
| batch | -3.78% | -3.98% | +6.78% |
| views | -3.91% | -4.11% | +6.04% |
| hts | +20.37% | +13.28% | -67.07% |
| noodles | -0.91% | -4.30% | -25.68% |

### RNA MAPQ retention at eight cores

| Held | Reader | Seconds | CPU s | Peak MiB |
|---:|---|---:|---:|---:|
| 8 | previous | 1.070 | 7.444 | 35.234 |
| 8 | batch | 1.023 | 7.038 | 38.027 |
| 64 | previous | 1.094 | 7.485 | 38.473 |
| 64 | batch | 1.086 | 7.395 | 41.082 |

### Reproduction

Run from the feature checkout on Linux. Prepare the [workflow fixtures](../../README.md) and place the three BAMs, six reference outputs and peer executables under `.pixi/workflows/rolling/`. The builder reads the previous package from Git and builds both drivers with Pixi. Results go to `.pixi/workflows/recycling/`.

```bash
b=benchmark/alignments/workflows/scaling/recycling
bash "$b/build.sh"
python "$b/run.py"
```
