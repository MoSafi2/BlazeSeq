# Rolling reader results

[Method and interpretation](README.md) · [Raw data](runs.csv) · [CPU, throughput, memory and elapsed ranges](medians.csv)

## 4 physical cores

Median seconds for a complete file. B denotes the dedicated producer experiment. Views and batches use the public reader.

| Workload | before-B | after-B | before-views | after-views | before-batches | after-batches | hts | noodles |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| flags | 1.507 | 1.506 | 1.005 | 1.007 | 1.008 | 1.012 | 1.245 | 1.062 |
| fragments | 1.510 | 1.513 | 1.009 | 1.029 | 1.010 | 1.008 | 1.264 | 1.067 |
| mapq | 2.948 | 2.941 | 1.976 | 1.970 | 1.966 | 1.968 | 2.659 | 2.128 |
| junctions | 3.015 | 3.011 | 2.134 | 2.033 | 2.257 | 2.095 | 2.850 | 2.187 |
| hp1 | 2.681 | 2.688 | 1.806 | 1.806 | 1.797 | 1.807 | 2.013 | 1.807 |
| yield | 2.679 | 2.681 | 1.802 | 1.796 | 1.802 | 1.797 | 2.000 | 1.829 |

Change from the corresponding before build. Negative values mean less elapsed time or CPU use.

| Workload | Wall B | Wall views | Wall batches | CPU B | CPU views | CPU batches |
|---|---:|---:|---:|---:|---:|---:|
| flags | -0.1% | +0.2% | +0.4% | -3.1% | -3.2% | -2.0% |
| fragments | +0.2% | +2.0% | -0.1% | -2.7% | -2.3% | -1.7% |
| mapq | -0.2% | -0.3% | +0.1% | -2.4% | -2.2% | -1.6% |
| junctions | -0.1% | -4.7% | -7.2% | -4.7% | -4.5% | -3.9% |
| hp1 | +0.3% | +0.0% | +0.5% | -0.0% | +0.2% | +0.1% |
| yield | +0.1% | -0.3% | -0.3% | -0.0% | -0.1% | -0.1% |

## 8 physical cores

Median seconds for a complete file. B denotes the dedicated producer experiment. Views and batches use the public reader.

| Workload | before-B | after-B | before-views | after-views | before-batches | after-batches | hts | noodles |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| flags | 0.619 | 0.513 | 0.764 | 0.631 | 0.871 | 0.776 | 0.651 | 0.491 |
| fragments | 0.529 | 0.534 | 0.670 | 0.557 | 0.766 | 0.690 | 0.667 | 0.528 |
| mapq | 1.105 | 1.038 | 1.330 | 1.132 | 1.592 | 1.450 | 1.384 | 1.062 |
| junctions | 1.633 | 1.223 | 1.870 | 1.551 | 2.160 | 1.899 | 1.471 | 1.251 |
| hp1 | 0.912 | 0.926 | 0.789 | 0.788 | 0.805 | 0.788 | 1.004 | 0.890 |
| yield | 0.907 | 0.907 | 0.782 | 0.782 | 0.778 | 0.777 | 1.004 | 0.875 |

Change from the corresponding before build. Negative values mean less elapsed time or CPU use.

| Workload | Wall B | Wall views | Wall batches | CPU B | CPU views | CPU batches |
|---|---:|---:|---:|---:|---:|---:|
| flags | -17.2% | -17.4% | -10.8% | -6.9% | -3.5% | -2.3% |
| fragments | +1.1% | -16.8% | -9.9% | -2.7% | -3.7% | -1.8% |
| mapq | -6.1% | -14.9% | -8.9% | -3.6% | -3.4% | -2.0% |
| junctions | -25.1% | -17.0% | -12.1% | -7.1% | -4.0% | -2.8% |
| hp1 | +1.6% | -0.2% | -2.1% | +0.3% | -0.1% | -0.0% |
| yield | +0.0% | -0.0% | -0.1% | -0.2% | +0.1% | -0.1% |
