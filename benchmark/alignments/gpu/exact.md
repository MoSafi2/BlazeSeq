# Can BAM framing avoid guessing record starts?

An ordinary unindexed BAM gives us one certain starting position immediately
after its header. If a length word at byte p contains L, the next word is
at p + 4 + L. By induction this walk stays on true boundaries for a valid
BAM. It depends on no record-size distribution, QNAME pattern or BGZF
packing policy. Length checks and field bounds still matter on corrupt data.

There is a cost. Finding start k by this method requires following all
preceding lengths back to a known boundary. GPU parallelism is useful once
we have independent starting points. Sparse checkpoints collected during
the *same* read still require a sequential traversal. If a writer recorded
them in advance, a reader could reuse them after confirming that the metadata
belongs to that file. This experiment assumes no extra index.

## Three deterministic controls

The [exact kernels](exact_kernels.mojo) use the [same producer](bam_framing.mojo)
as the [tiled framer](framing.md). CPU workers inflate directly into bounded
pinned windows. Only the framing path changes across those four GPU variants.

- **Serial GPU** uses one thread per window to walk lengths, check variable
  fields through QUAL and write ordered offsets. The incomplete record
  suffix stays on the GPU and is prepended to the next upload.
- **Every record** walks lengths on the CPU while uploading the window.
  Each GPU thread checks one record and emits its offset.
- **Every 32** sends only the start of each group of up to 32 records. A GPU
  thread starts at the checkpoint, checks each length and layout in its
  group, writes the final offsets and checks that it reaches the next
  checkpoint exactly. For one million rows this takes about 250 kB of
  uploaded checkpoints instead of 8 MB, excluding per-window status.
  The CPU still visits one million length words.

The two checkpoint methods retain only the first four bytes of a split
record on the CPU. They also retain the full incomplete suffix on device.
A short final group and a length word split across windows use the same
rules. The common one-window carry bound and other [prototype limitations](framing.md#checks-and-limitations)
apply. The [public API sweep](device-framing.md) uses local recovery.

## Measurements

| Dataset | Public CPU | Verified GPU tiles | Serial GPU | Every record | Every 32 |
|---|---:|---:|---:|---:|---:|
| ATAC, 10 million | 210.80 | 164.27 | 4751.07 | 398.96 | 414.38 |
| RNA, 10 million | 255.86 | 181.45 | 4773.23 | 397.74 | 408.99 |
| PacBio HiFi, 26,297 | 95.61 | 99.80 | 98.92 | 99.90 | 98.18 |

Neither interval for live checkpoints beat the current reader. The CPU
walk is on the submitting thread and delays its return to feeding the next
window. The results describe that schedule, not a lower bound for every
possible CPU pipeline. The verified tiled implementation won both short-read
tests. The public reader had the lowest median on HiFi.

File-to-synchronized-device median ms over five rotated rounds after
warmup. Eight workers, 32 MiB decoded windows, i7-13700K and RTX 4070.
The public control uses the standard adapter with its default 32 MiB
total pinned budget. The other paths use two 32 MiB windows and scratch.
Timings include setup of per-pass buffers, reading, CPU BGZF decode, framing,
transfer and synchronization. GPU context creation and checking against
the serial CPU reference are outside the timer. Each exact variant is
checked record by record before timing. Timed runs check row and byte totals.

## Reproduce

From the repository root in the project environment, supply one BAM per
invocation. The runner accepts a trial count, window in KiB and worker count.

```bash
src=benchmark/alignments/gpu
mojo build -I . --Werror "$src/bam_exact.mojo" -o /tmp/bam-exact
python -B "$src/test_framing.py" /tmp/bam-exact --exact
/tmp/bam-exact input.bam 5 32768 8
python "$src/report_exact.py"
```

[Raw measurements](results/exact/) are aggregate counts and elapsed times.
