# SAM and BAM parity tests

Run from the repository root on Linux with Pixi, a C++17 compiler, Rust
with edition 2024 support, and development packages for libdeflate,
zlib, bzip2 and xz. The setup task verifies the samtools 1.25 archive
and builds HTSlib and samtools under `.pixi/alignment-suite/`. Cargo
uses the pinned [noodles dependencies](readers/Cargo.lock).

```sh
pixi run alignment-test
pixi run alignment-setup
pixi run alignment-build
pixi run alignment-diff
pixi run alignment-diff --workers 4
pixi run alignment-validation
```

The comparator checks dictionary order, all mandatory fields and typed tags
across five BlazeSeq read paths, HTSlib and noodles. It also checks pileup
entries against HTSlib and indexed queries against a sequential scan.
The validation matrix checks when malformed fields raise on each path.
Rerun the build after changing the readers or drivers.

To check the same generated records in three encodings, run

```sh
pixi run alignment-data --records 1000 --rich
pixi run alignment-diff --suite records .pixi/alignment-suite/data/synthetic.{sam,sam.bgz,bam}
```

See [reader semantics](../../docs/contributing.md#compare-alignment-results) for normalization
rules. The [research branch](https://github.com/MoSafi2/BlazeSeq/tree/research/sam-bam/benchmark/alignments)
preserves the performance tools, inputs manifest and measurements with
the reader revision used for the experiments.

## Writer checks

After building the suite and generating the rich synthetic data, run
`pixi run python tests/alignments/writer_interop.py` to verify BGZF, BAM
payloads, headers and indexed queries against samtools. The
[writer benchmark](../../benchmark/alignments/README.md) includes the
HTSlib and noodles comparison drivers and results.
