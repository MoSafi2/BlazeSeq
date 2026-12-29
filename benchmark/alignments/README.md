# SAM and BAM writer benchmark

See [BAM GPU benchmarks](gpu/README.md) for framing, field access, gathering, aggregation and rewriting.

From the repository root on Linux with GNU time, Rust, C++17 and the alignment suite prerequisites installed, run the following. The data generator replaces the suite's generated synthetic files.

```sh
pixi run alignment-setup
pixi run alignment-build
pixi run alignment-data --records 100000 --rich
pixi run bash benchmark/alignments/build.sh
pixi run python tests/alignments/writer_interop.py
pixi run python benchmark/alignments/bench.py .pixi/alignment-suite/data/synthetic --results /tmp/writers.csv
```

Add an optional second path stem such as `/data/real` for coordinate-sorted, indexed-compatible `real.sam` and `real.bam` with matching rows. Use a unique stem for each dataset. The benchmark checks the first output of each case outside timing by hashing samtools-rendered rows, fully decoding BlazeSeq outputs with noodles and checking index statistics. The interop test compares exact uncompressed BAM bodies, checks headers, compressed SAM, incompressible blocks, EOF and samtools region queries using both index formats.
