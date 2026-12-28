"""Cross-compile the FASTQ and BAM GPU programs without a local GPU."""

import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory


PROGRAMS = (
    "examples/device_batches.mojo",
    "examples/fastq_columns.mojo",
    "examples/minimizers_gpu/main.mojo",
    "examples/nw_gpu/main.mojo",
    "examples/bam_device_batches.mojo",
    "examples/bam_gpu_pileup/main.mojo",
    "benchmark/minimizers/main.mojo",
    "benchmark/nw_gpu/main.mojo",
)


def main():
    build = ["mojo", "build", "--Werror", "-I", ".", "--target-accelerator=nvidia:sm_89"]
    tests = sorted(Path("tests/gpu").glob("test_*.mojo"))
    with TemporaryDirectory() as work:
        for source in (*PROGRAMS, *tests):
            print(f"Compiling {source}", flush=True)
            subprocess.run([*build, source, "-o", Path(work) / "program"], check=True)


if __name__ == "__main__":
    main()
