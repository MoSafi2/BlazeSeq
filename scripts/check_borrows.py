"""Require a working compiler and a specific primary error for each fixture."""
from pathlib import Path
import subprocess
import tempfile

EXPECTED = {
    "unscoped_writer": "has no attribute 'write'",
    "batch_clear": "use of invalidated interior reference",
    "record_replace": "use of invalidated interior reference",
    "buffer_grow": "use of invalidated interior reference",
    "paired_stale": "use of invalidated interior reference",
    "self_zip": "aliasing values passed mutably",
    "reader_move": "use of uninitialized value 'r'",
    "sink_storage": "has no attribute '_dst'",
    "uninitialized_file": "function instantiation failed",
    "stale": "use of invalidated interior reference",
    "retain": "use of invalidated interior reference",
    "mutate": "expression must be mutable in assignment",
    "unscoped_pair": "does not implement the '__iter__' method",
    "sink": "has no attribute 'advance'",
}


def main():
    directory = Path("tests/compile_fail")
    if {p.stem for p in directory.glob("*.mojo")} != EXPECTED.keys():
        raise SystemExit("Every compile-failure fixture needs an expected error")
    with tempfile.TemporaryDirectory() as tmp:
        build = ["pixi", "run", "mojo", "build", "--emit", "llvm", "--Werror",
                 "-I", ".", "-o", str(Path(tmp) / "control.ll")]
        subprocess.run([*build, "examples/checked_fastq.mojo"], check=True)
        for name, message in EXPECTED.items():
            source = directory / f"{name}.mojo"
            result = subprocess.run([*build, source], capture_output=True, text=True)
            errors = [line for line in result.stderr.splitlines() if "error:" in line]
            # Mojo reports a failed comptime assertion in the instantiation notes.
            if name == "uninitialized_file" and (
                "constraint failed: FileHandle needs initialized storage" not in result.stderr
            ):
                raise SystemExit(f"Missing FileHandle constraint for {source}\n{result.stderr}")
            if (result.returncode != 1 or not errors or str(source) not in errors[0]
                    or message not in errors[0] or "Stack dump" in result.stderr):
                raise SystemExit(f"Unexpected result for {source}\n{result.stderr}")
            print(f"{name} rejected as expected")


if __name__ == "__main__":
    main()
