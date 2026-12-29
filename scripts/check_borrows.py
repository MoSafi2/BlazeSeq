"""Require a working compiler and a specific primary error for each fixture."""
from pathlib import Path
import subprocess
import tempfile

EXPECTED = {
    "bare_reader": "does not implement the '__iter__' method",
    "attribute_stale": "use of invalidated interior reference",
    "fasta_stale": "use of invalidated interior reference",
    "delimited_stale": "use of invalidated interior reference",
    "delimited_record_stale": "use of invalidated interior reference",
    "device_download": "has no attribute 'copy_to_host'",
    "device_records": "has no attribute 'to_records'",
    "device_element": "invalid call to 'bytes'",
    "device_mismatch": "invalid call to 'read_into'",
    "device_quality_encoding": "'Qual' has no free parameters",
    "device_missing": "has no attribute 'sequence_buffer'",
    "device_reader_borrow": "use of invalidated interior reference",
    "packed_stale": "use of invalidated interior reference",
    "unscoped_writer": "has no attribute 'write'",
    "bam_stale": "use of invalidated interior reference",
    "bam_numbered_stale": "use of invalidated interior reference",
    "bam_encoded_batch_stale": "use of invalidated interior reference",
    "bam_transport_stale": "use of invalidated interior reference",
    "sam_batch_refill_stale": "use of invalidated interior reference",
    "decoded_batch_clear_stale": "use of invalidated interior reference",
    "bam_decoded_batch_stale": "use of invalidated interior reference",
    "bam_batch_array_stale": "use of invalidated interior reference",
    "bam_batch_transfer": "cannot be implicitly copied",
    "bam_raw_query": "no matching method in call to 'query'",
    "sam_plain_seek": "invalid call to 'seek'",
    "bgzf_forward_seek": "invalid call to 'seek'",
    "bgzf_invalid_backend": "no matching function in initialization",
    "bam_query_stale": "use of invalidated interior reference",
    "sam_query_stale": "use of invalidated interior reference",
    "sam_query_iterator_stale": "use of invalidated interior reference",
    "sam_plan_stale": "use of invalidated interior reference",
    "sam_gzip_query": "no matching method in call to 'query'",
    "sam_plain_build": "no matching function in call to 'build'",
    "bam_plan_stale": "use of invalidated interior reference",
    "bam_query_iterator_stale": "use of invalidated interior reference",
    "alignment_self_replace": "aliasing values passed mutably",
    "sam_stale": "use of invalidated interior reference",
    "sam_implicit_replace": "use of invalidated interior reference",
    "sam_replace": "use of invalidated interior reference",
    "sam_array_replace": "use of invalidated interior reference",
    "bam_array_stale": "use of invalidated interior reference",
    "decoded_array_replace": "use of invalidated interior reference",
    "decoded_tag_name_replace": "use of invalidated interior reference",
    "decoded_tag_text_replace": "use of invalidated interior reference",
    "decoded_sequence_replace": "use of invalidated interior reference",
    "generic_decoded_stale": "use of invalidated interior reference",
    "mm_quality": "no matching function in call to 'parse_base_modifications'",
    "mm_orientation": "no matching function in call to 'parse_base_modifications'",
    "program_leaf_stale": "use of invalidated interior reference",
    "sam_cigar_replace": "use of invalidated interior reference",
    "bam_cigar_stale": "use of invalidated interior reference",
    "bam_score_cursor_stale": "use of invalidated interior reference",
    "bam_op_cursor_replace": "use of invalidated interior reference",
    "bam_record_format": "no matching method in call to 'read_into'",
    "projection_stale": "use of invalidated interior reference",
    "pileup_column_stale": "use of invalidated interior reference",
    "pileup_entry_stale": "use of invalidated interior reference",
    "sam_header_stale": "use of invalidated interior reference",
    "raw_header_stale": "use of invalidated interior reference",
    "reference_iterator_stale": "use of invalidated interior reference",
    "bam_header_stale": "use of invalidated interior reference",
    "batch_index_clear": "use of invalidated interior reference",
    "device_projection_encoding": "function instantiation failed",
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
            if name == "device_projection_encoding" and (
                "Sequence encoding mismatch" not in result.stderr
            ):
                raise SystemExit(f"Missing encoding constraint for {source}\n{result.stderr}")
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
