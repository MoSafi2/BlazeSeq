"""Regression tests for the comparison harness. No native dependencies."""

import io
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "benchmark/alignments/suite")
)

import bench
import datasets
import differential as diff
import profile_bam
import profile_scan
import report
import validation_matrix as matrix

ROW = b"q\t0\tref\t1\t30\t1M4N1M\t=\t10\t-5\tAC\t!!\tNM:i:1\tXB:B:s,-1,2\n"


class Records(unittest.TestCase):
    def compare_rows(self, expected, actual):
        return diff.compare(
            {"htslib": io.BytesIO(expected), "dump": io.BytesIO(actual)}
        )

    def test_normalization(self):
        other = ROW.replace(b"\t=\t", b"\tref\t").replace(
            b"NM:i:1\tXB:B:s,-1,2", b"XB:B:s,-1,2\tNM:i:1"
        )
        self.assertEqual(
            self.compare_rows(ROW, other), dict(records=1, tags=2, references=0)
        )

    def test_tlen(self):
        encoded = b"-2147483648\t" + ROW.replace(b"-5", b"0")
        self.assertEqual(diff.record(encoded, "noodles")["TLEN"], b"-2147483648")

    def test_field_difference(self):
        for before, after, key in [
            (b"AC", b"AG", "SEQ"),
            (b"!!", b"!#", "QUAL"),
            (b"1M4N", b"1M4D", "CIGAR"),
            (b"-1,2", b"-1,3", "tags"),
            (b"B:s", b"B:i", "tags"),
            (b"NM:i:1", b"NM:i:2", "tags"),
        ]:
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                self.compare_rows(ROW, ROW.replace(before, after))

    def test_duplicate_and_short_read(self):
        for actual in [b"", ROW + ROW]:
            with self.assertRaisesRegex(ValueError, "EOF"):
                self.compare_rows(ROW, actual)

    def test_pileup(self):
        a = b"0 1 a 0 65 0 0 0 1 1\n"
        b = b"0 1 b -1 0 255 1 0 0 0\n"
        self.assertEqual(diff.compare_pileup({"htslib": [a, b], "blaze": [a, b]}), 2)
        for actual in ([a], [b, a], [a, b, b], [a, a]):
            with self.assertRaisesRegex(ValueError, "pileup entry"):
                diff.compare_pileup({"htslib": [a, b], "blaze": actual})

    def test_dictionary_order(self):
        a, b = b"@SQ\tSN:a\tLN:5\n", b"@SQ\tSN:b\tLN:5\n"
        with self.assertRaisesRegex(ValueError, "SN"):
            self.compare_rows(a + b, b + a)

    def test_overlap(self):
        row = diff.record(ROW, "htslib")
        self.assertTrue(diff.overlaps(row, ("ref", 4, 5)))
        self.assertFalse(diff.overlaps(row, ("ref", 6, 7)))
        row["CIGAR"] = b"2I"
        self.assertTrue(diff.overlaps(row, ("ref", 0, 1)))
        self.assertFalse(diff.overlaps(row, ("ref", 1, 2)))

    def test_generator(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "seed.sam"
            datasets.generate(path, 10, 7, 23, True)
            data = path.read_bytes()
            datasets.generate(path, 10, 7, 23, True)
            self.assertEqual(path.read_bytes(), data)
            self.assertEqual(self.compare_rows(data, data)["tags"], 120)


class Validation(unittest.TestCase):
    def test_deferred_boundaries(self):
        results = {
            driver: "reject"
            if driver[0] == "blaze" and driver[1] not in {"scan", "encoded"}
            else "read"
            for driver in matrix.DRIVERS
        }
        matrix.check("bam", "bad_tail", results)
        for driver in matrix.DRIVERS:
            with self.subTest(driver=driver):
                changed = dict(results)
                changed[driver] = "read" if results[driver] == "reject" else "reject"
                if driver[0] == "blaze" or driver == ("noodles", "scan"):
                    with self.assertRaises(ValueError):
                        matrix.check("bam", "bad_tail", changed)
                else:
                    matrix.check("bam", "bad_tail", changed)

    def test_bam_reference_boundary(self):
        results = dict.fromkeys(matrix.DRIVERS, "read")
        for mode in ("access", "validate-encoded", "full"):
            results["blaze", mode] = "reject"
        results["htslib", "scan"] = "reject"
        matrix.check("bam", "ref_past_dictionary", results)
        for driver in matrix.DRIVERS:
            if driver[0] == "blaze":
                changed = dict(results)
                changed[driver] = "read" if results[driver] == "reject" else "reject"
                with self.assertRaises(ValueError):
                    matrix.check("bam", "ref_past_dictionary", changed)
        with self.assertRaises(ValueError):
            matrix.check(
                "bam", "ref_past_dictionary", {**results, ("noodles", "scan"): "reject"}
            )

    def test_full_peer_floor(self):
        results = dict.fromkeys(matrix.DRIVERS, "read")
        matrix.check("bam", "zero_length_op", results)
        for driver in [("noodles", "access"), ("noodles", "full"), ("htslib", "aux")]:
            with self.subTest(driver=driver), self.assertRaises(ValueError):
                matrix.check("bam", "zero_length_op", {**results, driver: "reject"})


class Reports(unittest.TestCase):
    def test_stage_totals(self):
        rows = {k: dict(records=3, total=5) for k in profile_bam.STAGES}
        rows["scan"]["total"] = 0
        rows["full"]["total"] = 20
        oracle = dict(records=3, total=20)
        profile_bam.validate(rows, oracle)
        for key in rows:
            with self.subTest(stage=key), self.assertRaises(ValueError):
                bad = dict(records=3, total=1 if key == "scan" else 0)
                profile_bam.validate({**rows, key: bad}, oracle)
        with self.assertRaises(ValueError):
            profile_bam.validate(rows, dict(records=4, total=20))

    def test_scan_stage_totals(self):
        expected = {
            "idle": (0, 0),
            "header": (0, 2),
            "bgzf": (0, 130),
            "inflate": (0, 130),
            "frame": (3, 130),
            "scan": (3, 0),
            "full": (3, 25),
        }
        rows = {}
        for reader, mode in profile_scan.CASES:
            records, total = expected[mode]
            rows[reader, mode] = dict(records=records, total=total)
        self.assertEqual(profile_scan.validate(rows), expected)
        rows["blaze", "idle"] = dict(records=0, total=0)
        for key, row in rows.items():
            for field in ("records", "total"):
                with self.subTest(case=key, field=field), self.assertRaises(ValueError):
                    bad = dict(row)
                    bad[field] += 1
                    profile_scan.validate({**rows, key: bad})

    def test_summary(self):
        trials = [
            dict(
                path="p",
                mode="full",
                workers=1,
                reader="blaze",
                seconds=t,
                cpu_seconds=t,
                rss_mib=2,
                records_s=6 / t,
                input_mib_s=10 / t,
            )
            for t in (1, 2, 9)
        ]
        (row,) = bench.summarize(trials)
        self.assertEqual(row["seconds"], 2)
        self.assertEqual(row["mad_seconds"], 1)
        base = dict(
            cpu="CPU", cpus=[1], platform="Linux", hashes={"p": "abc"}, summary=[row]
        )
        candidate = dict(base, summary=[dict(row, seconds=3)])
        self.assertEqual(list(report.compare(base, candidate))[0][2], 50)
        for changed in [dict(hashes={"p": "bad"}), dict(cpus=[1, 2])]:
            with self.assertRaises(ValueError):
                list(report.compare(base, dict(candidate, **changed)))
