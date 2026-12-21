"""Regression tests for the documentation gates and release transition."""

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from reference import missing, verify_coverage
from verify import check_site
from versions import revisions, verify_bundle
from check_examples import check, SAMPLE


class HandbookTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_fragment_and_nested_base(self):
        index = self.root / "index.html"
        for href in ["#missing", "/BlazeSeq/", "missing.png"]:
            index.write_text(f'<a href="{href}">test</a>')
            with self.assertRaisesRegex(ValueError, "broken links"):
                check_site(self.root, "/BlazeSeq/dev")
        index.write_text('<a href="#good" id="good">test</a>')
        check_site(self.root, "/BlazeSeq/dev")

    def test_new_symbol_cannot_trade_places_with_an_old_gap(self):
        previous = {"blazeseq": ["struct Existing"]}
        with patch("reference.BASELINE", self.root / "coverage.json"):
            verify_coverage(previous, True)
            verify_coverage(previous, False)
            decl = {
                "name": "blazeseq",
                "summary": "Package",
                "structs": [{"name": "New", "signature": "struct New"}],
            }
            with self.assertRaisesRegex(ValueError, "struct New"):
                verify_coverage(missing(decl), False)

    def test_incorrect_example_output(self):
        with self.assertRaisesRegex(RuntimeError, "checked_fastq"):
            check("checked_fastq.mojo", SAMPLE, expected="wrong output")

    def test_release_transition(self):
        old = dict(tag_name="v0.4", draft=False, prerelease=False)
        release = dict(old, tag_name="v0.5")
        initial = [old, dict(release, draft=True), dict(release, prerelease=True)]

        def resolve(tag):
            self.assertEqual(tag, "v0.5")
            return "a" * 40

        preview = revisions(initial, "b" * 40, resolve)
        self.assertEqual(preview["stable"], preview["development"])
        latest = revisions(initial + [release], "c" * 40, resolve)
        self.assertEqual(latest["stable"], "a" * 40)
        self.assertEqual(latest["development"], "c" * 40)
        for data in (preview, latest, preview):
            (self.root / "versions.json").write_text(json.dumps(data))
            for key, path in (
                ("stable", self.root),
                ("development", self.root / "dev"),
            ):
                for page in (
                    "index.html",
                    "api/index.html",
                    "overview/index.html",
                    "reading/index.html",
                    "formats/index.html",
                    "device-batches/index.html",
                    "formats/fastq/index.html",
                    "pagefind/pagefind.js",
                ):
                    file = path / page
                    file.parent.mkdir(parents=True, exist_ok=True)
                    file.write_text(data[key])
            verify_bundle(self.root)
        for retired in ("python", "dev/api/python"):
            stale = self.root / retired
            stale.mkdir()
            with self.assertRaisesRegex(ValueError, "Unexpected"):
                verify_bundle(self.root)
            stale.rmdir()
        (self.root / "dev/index.html").unlink()
        with self.assertRaisesRegex(ValueError, "Missing development"):
            verify_bundle(self.root)


if __name__ == "__main__":
    unittest.main()
