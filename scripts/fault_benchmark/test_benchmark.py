import tempfile
import unittest
from pathlib import Path

from experiments import grid, scenarios
from faults import (
    SLICE,
    STRIPE,
    Edit,
    Layout,
    affected,
    mutate,
    plan,
    recoverable_fraction,
)
from records import compare, silent
from run import summarize


def fq(name, seq="A", qual="!", plus="+"):
    return f"@{name}\n{seq}\n{plus}\n{qual}\n".encode()


class Comparison(unittest.TestCase):
    def check(self, reference, recovered, **expected):
        with tempfile.TemporaryDirectory() as tmp:
            original = Path(tmp) / "reference"
            output = Path(tmp) / "output"
            original.write_bytes(reference)
            output.write_bytes(recovered)
            result = compare(original, output)
            for field, value in expected.items():
                self.assertEqual(result[field], value, result)

    def test_duplicate_names_missing_and_order(self):
        a, b, c = fq("x 1"), fq("x 1", "G"), fq("x 2")
        self.check(
            a + b + a + c,
            b + a + c,
            correct_reads=3,
            reordered_reads=0,
            missing_reads=1,
        )
        self.check(
            a + b + a + c,
            c + a + b + a,
            correct_reads=3,
            reordered_reads=1,
            missing_reads=0,
        )
        self.check(
            a + b + c,
            a + a + fq("x 1", "T") + fq("x 3"),
            correct_reads=1,
            incorrect_reads=2,
            duplicate_reads=1,
            missing_reads=1,
            unexpected_reads=1,
        )
        self.check(a + b, fq("x 1", "G", "?") + b, incorrect_reads=1, correct_reads=1)

    def test_plus_and_incomplete(self):
        a = fq("x")
        self.check(a, fq("x", plus="+anything"), records_match=1)
        self.check(a, a + b"@truncated\nA\n", records_match=0, malformed_records=1)
        self.check(a, b"", missing_reads=1, correct_reads=0, records_match=0)

    def test_incorrect_rate_uses_output_denominator(self):
        self.check(fq("x") * 3, fq("x") + fq("x", "G"), incorrect_read_rate=0.5)
        self.check(fq("x"), b"", incorrect_read_rate=None)
        self.check(b"", b"", read_recovery_rate=None)

    def test_silent(self):
        self.assertTrue(silent("ok", 0, None))
        self.assertFalse(silent("failed", 0, None))
        self.assertTrue(silent("failed", 0, 0))
        self.assertFalse(silent("ok", 1, 1))


class Damage(unittest.TestCase):
    def setUp(self):
        self.layout = Layout(STRIPE + 75, 2, [(36, 200), (200, STRIPE + 55)])

    def test_boundaries(self):
        self.assertEqual(
            list(scenarios({"stripe": ["p-1", "p", "p+1"]}, 2)),
            [("stripe", "1"), ("stripe", "2"), ("stripe", "3")],
        )
        for n in (1, 2, 3):
            edits = plan(self.layout, "stripe", str(n), 12)
            self.assertEqual(len(edits), n)
            self.assertEqual(len(affected(self.layout, edits)[1]), 1)
            self.assertEqual(
                len(
                    {e.start // SLICE for e in edits if e.start < self.layout.protected}
                ),
                n,
            )

    def test_mixed_stripes_and_false_header(self):
        layout = Layout(2 * STRIPE + 20, 2, [(36, STRIPE), (STRIPE, 2 * STRIPE)])
        edits = plan(layout, "mixed", "2", 42)
        self.assertEqual(affected(layout, edits), ([0, 1], [0, 1]))
        self.assertEqual(len(edits), 4)
        fake = plan(layout, "false-header", "1", 42)
        self.assertEqual(len(affected(layout, fake)[0]), 1)

    def test_weighted_bound_uses_physical_slices(self):
        layout = Layout(
            2 * STRIPE + 20, 2, [(36, STRIPE), (STRIPE, 2 * STRIPE)], [5, 2]
        )
        edits = plan(layout, "mixed", "2", 42)
        self.assertEqual(recoverable_fraction(layout, "mixed", "2", edits), 2 / 7)
        self.assertEqual(recoverable_fraction(layout, "bit", "4", edits), 2 / 7)
        # Two nearby edits consume only one parity slot.
        edits[2] = Edit(SLICE + 200, SLICE + 201)
        self.assertEqual(recoverable_fraction(layout, "bit", "4", edits), 1.0)
        cut = [Edit(STRIPE, layout.size, 0)]
        self.assertEqual(recoverable_fraction(layout, "truncate", "0.5", cut), 5 / 7)

    def test_metadata(self):
        for kind in ("table", "locator"):
            both = plan(self.layout, "metadata", kind + "-both", 42)
            self.assertEqual(len(both), 2)
            self.assertGreaterEqual(both[1].start - both[0].end, SLICE)
            for copy in ("primary", "redundant"):
                self.assertIn(
                    plan(self.layout, "metadata", kind + "-" + copy, 42)[0], both
                )
            self.assertEqual(len(affected(self.layout, both)[1]), int(kind == "table"))

    def test_reproducible_and_reversible(self):
        with tempfile.TemporaryDirectory() as tmp:
            good = Path(tmp) / "good"
            bad = Path(tmp) / "bad"
            data = bytes(self.layout.size)
            good.write_bytes(data)
            bad.write_bytes(data)
            for model, level in (
                ("bit", "20"),
                ("distributed", "3x100"),
                ("burst", "100"),
                ("block", "2"),
                ("truncate", "0.5"),
                ("metadata", "header"),
            ):
                changes = plan(self.layout, model, level, 567)
                self.assertEqual(changes, plan(self.layout, model, level, 567))
                if model == "bit":
                    self.assertTrue(
                        all(e.mask in [1 << i for i in range(8)] for e in changes)
                    )
                if model == "distributed":
                    self.assertTrue(
                        all(a.end < b.start for a, b in zip(changes, changes[1:]))
                    )
                if model == "block":
                    self.assertEqual(affected(self.layout, changes), ([0, 1], [0, 1]))
                with mutate(good, bad, changes):
                    self.assertNotEqual(bad.read_bytes(), data)
                    if model == "truncate":
                        self.assertEqual(bad.stat().st_size, len(data) // 2)
                self.assertEqual(good.read_bytes(), data)
                self.assertEqual(bad.read_bytes(), data)


class Reporting(unittest.TestCase):
    def test_relative_boundaries_keep_their_order_without_zero_edit(self):
        rows = [
            dict(
                corruption_model="stripe",
                corruption_severity=str(n),
                ecc_parity=p,
                exact=int(n <= p),
            )
            for p in (1, 2, 8, 16)
            for n in (p - 1, p, p + 1)
            if n
        ]
        _, labels, columns, cells = grid(rows, "exact")
        self.assertEqual(labels, ["p = 1", "p = 2", "p = 8", "p = 16"])
        self.assertEqual(columns, ["p −1", "p", "p +1"])
        self.assertNotIn(("p = 1", "p −1"), cells)
        self.assertEqual(cells["p = 2", "p −1"], [1])
        self.assertEqual(cells["p = 2", "p +1"], [0])

    def test_summary(self):
        common = dict(
            dataset="a",
            ecc_parity=2,
            corruption_model="bit",
            corruption_severity="1",
            recovery_method="direct",
            ecc_overhead=0.1,
            damage_detected=1,
            full_archive_recovery=None,
            missing_read_rate=0,
            incorrect_read_rate=0,
            silent_corruption=0,
            runtime_seconds=1,
        )
        stats = summarize(
            [dict(common, full_fastq_recovery=i, read_recovery_rate=i) for i in (0, 1)]
        )
        self.assertEqual(stats[0]["full_fastq_recovery_rate"], 0.5)
        self.assertIsNone(stats[0]["full_archive_recovery_rate"])
        self.assertAlmostEqual(stats[0]["read_recovery_rate_se"], 0.5)


class Integration(unittest.TestCase):
    def test_tiny_archive_and_resume(self):
        import csv
        import gzip
        import subprocess
        import sys

        from run import ROOT

        with tempfile.TemporaryDirectory() as work:
            path = Path(work)
            source = path / "tiny.fastq.gz"
            original = gzip.compress(fq("a 1") + fq("a 1", "C") + fq("a 2"))
            source.write_bytes(original)
            out = path / "test"
            cmd = [
                sys.executable,
                "-B",
                str(ROOT / "scripts/fault_benchmark/run.py"),
                "--mode",
                "full",
                "--input",
                str(source),
                "--out",
                str(out),
                "--tmp",
                str(path),
                "--parity",
                "2",
                "--trials",
                "1",
                "--models",
                "stripe",
                "block",
                "truncate",
                "--severity",
                "truncate=0.1",
            ]
            subprocess.run(cmd, check=True, capture_output=True)
            self.assertEqual(original, source.read_bytes())
            self.assertTrue((out / "skipped.tsv").exists())
            with (out / "trials.tsv").open() as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            salvage = [r for r in rows if r["recovery_method"] == "salvage"]
            self.assertEqual(len(salvage), 6)
            self.assertTrue(all(int(r["peak_rss_kib"]) > 0 for r in rows))
            self.assertTrue(all(r["incorrect_reads"] == "0" for r in salvage))
            boundaries = {
                r["corruption_severity"]: r["full_archive_recovery"]
                for r in rows
                if r["corruption_model"] == "stripe"
                and r["recovery_method"] == "audit_repair"
            }
            self.assertEqual(boundaries, {"1": "1", "2": "1", "3": "0"})
            first = (out / "trials.tsv").read_bytes()
            report = (out / "index.html").read_text()
            self.assertIn("salvage 完整恢复", report)
            self.assertIn("检出 5/5", report)
            self.assertIn("上限内修复 2/2，超限修复 0/1", report)
            self.assertNotIn("元数据冗余", report)
            figures = out / "figures" / source.name
            for ext in ("pdf", "png", "svg"):
                for name in ("stripe/exact", "damage/direct-reads"):
                    self.assertTrue((figures / f"{name}.{ext}").is_file())
            svg = (figures / "stripe/exact.svg").read_text()
            self.assertIn("<text", svg)
            self.assertIn("1/1", svg)
            self.assertIn("0/1", svg)
            log = subprocess.run(cmd + ["--resume"], capture_output=True, check=True)
            self.assertNotIn(b"pending", log.stdout)
            self.assertEqual(first, (out / "trials.tsv").read_bytes())
            self.assertNotEqual(
                subprocess.run(
                    cmd + ["--resume", "--seed", "2"], capture_output=True
                ).returncode,
                0,
            )
            self.assertEqual(original, source.read_bytes())
