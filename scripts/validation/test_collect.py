#!/usr/bin/env python3
"""Unit tests for scripts/validation/collect.py."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import collect  # noqa: E402


class CollectTests(unittest.TestCase):
    def test_merge_supersedes_provenance_placeholders(self) -> None:
        existing = [
            {
                "ficha": "F71",
                "observable": "bounds_matrix_max_abs",
                "reference": {"tool": "RDKit 2026.09.1"},
                "metric": "max_abs",
                "value": None,
                "tolerance": 0.35,
                "pass": None,
                "n_cases": 29,
                "level": "L2",
                "status": "tracked",
            }
        ]
        target = [
            {
                "ficha": "F71",
                "observable": "bounds_topo_1_max_abs",
                "metric": "max_abs",
                "value": 0.025,
                "tolerance": 0.03,
                "pass": True,
                "n_cases": 100,
                "level": "L2",
            }
        ]
        merged = collect.merge_rows(existing, target)
        self.assertEqual(len(merged), 1)
        self.assertEqual(merged[0]["observable"], "bounds_topo_1_max_abs")
        self.assertEqual(merged[0]["reference"]["tool"], "RDKit 2026.09.1")
        self.assertTrue(merged[0]["pass"])

    def test_compute_metrics_splits_core_and_experimental(self) -> None:
        rows = [
            {"ficha": "F16", "observable": "uff", "value": 0.002, "pass": True, "level": "L2"},
            {"ficha": "F21", "observable": "charges", "value": 0.004, "pass": True, "level": "L2"},
            {"ficha": "F103", "observable": "qmmm", "value": 4.2, "pass": None, "level": "L3", "status": "gap"},
            {"ficha": "F104", "observable": "mp2", "value": 0.0, "pass": False, "level": "L3"},
        ]
        m = collect.compute_metrics(rows)
        self.assertEqual(m["core"]["total"], 2)
        self.assertEqual(m["core"]["passed"], 2)
        self.assertEqual(m["core"]["gaps"], 0)
        self.assertEqual(m["core"]["failed"], 0)
        self.assertAlmostEqual(m["core"]["mae"], 0.003, places=12)
        self.assertAlmostEqual(m["core"]["max_error"], 0.004, places=12)
        self.assertAlmostEqual(m["core"]["pass_rate_pct"], 100.0, places=12)

        self.assertEqual(m["experimental"]["total"], 2)
        self.assertEqual(m["experimental"]["gaps"], 1)
        self.assertEqual(m["experimental"]["failed"], 1)
        self.assertEqual(m["overall"]["total"], 4)

    def test_render_error_report_is_deterministic_and_includes_campaign(self) -> None:
        rows = [
            {"ficha": "F16", "observable": "uff", "value": 0.001, "pass": True, "level": "L2"},
            {
                "ficha": "F103",
                "observable": "qmmm_gap",
                "value": 4.2,
                "tolerance": 0.1,
                "pass": None,
                "level": "L3",
                "notes": "needs polarization",
            },
        ]
        with tempfile.TemporaryDirectory() as tmp:
            camp_path = Path(tmp) / "campaign.json"
            camp_path.write_text(
                json.dumps(
                    {
                        "summary": {
                            "pm3_dhf": {"n": 75, "mae": 4.43, "rmse": 6.51, "max_abs": 32.05},
                            "geometry_bonds": {"n": 20, "mae": 0.0131, "rmse": 0.0167, "max_abs": 0.0291},
                        }
                    }
                ),
                encoding="utf-8",
            )
            r1 = collect.render_error_report(rows, camp_path)
            r2 = collect.render_error_report(rows, camp_path)
        self.assertEqual(r1, r2)
        self.assertIn("Core (`Stable`, F01–F99)", r1)
        self.assertIn("100.0%", r1)
        self.assertIn("qmmm_gap", r1)
        self.assertIn("4.43", r1)
        self.assertIn("0.0131", r1)


if __name__ == "__main__":
    unittest.main()
