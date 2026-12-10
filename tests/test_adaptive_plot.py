"""Regression checks for section-20 experiment data and SVGs."""
import contextlib
import csv
import io
import math
from pathlib import Path
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "demos"))
import plot_adaptive

SVG = "{http://www.w3.org/2000/svg}"


class AdaptiveFigureTests(unittest.TestCase):
    def test_saved_data_proves_endpoint_targets_and_complete_chemical_runs(self):
        data = ROOT / "demos" / "adaptive_results"
        summary = plot_adaptive.read_rows(data / "arenstorf_summary.csv")
        for method in ("bs32", "rk4"):
            successful = [r for r in summary if r["method"] == method and r["status"] == "ok"
                          and float(r["position_error_km"]) < 1]
            self.assertTrue(successful, method)
        chemical = plot_adaptive.read_rows(data / "oregonator_summary.csv")
        self.assertEqual({r["method"] for r in chemical}, {"bs32", "ie_radau2"})
        for row in chemical:
            self.assertEqual(float(row["end_time"]), 300)
            self.assertEqual(row["status"], "ok")
            self.assertGreater(int(row["accepted"]), 0)
            for key in ("c1", "c2", "c3", "c4", "c5"):
                self.assertGreater(float(row[key]), 0)
                self.assertTrue(math.isfinite(float(row[key])))
        steps = {r["method"]: int(r["accepted"]) for r in chemical}
        self.assertGreater(steps["bs32"], steps["ie_radau2"])
        tolerance = plot_adaptive.read_rows(data / "tolerance.csv")
        errors = [float(r["error"]) for r in tolerance]
        self.assertTrue(all(a > b for a, b in zip(errors, errors[1:])))
        proportional = plot_adaptive.read_rows(data / "tolerance_proportional.csv")
        ratios = [float(r["error"])/float(r["tol"]) for r in proportional[1:]]
        self.assertLess(max(ratios)/min(ratios), 1.15)

    def test_generates_valid_nonempty_svg_figures(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            with contextlib.redirect_stdout(io.StringIO()):
                plot_adaptive.generate(ROOT / "demos" / "adaptive_results", output)
            expected = {"adaptive_arenstorf.svg", "adaptive_oregonator.svg",
                        "adaptive_oregonator_steps.svg", "adaptive_tolerance.svg"}
            self.assertEqual({p.name for p in output.iterdir()}, expected)
            for path in output.iterdir():
                root = ET.parse(path).getroot()
                self.assertEqual(root.tag, SVG + "svg")
                self.assertTrue(root.findall(".//" + SVG + "text"))
                self.assertTrue(any(x.get("points", "").strip() for x in root.findall(".//" + SVG + "polyline")))
                self.assertNotIn("nan", path.read_text().lower())
                self.assertNotIn("infinity", path.read_text().lower())

    def test_trajectory_rejects_nonfinite_and_nonpositive_concentrations(self):
        for invalid in ("nan", "inf", "0", "-1"):
            with self.subTest(value=invalid), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "bad.csv"
                path.write_text(f"t,tau,c1\n0,0,1\n1,1,{invalid}\n")
                with self.assertRaises(ValueError):
                    plot_adaptive.trajectory(path, ("c1",), positive=True)

    def test_trajectory_rejects_bad_time_grid(self):
        for row in ("0,1,1", "1,0,1", "1,2,1"):
            with self.subTest(row=row), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "bad.csv"
                path.write_text(f"t,tau,c1\n0,0,1\n{row}\n")
                with self.assertRaises(ValueError):
                    plot_adaptive.trajectory(path, ("c1",), positive=True)


if __name__ == "__main__":
    unittest.main()
