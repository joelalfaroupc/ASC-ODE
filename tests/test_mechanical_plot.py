"""Regression checks on measured section-21 evidence and generated SVGs."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "demos"))
import plot_mechanical


class MechanicalEvidenceTests(unittest.TestCase):
    def test_all_figures_have_finite_nonempty_curves(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)
            plot_mechanical.generate(ROOT / "demos/mechanical_results", output)
            self.assertEqual(len(list(output.glob("*.svg"))), 5)
            for path in output.glob("*.svg"):
                root = ET.parse(path).getroot()
                svg = "{http://www.w3.org/2000/svg}"
                self.assertTrue(root.findall(".//" + svg + "polyline"))
                self.assertNotIn("nan", path.read_text().lower())

    def test_energy_runs_cover_1000_periods(self):
        rows = plot_mechanical.read(ROOT / "demos/mechanical_results/pendulum_energy.csv")
        for method in ("explicit_euler", "implicit_euler", "crank_nicolson", "verlet"):
            selected = [r for r in rows if r["method"] == method]
            self.assertAlmostEqual(float(selected[-1]["periods"]), 1000, places=6)
            self.assertGreater(float(selected[-1]["t"]), 2000)

    def test_constraints_and_chain_threshold(self):
        for name in ("dae_rho1", "dae_rho08", "rigid_double_pendulum", "spinning_top"):
            rows = plot_mechanical.read(ROOT / f"demos/mechanical_results/{name}.csv")
            self.assertLess(max(float(r["constraint_error"]) for r in rows), 1e-7)
        rows = plot_mechanical.read(ROOT / "demos/mechanical_results/chain_stability.csv")
        for row in rows:
            if float(row["ratio"]) < 1:
                self.assertEqual(row["status"], "bounded")
            if float(row["ratio"]) > 1:
                self.assertEqual(row["status"], "unstable")

    def test_nonfinite_measurements_fail_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "corrupt.csv"
            path.write_text("t,energy\n0,nan\n")
            with self.assertRaises(ValueError):
                plot_mechanical.read(path)


if __name__ == "__main__":
    unittest.main()
