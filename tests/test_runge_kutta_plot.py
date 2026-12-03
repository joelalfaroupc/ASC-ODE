"""Standard-library regression tests for the section-19 report figures."""
import contextlib
import csv
import io
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "demos"))
import plot_runge_kutta

SVG = "{http://www.w3.org/2000/svg}"


class RungeKuttaSeriesTests(unittest.TestCase):
    def test_preserves_finite_divergent_rc_error_and_sorts_steps(self):
        rows = [
            {"method": "rk4", "tau": "0.001", "max_error": "1e250", "status": "ok"},
            {"method": "rk4", "tau": "0.00001", "max_error": "0.0002", "status": "ok"},
            {"method": "rk4", "tau": "0.01", "max_error": "nan", "status": "newton_failed"},
        ]
        curves = plot_runge_kutta.series(rows, ("rk4",), "tau", "max_error",
                                        lambda row: row["status"] == "ok")
        self.assertEqual(len(curves), 1)
        self.assertEqual(curves[0].x, [0.00001, 0.001])
        self.assertEqual(curves[0].y, [0.0002, 1e250])

    def test_omits_only_exact_zero_error_from_logarithmic_series(self):
        rows = [
            {"method": "gauss3", "tau": "0.01", "error": "0"},
            {"method": "gauss3", "tau": "0.02", "error": "1e-250"},
            {"method": "gauss3", "tau": "0.03", "error": "2e-12"},
        ]
        curves = plot_runge_kutta.series(rows, ("gauss3",), "tau", "error")
        self.assertEqual(curves[0].x, [0.02, 0.03])
        self.assertEqual(curves[0].y, [1e-250, 2e-12])

    def test_rejects_nonfinite_successful_measurements(self):
        for error_key in ("error", "final_error", "max_error"):
            for invalid in ("nan", "inf", "-inf"):
                with self.subTest(error_key=error_key, invalid=invalid):
                    rows = [{"method": "rk4", "tau": "0.01", error_key: invalid}]
                    with self.assertRaises(ValueError):
                        plot_runge_kutta.series(rows, ("rk4",), "tau", error_key)

    def test_rejects_nonpositive_or_nonfinite_steps(self):
        for invalid in ("0", "-0.01", "nan", "inf", "-inf"):
            with self.subTest(tau=invalid):
                rows = [{"method": "rk4", "tau": invalid, "error": "0.01"}]
                with self.assertRaises(ValueError):
                    plot_runge_kutta.series(rows, ("rk4",), "tau", "error")

    def test_rejects_negative_errors_instead_of_hiding_them(self):
        rows = [{"method": "rk4", "tau": "0.01", "error": "-0.001"}]
        with self.assertRaises(ValueError):
            plot_runge_kutta.series(rows, ("rk4",), "tau", "error")


class RungeKuttaFigureTests(unittest.TestCase):
    def test_generates_four_valid_nonempty_svg_figures_from_saved_results(self):
        expected = {"rk_convergence.svg", "rk_massspring_accuracy.svg",
                    "rk_massspring_energy.svg", "rk_rc_accuracy.svg"}
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "figures"
            with contextlib.redirect_stdout(io.StringIO()):
                plot_runge_kutta.generate(ROOT / "demos" / "rk_results", output)
            self.assertEqual({path.name for path in output.iterdir()}, expected)
            for path in output.iterdir():
                with self.subTest(figure=path.name):
                    root = ET.parse(path).getroot()
                    self.assertEqual(root.tag, SVG + "svg")
                    self.assertTrue(root.findall(".//" + SVG + "text"))
                    curves = root.findall(".//" + SVG + "polyline")
                    paths = root.findall(".//" + SVG + "path")
                    self.assertTrue(any(element.get("points", "").strip() for element in curves)
                                    or any(element.get("d", "").strip() for element in paths))
                    self.assertNotIn("nan", path.read_text().lower())
                    self.assertNotIn("infinity", path.read_text().lower())

    def test_rejects_corrupt_successful_csv_rows(self):
        cases = (("convergence.csv", "error", "nan"),
                 ("convergence.csv", "tau", "0"),
                 ("massspring.csv", "final_error", "inf"),
                 ("massspring.csv", "tau", "-0.1"),
                 ("massspring.csv", "energy_ratio", "nan"))
        for filename, field, invalid in cases:
            with self.subTest(filename=filename, field=field, invalid=invalid):
                with tempfile.TemporaryDirectory() as directory:
                    temporary = Path(directory)
                    data = temporary / "data"
                    shutil.copytree(ROOT / "demos" / "rk_results", data)
                    path = data / filename
                    with path.open(newline="", encoding="utf-8") as source:
                        reader = csv.DictReader(source)
                        fields = reader.fieldnames
                        rows = list(reader)
                    # Use the long-time mass-spring rows shown in the figures.
                    row = next(row for row in rows
                               if filename != "massspring.csv" or float(row["end_time"]) > 100)
                    row[field] = invalid
                    with path.open("w", newline="", encoding="utf-8") as target:
                        writer = csv.DictWriter(target, fields)
                        writer.writeheader()
                        writer.writerows(rows)
                    with self.assertRaises(ValueError), contextlib.redirect_stdout(io.StringIO()):
                        plot_runge_kutta.generate(data, temporary / "figures")


if __name__ == "__main__":
    unittest.main()
