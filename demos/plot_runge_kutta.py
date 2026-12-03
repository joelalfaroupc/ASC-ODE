"""Render section-19 CSV results using the existing standard-library SVG engine.

Usage: python3 -B demos/plot_runge_kutta.py [--data-dir demos/rk_results]
       [--output-dir docs/pictures]
No numerical integration is performed here. Failed RC runs remain in the CSV,
but are not plotted as if they were successful measurements.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from plotreport import Panel, Series, write_figure

GROUPS = (("Explicit", ("rk2", "rk4")),
          ("Gauss-Legendre", ("gauss1", "gauss2", "gauss3")),
          ("Radau IIA", ("radau1", "radau2", "radau3")))
COLORS = ("#2366bd", "#d35c35", "#368752")


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    if not rows:
        raise ValueError(f"Missing rows in {path}")
    return rows


def series(rows, names, xkey, ykey, predicate=lambda row: True):
    curves = []
    for name, color in zip(names, COLORS):
        selected = [row for row in rows if row["method"] == name and predicate(row)]
        points = [(float(row[xkey]), float(row[ykey])) for row in selected]
        if any(not math.isfinite(x) or not math.isfinite(y) or x <= 0 or y < 0 for x, y in points):
            raise ValueError(f"Invalid coordinates for {name}: finite positive steps and nonnegative errors required")
        # Exact zero errors are valid data but have no logarithmic coordinate.
        points = sorted((x, y) for x, y in points if y > 0)
        if not points:
            continue
        curves.append(Series(name, [x for x, _ in points], [y for _, y in points], color, markers=True))
    return curves


def generate(data, output):
    output.mkdir(parents=True, exist_ok=True)
    convergence = read_rows(data / "convergence.csv")
    panels = [Panel(title, "Time step tau", "Endpoint error", series(convergence, names, "tau", "error"),
                    logx=True, logy=True) for title, names in GROUPS]
    write_figure(output / "rk_convergence.svg", "Runge-Kutta convergence and precision limits",
                 "Mass-spring, exact endpoint at T=2pi; N=8 to 16384. Zero errors are omitted only from the logarithmic plot.",
                 panels, columns=1)

    mass = read_rows(data / "massspring.csv")
    panels = []
    for title, names in GROUPS:
        curves = series(mass, names, "tau", "final_error", lambda row: float(row["end_time"]) > 100)
        panels.append(Panel(title, "Time step tau", "Endpoint error", curves, logx=True, logy=True))
    write_figure(output / "rk_massspring_accuracy.svg", "Long-time mass-spring accuracy",
                 "T=40pi, m=k=1; actual steps chosen to land exactly on the endpoint.", panels, columns=1)

    panels = []
    for title, names in GROUPS:
        curves = []
        for name, color in zip(names, COLORS):
            selected = sorted((row for row in mass if row["method"] == name and float(row["end_time"]) > 100),
                              key=lambda row: float(row["tau"]))
            curves.append(Series(name, [float(row["tau"]) for row in selected],
                                 [float(row["energy_ratio"]) for row in selected], color, markers=True))
        curves.append(Series("Exact", [min(curves[0].x), max(curves[0].x)], [1, 1], "#626b75", dashed=True))
        panels.append(Panel(title, "Time step tau", "Final E / initial E", curves))
    write_figure(output / "rk_massspring_energy.svg", "Long-time mass-spring energy",
                 "T=40pi; Gauss methods preserve the quadratic invariant up to solver and roundoff errors.", panels, columns=1)

    rc = read_rows(data / "rc.csv")
    panels = []
    for problem in ("nonstiff", "stiff"):
        for title, names in GROUPS:
            curves = series(rc, names, "tau", "max_error",
                            lambda row: row["problem"] == problem and row["status"] == "ok")
            if not curves:
                raise ValueError(f"No successful RC runs for {problem}/{title}")
            panels.append(Panel(f"{problem}: {title}", "Time step tau", "Maximum voltage error", curves,
                                logx=True, logy=True))
    write_figure(output / "rk_rc_accuracy.svg", "RC circuit: accuracy and stiff stability",
                 "T=0.02; RC=1 or 1e-4. Finite divergent errors are retained; solver failures are listed in the CSV/report.",
                 panels, columns=2)
    print(f"Wrote RK figures to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("demos/rk_results"))
    parser.add_argument("--output-dir", type=Path, default=Path("docs/pictures"))
    args = parser.parse_args()
    generate(args.data_dir, args.output_dir)


if __name__ == "__main__":
    main()
