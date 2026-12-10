"""Render the section-20 adaptive experiments using the existing SVG engine.

python3 -B demos/plot_adaptive.py --data-dir demos/adaptive_results --output-dir docs/pictures
Only the standard library is required; this does not re-integrate any ODE.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

from plotreport import Panel, Series, write_figure

COLORS = ("#2366bd", "#d35c35", "#368752", "#9656ac", "#b88c25")


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    if not rows:
        raise ValueError(f"Missing rows in {path}")
    return rows


def trajectory(path, fields, positive=False):
    rows = read_rows(path)
    keys = ("t", "tau", *fields)
    values = [{key: float(row[key]) for key in keys} for row in rows]
    if any(not math.isfinite(v) for row in values for v in row.values()):
        raise ValueError(f"Nonfinite data in {path}")
    if values[0]["t"] != 0 or values[0]["tau"] != 0:
        raise ValueError(f"Initial time and step must be zero in {path}")
    if any(b["t"] <= a["t"] or b["tau"] <= 0 or b["tau"] > b["t"]-a["t"]+1e-10
           for a, b in zip(values, values[1:])):
        raise ValueError(f"Invalid time grid in {path}")
    if positive and any(row[key] <= 0 for row in values for key in fields):
        raise ValueError(f"Nonpositive concentration in {path}")
    return values


def generate(data, output):
    output.mkdir(parents=True, exist_ok=True)
    orbit = trajectory(data / "arenstorf.csv", ("x", "y", "vx", "vy"))
    xs, ys = [row["x"] for row in orbit], [row["y"] for row in orbit]
    # A common limit is necessary for a geometrically faithful orbit.
    low, high = min(xs+ys)-0.1, max(xs+ys)+0.1
    panels = [Panel("Arenstorf orbit", "x1", "x2", [Series("BS 3(2)", xs, ys, COLORS[0])],
                    xlim=(low, high), ylim=(low, high), equal=True),
              Panel("Accepted step sizes", "Time", "Time step tau",
                    [Series("BS 3(2)", [r["t"] for r in orbit[1:]], [r["tau"] for r in orbit[1:]], COLORS[1])], logy=True)]
    write_figure(output / "adaptive_arenstorf.svg", "Adaptive Arenstorf orbit",
                 "One period; coordinate unit = 384000 km. Smaller steps resolve close lunar approaches.", panels, columns=2)

    chemical = {name: trajectory(data / f"oregonator_{name}.csv", ("c1", "c2", "c3", "c4", "c5"), True)
                for name in ("bs32", "ie_radau2")}
    panels = []
    for name, title in (("bs32", "Bogacki-Shampine 3(2)"), ("ie_radau2", "Implicit Euler / Radau IIA 2")):
        rows = chemical[name]
        curves = [Series(f"c{i+1}", [r["t"] for r in rows], [r[f"c{i+1}"] for r in rows], color)
                  for i, color in enumerate(COLORS)]
        panels.append(Panel(title, "Time", "Concentration", curves, logy=True))
    write_figure(output / "adaptive_oregonator.svg", "Oregonator: stiff chemical reactions",
                 "All five concentrations; scaled RMS error with atol=1e-14, rtol=1e-6. Trajectories sampled for file size.", panels, columns=1)
    panels = []
    for name, title in (("bs32", "Bogacki-Shampine 3(2)"), ("ie_radau2", "Implicit Euler / Radau IIA 2")):
        rows = chemical[name][1:]
        panels.append(Panel(title, "Time", "Accepted step tau",
                            [Series(name, [r["t"] for r in rows], [r["tau"] for r in rows], COLORS[0])], logy=True))
    write_figure(output / "adaptive_oregonator_steps.svg", "Oregonator accepted step sizes",
                 "The explicit method is stability-limited; every plotted tau is an actual step, not the output sampling interval.", panels, columns=1)

    panels = []
    for filename, title, power in (("tolerance.csv", "BS 3(2), oscillator T=6", 1.5),
                                   ("tolerance_proportional.csv", "Midpoint / Heun, quadratic T=0.5", 1.0)):
        tolerance = read_rows(data / filename)
        points = sorted((float(r["tol"]), float(r["error"])) for r in tolerance)
        if any(not math.isfinite(x) or not math.isfinite(y) or x <= 0 or y <= 0 for x, y in points):
            raise ValueError("Invalid logarithmic tolerance data")
        panels.append(Panel(title, "tol", "Endpoint error",
                            [Series("Measured", [x for x, _ in points], [y for _, y in points], COLORS[0], markers=True),
                             Series(f"Reference slope {power:g}", [points[0][0], points[-1][0]],
                                    [points[0][1], points[0][1]*(points[-1][0]/points[0][0])**power], COLORS[1], dashed=True)],
                            logx=True, logy=True))
    write_figure(output / "adaptive_tolerance.svg", "Tolerance versus endpoint error",
                 "Unscaled acceptance norm(error) <= tau*tol. Propagated order three gives superlinear decay; order two gives linear decay.",
                 panels, columns=1)
    print(f"Wrote adaptive figures to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("demos/adaptive_results"))
    parser.add_argument("--output-dir", type=Path, default=Path("docs/pictures"))
    args = parser.parse_args()
    generate(args.data_dir, args.output_dir)


if __name__ == "__main__":
    main()
