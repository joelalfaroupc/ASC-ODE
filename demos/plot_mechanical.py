"""Generate section-21 figures from reproducible mechanical CSV results."""
import argparse
import csv
import math
from pathlib import Path
from plotreport import Panel, Series, write_figure

COLORS = ("#2366bd", "#d35c35", "#368752", "#805ca6")


def read(path):
    with path.open(newline="", encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    if not rows:
        raise ValueError(f"No measurements in {path}")
    for row in rows:
        for key, value in row.items():
            if key not in ("method", "status") and not math.isfinite(float(value)):
                raise ValueError(f"Nonfinite {key} in {path}")
    return rows


def curve(rows, x, y, label, color):
    return Series(label, [float(r[x]) for r in rows], [float(r[y]) for r in rows], color)


def generate(data, output):
    output.mkdir(parents=True, exist_ok=True)
    energy = read(data / "pendulum_energy.csv")
    names = ("explicit_euler", "implicit_euler", "crank_nicolson", "verlet")
    panels = []
    for name, color in zip(names, COLORS):
        selected = [r for r in energy if r["method"] == name]
        if not selected:
            raise ValueError(f"Missing method {name}")
        panels.append(Panel(name, "Nonlinear pendulum periods", "E / E(0)",
                            [curve(selected, "periods", "energy_ratio", name, color)]))
    write_figure(output / "mechanical_energy.svg", "Pendulum energy over 1000 periods",
                 "Amplitude 0.5 rad; 100 steps per nonlinear period; independent vertical axes.", panels)

    dae = [read(data / f"dae_{suffix}.csv") for suffix in ("rho1", "rho08")]
    panels = []
    for key, ylabel in (("constraint_value", "Signed squared-distance residual c(x)"), ("lambda", "Lagrange multiplier")):
        panels.append(Panel(ylabel, "Time t", ylabel,
                            [curve(rows, "t", key, name, color)
                             for rows, name, color in zip(dae, ("rho=1", "rho=0.8"), COLORS)]))
    write_figure(output / "mechanical_constraints.svg", "Constrained pendulum: damping and multipliers",
                 "Identical consistent initial conditions; step=0.005, full endpoint force-weighted alpha variant.", panels)

    panels = []
    for name, title in (("spring_chain", "Spring chain"), ("rigid_double_pendulum", "Rigid double pendulum"),
                        ("crane", "Triangulated crane boom"), ("spinning_top", "Three-mass spinning top")):
        rows = read(data / f"{name}.csv")
        panels.append(Panel(title, "Time t", "Energy",
                            [curve(rows, "t", "energy", title, COLORS[0])]))
    write_figure(output / "mechanical_structures.svg", "Mechanical structure experiments",
                 "CSV files also contain all mass trajectories, constraints and vertical angular momentum.", panels)
    rows = read(data / "chain_stability.csv")
    write_figure(output / "mechanical_stability.svg", "Verlet: highest chain eigenmode stability",
                 "Six unit masses, spring stiffness100; 3000 steps or stop at displacement-energy ratio1e6.",
                 [Panel("Threshold scan", "tau / critical tau", "Maximum displacement-energy ratio",
                        [curve(rows, "ratio", "max_energy_ratio", "Measured", COLORS[0])], logy=True)], columns=1)
    # x-y projection of every mass; useful for checking the mechanical structures.
    panels = []
    for name, title in (("spring_chain", "Spring chain"), ("rigid_double_pendulum", "Rigid double pendulum"),
                        ("crane", "Crane (x-z projection)"), ("spinning_top", "Spinning top (x-y projection)")):
        rows = read(data / f"{name}.csv")
        ids = sorted(int(k[1:-2]) for k in rows[0] if k.startswith("x") and k.endswith("_0"))
        axis = 2 if name == "crane" else 1
        curves = [curve(rows, f"x{i}_0", f"x{i}_{axis}", f"mass{i}", COLORS[i % len(COLORS)]) for i in ids]
        panels.append(Panel(title, "x", "z" if axis == 2 else "y", curves, equal=True))
    write_figure(output / "mechanical_trajectories.svg", "Mechanical trajectories",
                 "Initial and subsequent positions under generalized-alpha with rho=0.8.", panels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("demos/mechanical_results"))
    parser.add_argument("--output-dir", type=Path, default=Path("docs/pictures"))
    args = parser.parse_args()
    generate(args.data_dir, args.output_dir)
