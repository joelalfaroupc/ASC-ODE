"""Plot Legendre polynomials and the pendulum phase portrait."""

import csv
import math
import sys
from pathlib import Path


WIDTH, HEIGHT = 1080, 720
LEFT, RIGHT = 90, 1030
PANEL_HEIGHT = 250
TOPS = (100, 410)
COLORS = ("#2366bd", "#d35c35", "#368752", "#9656ac", "#c28b15", "#218c91")
DEMO_DIR = Path(__file__).resolve().parent
PICTURES_DIR = DEMO_DIR.parent / "docs" / "pictures"


def label(x, y, text, size=14, color="#273140"):
    return (
        f'<text x="{x}" y="{y}" font-family="Arial,sans-serif"'
        f' font-size="{size}" fill="{color}">{text}</text>'
    )


def plot(source):
    with source.open(newline="", encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    if not rows:
        raise SystemExit(f"No data found in {source}")

    panels = (("Legendre polynomials", "P", TOPS[0]),
              ("Derivatives (AutoDiff)", "dP", TOPS[1]))
    body = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}"'
        f' viewBox="0 0 {WIDTH} {HEIGHT}">',
        '<rect width="100%" height="100%" fill="white"/>',
        label(LEFT, 40, "Legendre polynomials and derivatives on [-1, 1]", 22),
    ]

    for title, prefix, top in panels:
        scale = max(abs(float(row[f"{prefix}{order}"]))
                    for row in rows for order in range(6))
        scale = max(1.0, scale)
        middle = top + PANEL_HEIGHT / 2
        radius = PANEL_HEIGHT / 2 - 18
        body.extend([
            f'<rect x="{LEFT}" y="{top}" width="{RIGHT-LEFT}" height="{PANEL_HEIGHT}"'
            ' fill="#fafbfc" stroke="#aeb8c4"/>',
            label(LEFT, top - 12, f"{title} (scale ±{scale:g})", 17),
            f'<line x1="{LEFT}" y1="{middle}" x2="{RIGHT}" y2="{middle}"'
            ' stroke="#c7cdd4"/>',
        ])
        for tick in (-1.0, 0.0, 1.0):
            x = LEFT + (RIGHT - LEFT) * (tick + 1.0) / 2.0
            body.extend([
                f'<line x1="{x}" y1="{top}" x2="{x}" y2="{top+PANEL_HEIGHT}"'
                ' stroke="#e1e5e9"/>',
                label(x - 9, top + PANEL_HEIGHT + 20, f"{tick:g}", 12),
            ])
        for order, color in enumerate(COLORS):
            points = []
            for row in rows:
                x = LEFT + (RIGHT - LEFT) * (float(row["x"]) + 1.0) / 2.0
                y = middle - radius * float(row[f"{prefix}{order}"]) / scale
                points.append(f"{x:.2f},{y:.2f}")
            body.append(
                f'<polyline points="{" ".join(points)}" fill="none" stroke="{color}"'
                ' stroke-width="1.8"/>'
            )
            body.append(label(LEFT + 12 + order * 65, top + 23, f"P{order}", 13, color))
    body.extend([label(LEFT, HEIGHT - 18, "x", 14), "</svg>"])

    output = PICTURES_DIR / "legendre.svg"
    output.write_text("\n".join(body) + "\n", encoding="utf-8")
    print(f"Wrote {output}")


def plot_pendulum(output):
    width, height = 1000, 620
    left, right, top, bottom = 90, 960, 75, 540
    alpha_min, alpha_max = -math.pi, math.pi
    omega_min, omega_max = -4.0, 4.0
    length, gravity = 2.0, 9.81

    def point(alpha, omega):
        x = left + (right-left) * (alpha-alpha_min) / (alpha_max-alpha_min)
        y = bottom - (bottom-top) * (omega-omega_min) / (omega_max-omega_min)
        return x, y

    body = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}"'
        f' viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        label(left, 38, "Pendulum phase-plane vector field (l=2, g=9.81)", 21),
        '<defs><marker id="arrow" markerWidth="7" markerHeight="7"'
        ' refX="6" refY="3.5" orient="auto" markerUnits="strokeWidth">'
        '<path d="M0,0 L7,3.5 L0,7 z" fill="#64748b"/></marker></defs>',
        f'<rect x="{left}" y="{top}" width="{right-left}" height="{bottom-top}"'
        ' fill="#fafbfc" stroke="#aeb8c4"/>',
    ]

    for alpha in (-math.pi, -math.pi/2, 0.0, math.pi/2, math.pi):
        x, _ = point(alpha, 0.0)
        body.extend([
            f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{bottom}"'
            ' stroke="#e1e5e9"/>',
            label(x-14, bottom+22, f"{alpha/math.pi:g}π", 12),
        ])
    for omega in (-4.0, -2.0, 0.0, 2.0, 4.0):
        _, y = point(0.0, omega)
        body.extend([
            f'<line x1="{left}" y1="{y:.2f}" x2="{right}" y2="{y:.2f}"'
            ' stroke="#e1e5e9"/>',
            label(left-35, y+4, f"{omega:g}", 12),
        ])

    x_scale = (right-left) / (alpha_max-alpha_min)
    y_scale = (bottom-top) / (omega_max-omega_min)
    for alpha_index in range(17):
        alpha = alpha_min + (alpha_max-alpha_min) * (alpha_index+0.5) / 17
        for omega_index in range(9):
            omega = omega_min + (omega_max-omega_min) * (omega_index+0.5) / 9
            x, y = point(alpha, omega)
            dx = omega * x_scale
            dy = gravity / length * math.sin(alpha) * y_scale
            magnitude = math.hypot(dx, dy)
            if magnitude == 0:
                continue
            arrow_length = 11.0
            end_x = x + arrow_length * dx / magnitude
            end_y = y + arrow_length * dy / magnitude
            body.append(
                f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{end_x:.2f}"'
                f' y2="{end_y:.2f}" stroke="#64748b" stroke-width="1.2"'
                ' marker-end="url(#arrow)"/>'
            )

    sample_x, sample_y = point(0.4, -0.2)
    body.extend([
        f'<circle cx="{sample_x:.2f}" cy="{sample_y:.2f}" r="5" fill="#d35c35"/>',
        label(sample_x+10, sample_y-9, "(0.4, -0.2)", 13, "#d35c35"),
        label((left+right)/2-72, height-22, "angle α [rad]", 14),
        label(12, top+12, "angular velocity ω [rad/s]", 13),
        "</svg>",
    ])
    output.write_text("\n".join(body) + "\n", encoding="utf-8")
    print(f"Wrote {output}")


if __name__ == "__main__":
    input_path = Path(sys.argv[1]) if len(sys.argv) > 1 else DEMO_DIR / "legendre.csv"
    PICTURES_DIR.mkdir(parents=True, exist_ok=True)
    plot(input_path)
    plot_pendulum(PICTURES_DIR / "pendulum.svg")
