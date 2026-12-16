"""Redraw the README figure from the archived CSV, using only the standard library."""

import csv
from datetime import datetime
from pathlib import Path
from statistics import median
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[1]


def draw():
    with (ROOT / "results" / "track.csv").open(encoding="utf8") as f:
        data = list(csv.DictReader(f))
    times = [datetime.fromisoformat(r["utc_start"]) for r in data]
    start = times[0].replace(minute=0, second=0, microsecond=0)
    x = [92 + 246 * (t - start).total_seconds() / 3600 for t in times]
    svg = [
        """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 538" width="1040" height="538" role="img" aria-labelledby="title desc">
<title id="title">Three hours of absorption in Beta Pictoris</title>
<desc id="desc">In 34 exposures both calcium lines shift about 2.5 kilometres per second while sodium shifts less than 0.05 between the first and last five medians.</desc>
<rect width="1040" height="538" fill="#f8f9f7" rx="18"/>
<g font-family="Segoe UI,Helvetica,Arial,sans-serif" fill="#152d40">"""
    ]

    def text(x, y, s, size=16, weight=400, anchor="start", color="#152d40"):
        svg.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" fill="{color}">{escape(s)}</text>'
        )

    text(
        45,
        41,
        "BETA PICTORIS    /    HARPS    /    03 SEP 2025",
        15,
        700,
        color="#476475",
    )
    text(45, 83, "Both calcium lines move toward higher velocities", 33, 700)
    text(
        45,
        116,
        "Change in fitted line center from the median of the first five exposures (km/s)",
        19,
    )

    def y(v):
        return 402 - 65 * v

    for v in range(-1, 5):
        color = "#7f95a4" if v == 0 else "#d7e1e4"
        svg.append(f'<path d="M92 {y(v)}H903" stroke="{color}" stroke-width="1.3"/>')
        text(72, y(v) + 6, str(v), 16, 500, "end")
    for i in range(4):
        text(92 + i * 246, 499, f"{7 + i:02}:00", 16, 500, "middle")
    text(912, 499, "UTC", 15, 600, "end")
    text(972, 151, "Shift¹", 15, 600, "middle")
    for key, label, col, dy in [
        ("K_center", "Ca II K", "#086397", 216),
        ("H_center", "Ca II H", "#bc4a14", 266),
        ("Na2", "Na D₂", "#24725a", 370),
        ("Na1", "Na D₁", "#7554a5", 430),
    ]:
        series = [float(r[key]) for r in data]
        z = [u - median(series[:5]) for u in series]
        points = " ".join(f"{xx:.2f},{y(v):.2f}" for xx, v in zip(x, z))
        svg.append(
            f'<polyline points="{points}" fill="none" stroke="{col}" opacity=".67" stroke-width="2"/>'
        )
        for xx, v in zip(x, z):
            svg.append(
                f'<circle cx="{xx:.2f}" cy="{y(v):.2f}" r="3.9" fill="{col}" stroke="#f8f9f7" stroke-width=".8"/>'
            )
        text(969, dy - 9, label, 16, 600, "middle", col)
        text(969, dy + 10, f"{median(z[-5:]):+.2f}", 18, 700, "middle", col)
    text(
        45,
        524,
        "¹ Last five minus first five medians. Each point represents one exposure. Data from ESO programme 115.282N.002.",
        14,
        400,
        color="#476475",
    )
    svg.append("</g></svg>")
    (ROOT / "figures" / "calcium.svg").write_text(
        "\n".join(svg) + "\n", encoding="utf8", newline="\n"
    )


if __name__ == "__main__":
    draw()
