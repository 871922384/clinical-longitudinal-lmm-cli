"""Dependency-free publication SVG generators.

Only the Python standard library is used.  Every coordinate is rounded to two
decimals before it is written, and the element order is fixed, so the same
input always produces byte-identical SVG on every platform.
"""

from __future__ import annotations

import math
from xml.sax.saxutils import escape

PALETTE = ["#1f5fa8", "#c0392b", "#2e8b57", "#6a3d9a", "#b8860b", "#008b8b"]
FONT = "Helvetica, Arial, sans-serif"


def _f(value: float) -> str:
    if not math.isfinite(value):
        value = 0.0
    text = f"{value:.2f}"
    if text == "-0.00":
        text = "0.00"
    return text.rstrip("0").rstrip(".") if "." in text else text


def _nice_ticks(lo: float, hi: float, count: int = 5) -> list[float]:
    if hi <= lo:
        hi = lo + 1.0
    raw = (hi - lo) / max(1, count)
    magnitude = 10 ** math.floor(math.log10(raw))
    for mult in (1.0, 2.0, 2.5, 5.0, 10.0):
        step = mult * magnitude
        if step * count >= hi - lo:
            break
    start = math.floor(lo / step) * step
    ticks = []
    value = start
    while value <= hi + step * 0.5:
        ticks.append(round(value, 10))
        value += step
    return ticks


class _Canvas:
    def __init__(self, width: int, height: int, title: str, desc: str):
        self.width = width
        self.height = height
        self.parts: list[str] = []
        self.parts.append('<?xml version="1.0" encoding="UTF-8"?>')
        self.parts.append(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}" role="img" '
            f'aria-labelledby="chart-title chart-desc">'
        )
        self.parts.append(f"<title id=\"chart-title\">{escape(title)}</title>")
        self.parts.append(f"<desc id=\"chart-desc\">{escape(desc)}</desc>")
        self.parts.append(
            f'<rect x="0" y="0" width="{width}" height="{height}" fill="#ffffff"/>'
        )

    def add(self, text: str) -> None:
        self.parts.append(text)

    def text(self, x: float, y: float, content: str, size: float = 12,
             anchor: str = "start", fill: str = "#222222", weight: str = "normal",
             rotate: float | None = None, opacity: float | None = None) -> None:
        transform = f' transform="rotate({_f(rotate)} {_f(x)} {_f(y)})"' if rotate is not None else ""
        alpha = f' fill-opacity="{_f(opacity)}"' if opacity is not None else ""
        self.add(
            f'<text x="{_f(x)}" y="{_f(y)}" font-family="{FONT}" font-size="{_f(size)}" '
            f'fill="{fill}" text-anchor="{anchor}" font-weight="{weight}"{alpha}{transform}>'
            f"{escape(content)}</text>"
        )

    def line(self, x1: float, y1: float, x2: float, y2: float, stroke: str = "#333333",
             width: float = 1.0, dash: str | None = None, opacity: float | None = None) -> None:
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        alpha = f' stroke-opacity="{_f(opacity)}"' if opacity is not None else ""
        self.add(
            f'<line x1="{_f(x1)}" y1="{_f(y1)}" x2="{_f(x2)}" y2="{_f(y2)}" '
            f'stroke="{stroke}" stroke-width="{_f(width)}"{dash_attr}{alpha}/>'
        )

    def rect(self, x: float, y: float, w: float, h: float, fill: str = "#ffffff",
             stroke: str = "#666666", width: float = 1.0, rx: float = 0.0) -> None:
        self.add(
            f'<rect x="{_f(x)}" y="{_f(y)}" width="{_f(w)}" height="{_f(h)}" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="{_f(width)}" rx="{_f(rx)}"/>'
        )

    def circle(self, cx: float, cy: float, r: float, fill: str, stroke: str = "#ffffff",
               width: float = 1.0) -> None:
        self.add(
            f'<circle cx="{_f(cx)}" cy="{_f(cy)}" r="{_f(r)}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="{_f(width)}"/>'
        )

    def polyline(self, points: list[tuple[float, float]], stroke: str,
                 width: float = 1.0, dash: str | None = None,
                 opacity: float | None = None) -> None:
        if len(points) < 2:
            return
        path = " ".join(f"{_f(x)},{_f(y)}" for x, y in points)
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        alpha = f' stroke-opacity="{_f(opacity)}"' if opacity is not None else ""
        self.add(
            f'<polyline points="{path}" fill="none" stroke="{stroke}" '
            f'stroke-width="{_f(width)}" stroke-linejoin="round"{dash_attr}{alpha}/>'
        )

    def finish(self) -> str:
        self.parts.append("</svg>")
        return "\n".join(self.parts) + "\n"


def _label_width(text: str, size: float = 11) -> float:
    return max(0.0, len(text) * size * 0.56)


def trajectory_svg(groups, title: str = "Longitudinal trajectories",
                   subtitle: str | None = None, width: int = 820, height: int = 500,
                   spaghetti: bool = False, y_label: str = "Mean outcome",
                   x_label: str = "Timepoint") -> str:
    """Group mean trajectories with 95% CI bars and optional subject lines."""
    all_times = sorted({pt[0] for g in groups for pt in g["points"]})
    y_values = []
    for g in groups:
        for _, mean, lo, hi, _n in g["points"]:
            y_values.extend([lo, hi])
        if spaghetti:
            for _sid, pts in g.get("subjects", []):
                y_values.extend(v for _t, v in pts)
    if not y_values:
        raise ValueError("no data to plot")
    y_min, y_max = min(y_values), max(y_values)
    if y_max == y_min:
        y_max = y_min + 1.0
    pad = (y_max - y_min) * 0.08
    y_min -= pad
    y_max += pad

    left, right, top, bottom = 78, 190, 74 if subtitle else 58, 78
    plot_w = width - left - right
    plot_h = height - top - bottom
    t_min, t_max = min(all_times), max(all_times)
    if t_max == t_min:
        t_max = t_min + 1.0

    def sx(t: float) -> float:
        return left + (t - t_min) / (t_max - t_min) * plot_w

    def sy(v: float) -> float:
        return top + plot_h - (v - y_min) / (y_max - y_min) * plot_h

    desc = (
        "Synthetic demonstration trajectory plot. " + str(len(groups)) + " groups, "
        + str(len(all_times)) + " timepoints. Error bars are 95% confidence intervals."
    )
    c = _Canvas(width, height, title, desc)
    c.text(24, 30, title, size=17, weight="bold")
    if subtitle:
        c.text(24, 50, subtitle, size=11, fill="#555555")

    # grid and y axis
    ticks = _nice_ticks(y_min, y_max, 5)
    for tick in ticks:
        y = sy(tick)
        if top - 1 <= y <= top + plot_h + 1:
            c.line(left, y, left + plot_w, y, stroke="#e6e6e6", width=1)
            c.text(left - 10, y + 4, f"{tick:g}", size=10, anchor="end", fill="#444444")
    c.line(left, top, left, top + plot_h, stroke="#333333", width=1.2)
    c.line(left, top + plot_h, left + plot_w, top + plot_h, stroke="#333333", width=1.2)

    # x ticks
    for t in all_times:
        x = sx(t)
        c.line(x, top + plot_h, x, top + plot_h + 5, stroke="#333333", width=1)
        c.text(x, top + plot_h + 19, f"{t:g}", size=10, anchor="middle", fill="#444444")
    c.text(left + plot_w / 2.0, height - 22, x_label, size=12, anchor="middle", fill="#333333")
    c.text(20, top + plot_h / 2.0, y_label, size=12, anchor="middle", fill="#333333",
           rotate=-90)

    for gi, g in enumerate(groups):
        colour = g.get("color") or PALETTE[gi % len(PALETTE)]
        dash = None if gi % 2 == 0 else "6,4"

        if spaghetti:
            for _sid, pts in g.get("subjects", []):
                c.polyline([(sx(t), sy(v)) for t, v in pts], stroke=colour,
                           width=1.0, opacity=0.25)

        for t, mean, lo, hi, _n in g["points"]:
            x = sx(t)
            c.line(x, sy(lo), x, sy(hi), stroke=colour, width=2.0)
            for yy in (sy(lo), sy(hi)):
                c.line(x - 4, yy, x + 4, yy, stroke=colour, width=2.0)

        c.polyline([(sx(pt[0]), sy(pt[1])) for pt in g["points"]], stroke=colour,
                   width=2.4, dash=dash)
        for t, mean, lo, hi, n in g["points"]:
            x = sx(t)
            c.circle(x, sy(mean), 4.5, fill=colour)
            c.text(x, sy(hi) - 7, f"n={int(n)}", size=9, anchor="middle", fill="#666666")

    # legend
    lx = left + plot_w + 24
    ly = top + 6
    c.rect(lx - 10, ly - 16, right + 8, 24 * len(groups) + 14, fill="#fafafa",
           stroke="#dddddd", width=1, rx=4)
    for gi, g in enumerate(groups):
        colour = g.get("color") or PALETTE[gi % len(PALETTE)]
        dash = None if gi % 2 == 0 else "6,4"
        y = ly + 8 + gi * 24
        c.line(lx, y, lx + 22, y, stroke=colour, width=2.4, dash=dash)
        c.circle(lx + 11, y, 3.5, fill=colour)
        label = g["name"]
        if _label_width(label) > right - 30:
            label = label[: max(4, int((right - 32) / 6.2))] + "..."
        c.text(lx + 30, y + 4, label, size=11, fill="#222222")

    c.text(24, height - 8, "Synthetic data (SYN-) only; not for clinical decisions.",
           size=9, fill="#888888")
    return c.finish()


def icc_forest_svg(clusters, grand_mean: float, icc: float, icc_low: float,
                   icc_high: float, deff: float, n_total: int,
                   title: str = "Cluster means", width: int = 760,
                   x_label: str = "Cluster mean (95% CI)") -> str:
    """Caterpillar plot of cluster means with an ICC / DEFF summary box."""
    if not clusters:
        raise ValueError("no clusters to plot")
    ordered = sorted(clusters, key=lambda item: item[1])
    row_h = 18.0
    top = 84
    bottom = 62
    height = int(max(320, top + bottom + row_h * len(ordered)))
    left, right = 96, 210
    low = min(min(c[2] for c in ordered), grand_mean)
    high = max(max(c[3] for c in ordered), grand_mean)
    if high == low:
        high = low + 1.0
    span = high - low
    low -= span * 0.06
    high += span * 0.06
    plot_w = width - left - right
    plot_h = height - top - bottom

    def sx(v: float) -> float:
        return left + (v - low) / (high - low) * plot_w

    desc = (
        f"Caterpillar plot of {len(ordered)} cluster means ordered by mean; "
        f"ICC {icc:.3f}, design effect {deff:.3f}, total N {n_total}."
    )
    c = _Canvas(width, height, title, desc)
    c.text(22, 30, title, size=16, weight="bold")
    c.text(22, 48, f"{len(ordered)} clusters, N = {n_total}", size=11, fill="#555555")

    ticks = _nice_ticks(low, high, 5)
    for tick in ticks:
        x = sx(tick)
        if left - 1 <= x <= left + plot_w + 1:
            c.line(x, top - 6, x, top + plot_h + 6, stroke="#eeeeee", width=1)
            c.text(x, top + plot_h + 22, f"{tick:g}", size=10, anchor="middle",
                   fill="#444444")
    c.text(left + plot_w / 2.0, height - 18, x_label, size=12, anchor="middle",
           fill="#333333")

    grand_x = sx(grand_mean)
    c.line(grand_x, top - 6, grand_x, top + plot_h + 6, stroke="#444444",
           width=1.4, dash="5,4")
    c.text(grand_x, top - 10, f"grand mean {grand_mean:.3f}", size=9,
           anchor="middle", fill="#444444")

    label_step = 1 if len(ordered) <= 32 else 2
    for i, (name, mean, lo, hi, n) in enumerate(ordered):
        y = top + plot_h - (i + 0.5) * (plot_h / len(ordered))
        colour = "#c0392b" if hi < grand_mean or lo > grand_mean else "#1f5fa8"
        c.line(sx(lo), y, sx(hi), y, stroke=colour, width=1.5, opacity=0.85)
        c.circle(sx(mean), y, 2.6 + min(3.0, n / 40.0), fill=colour)
        if i % label_step == 0:
            label = name if len(name) <= 12 else name[:11] + "."
            c.text(left - 8, y + 3, label, size=9, anchor="end", fill="#555555")

    box_x = left + plot_w + 22
    box_y = top + 4
    c.rect(box_x - 10, box_y - 16, right - 24, 128, fill="#fafafa",
           stroke="#dddddd", width=1, rx=4)
    lines = [
        ("ICC(1)", f"{icc:.3f}"),
        ("95% CI", f"{icc_low:.3f} to {icc_high:.3f}"),
        ("DEFF", f"{deff:.3f}"),
        ("Clusters", f"{len(ordered)}"),
        ("Total N", f"{n_total}"),
    ]
    for i, (key, value) in enumerate(lines):
        y = box_y + 8 + i * 21
        c.text(box_x, y, key, size=10, fill="#555555")
        c.text(box_x + 78, y, value, size=10, weight="bold", fill="#222222")

    c.text(22, height - 6, "Synthetic data (SYN-) only; not for clinical decisions.",
           size=9, fill="#888888")
    return c.finish()
