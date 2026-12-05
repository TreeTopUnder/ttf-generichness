#!/usr/bin/env python3
"""Merge per-sample rarefaction tables, plot curves, and emit MultiQC content.

Depths above a sample's available aligned-unit count are omitted (not
interpolated). The last point on each curve is the full available depth.
When replicates > 1 the plot and MultiQC section use the per-depth mean.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import struct
import zlib
from collections import defaultdict
from pathlib import Path
from typing import Iterable


def read_tables(paths: Iterable[Path]) -> list[dict]:
    rows: list[dict] = []
    for path in paths:
        with path.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for raw in reader:
                if not raw.get("sample"):
                    continue
                n_genes_raw = (raw.get("n_genes") or "").strip()
                if n_genes_raw.upper() in {"", "NA", "NAN", "."}:
                    continue
                rows.append(
                    {
                        "sample": raw["sample"],
                        "depth": int(raw["depth"]),
                        "replicate": int(raw.get("replicate") or 1),
                        "n_genes": int(n_genes_raw),
                        "n_genes_mean": float(raw.get("n_genes_mean") or n_genes_raw),
                        "n_genes_sd": float(raw.get("n_genes_sd") or 0.0),
                        "is_full_depth": str(raw.get("is_full_depth", "")).lower()
                        in {"1", "true", "yes"},
                    }
                )
    rows.sort(key=lambda r: (r["sample"], r["depth"], r["replicate"]))
    return rows


def write_merged_tsv(path: Path, rows: list[dict]) -> None:
    header = [
        "sample",
        "depth",
        "replicate",
        "n_genes",
        "n_genes_mean",
        "n_genes_sd",
        "is_full_depth",
    ]
    lines = ["\t".join(header)]
    for row in rows:
        lines.append(
            "\t".join(
                [
                    str(row["sample"]),
                    str(row["depth"]),
                    str(row["replicate"]),
                    str(row["n_genes"]),
                    f"{row['n_genes_mean']:.10g}",
                    f"{row['n_genes_sd']:.10g}",
                    "true" if row["is_full_depth"] else "false",
                ]
            )
        )
    path.write_text("\n".join(lines) + "\n")


def series_means(rows: list[dict]) -> dict[str, list[tuple[int, float, float, bool]]]:
    grouped: dict[tuple[str, int], dict] = {}
    for row in rows:
        key = (row["sample"], row["depth"])
        grouped[key] = {
            "mean": row["n_genes_mean"],
            "sd": row["n_genes_sd"],
            "is_full_depth": row["is_full_depth"],
        }
    series: dict[str, list[tuple[int, float, float, bool]]] = defaultdict(list)
    for (sample, depth), payload in sorted(grouped.items()):
        series[sample].append((depth, payload["mean"], payload["sd"], payload["is_full_depth"]))
    return dict(series)


def write_mqc(path: Path, series: dict[str, list[tuple[int, float, float, bool]]]) -> None:
    data = {
        sample: {str(depth): mean for depth, mean, _sd, _full in points}
        for sample, points in series.items()
    }
    payload = {
        "id": "rarefaction_curves",
        "section_name": "Gene richness rarefaction",
        "description": (
            "Detected IGC genes versus aligned-unit depth (same unique-MAPQ presence "
            "rule as gene richness). Depths above a sample's available depth are omitted; "
            "the last point is the full available depth. Classification still uses "
            "downsample_depth only."
        ),
        "plot_type": "linegraph",
        "pconfig": {
            "id": "rarefaction_curves_plot",
            "title": "Gene richness rarefaction",
            "xlab": "Aligned units",
            "ylab": "Detected genes",
            "ymin": 0,
            "xLog": True,
            "tt_label": "<b>{point.x}</b> units: {point.y} genes",
        },
        "data": data,
    }
    path.write_text(json.dumps(payload, indent=2) + "\n")


COLORS = [
    "#1f77b4",
    "#ff7f0e",
    "#2ca02c",
    "#d62728",
    "#9467bd",
    "#8c564b",
    "#e377c2",
    "#7f7f7f",
    "#bcbd22",
    "#17becf",
]


def write_svg(
    path: Path,
    series: dict[str, list[tuple[int, float, float, bool]]],
    title: str,
) -> None:
    width, height = 920, 520
    left, right, top, bottom = 70, 180, 44, 56
    plot_w = width - left - right
    plot_h = height - top - bottom
    xs = [p[0] for pts in series.values() for p in pts]
    ys = [p[1] for pts in series.values() for p in pts]
    xmin, xmax = (min(xs), max(xs)) if xs else (1, 10)
    ymin, ymax = (0.0, max(ys) if ys else 1.0)
    if ymax <= 0:
        ymax = 1.0
    use_log = xmin > 0 and xmax / xmin >= 2
    if xmin == xmax:
        xmax = xmin + 1
    if ymin == ymax:
        ymax = ymin + 1

    def sx(x: float) -> float:
        if use_log:
            return left + (math.log10(x) - math.log10(xmin)) / (math.log10(xmax) - math.log10(xmin)) * plot_w
        return left + (x - xmin) / (xmax - xmin) * plot_w

    def sy(y: float) -> float:
        return top + plot_h - (y - ymin) / (ymax - ymin) * plot_h

    polylines = []
    legend = []
    for i, (sample, points) in enumerate(sorted(series.items())):
        color = COLORS[i % len(COLORS)]
        pts = " ".join(f"{sx(x):.2f},{sy(y):.2f}" for x, y, _sd, _full in points)
        polylines.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{pts}"/>'
        )
        for x, y, _sd, is_full in points:
            r = 4 if is_full else 2.5
            polylines.append(
                f'<circle cx="{sx(x):.2f}" cy="{sy(y):.2f}" r="{r}" fill="{color}"/>'
            )
        ly = top + 16 + i * 16
        legend.append(
            f'<line x1="{width - right + 16}" y1="{ly}" x2="{width - right + 36}" y2="{ly}" '
            f'stroke="{color}" stroke-width="2"/>'
            f'<text x="{width - right + 42}" y="{ly + 4}" font-size="12" font-family="sans-serif">{sample}</text>'
        )
    xlab = "Aligned units (log10)" if use_log else "Aligned units"
    svg = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">
  <rect width="100%" height="100%" fill="white"/>
  <text x="{width/2}" y="26" text-anchor="middle" font-size="16" font-family="sans-serif">{title}</text>
  {''.join(polylines)}
  {''.join(legend)}
  <line x1="{left}" y1="{top + plot_h}" x2="{left + plot_w}" y2="{top + plot_h}" stroke="#000"/>
  <line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}" stroke="#000"/>
  <text x="{left + plot_w/2}" y="{height - 16}" text-anchor="middle" font-size="12" font-family="sans-serif">{xlab}</text>
  <text x="16" y="{height/2}" text-anchor="middle" font-size="12" font-family="sans-serif" transform="rotate(-90 16,{height/2})">Detected genes</text>
</svg>
"""
    path.write_text(svg)


def write_png_matplotlib(
    path: Path,
    series: dict[str, list[tuple[int, float, float, bool]]],
    title: str,
) -> bool:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return False
    xs_all = [p[0] for pts in series.values() for p in pts]
    use_log = bool(xs_all) and min(xs_all) > 0 and max(xs_all) / min(xs_all) >= 2
    fig, ax = plt.subplots(figsize=(9.2, 5.2))
    for i, (sample, points) in enumerate(sorted(series.items())):
        color = COLORS[i % len(COLORS)]
        xs = [p[0] for p in points]
        ys = [p[1] for p in points]
        sds = [p[2] for p in points]
        ax.plot(xs, ys, "-o", color=color, lw=2, ms=4, label=sample)
        if any(sd > 0 for sd in sds):
            lo = [y - s for y, s in zip(ys, sds)]
            hi = [y + s for y, s in zip(ys, sds)]
            ax.fill_between(xs, lo, hi, color=color, alpha=0.15, linewidth=0)
        full = [(x, y) for x, y, _sd, is_full in points if is_full]
        if full:
            ax.scatter([p[0] for p in full], [p[1] for p in full], s=36, color=color, zorder=3)
    ax.set_xlabel("Aligned units (log10)" if use_log else "Aligned units")
    ax.set_ylabel("Detected genes")
    ax.set_title(title)
    ax.set_ylim(bottom=0)
    if use_log:
        ax.set_xscale("log")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return True


def _png_chunk(tag: bytes, data: bytes) -> bytes:
    return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)


def write_png_bytes(path: Path, pixels: list[list[tuple[int, int, int]]]) -> None:
    height = len(pixels)
    width = len(pixels[0]) if pixels else 1
    raw = bytearray()
    for row in pixels:
        raw.append(0)
        for r, g, b in row:
            raw.extend((r, g, b))
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    png = b"\x89PNG\r\n\x1a\n" + _png_chunk(b"IHDR", ihdr) + _png_chunk(b"IDAT", zlib.compress(bytes(raw), 9)) + _png_chunk(b"IEND", b"")
    path.write_bytes(png)


def _blend(dst: tuple[int, int, int], src: tuple[int, int, int]) -> tuple[int, int, int]:
    return src


def _set_pixel(pixels: list[list[tuple[int, int, int]]], x: int, y: int, color: tuple[int, int, int]) -> None:
    if 0 <= y < len(pixels) and 0 <= x < len(pixels[y]):
        pixels[y][x] = _blend(pixels[y][x], color)


def _draw_line(
    pixels: list[list[tuple[int, int, int]]],
    x0: int,
    y0: int,
    x1: int,
    y1: int,
    color: tuple[int, int, int],
) -> None:
    dx = abs(x1 - x0)
    dy = -abs(y1 - y0)
    sx = 1 if x0 < x1 else -1
    sy = 1 if y0 < y1 else -1
    err = dx + dy
    while True:
        _set_pixel(pixels, x0, y0, color)
        if x0 == x1 and y0 == y1:
            break
        e2 = 2 * err
        if e2 >= dy:
            err += dy
            x0 += sx
        if e2 <= dx:
            err += dx
            y0 += sy


def _hex_rgb(color: str) -> tuple[int, int, int]:
    value = color.lstrip("#")
    return int(value[0:2], 16), int(value[2:4], 16), int(value[4:6], 16)


def write_png_fallback(
    path: Path,
    series: dict[str, list[tuple[int, float, float, bool]]],
) -> None:
    """Simple raster line plot so AWS Batch jobs without matplotlib still emit a real PNG."""
    width, height = 920, 520
    left, right, top, bottom = 70, 180, 44, 56
    plot_w = width - left - right
    plot_h = height - top - bottom
    pixels = [[(255, 255, 255) for _ in range(width)] for _ in range(height)]
    xs = [p[0] for pts in series.values() for p in pts]
    ys = [p[1] for pts in series.values() for p in pts]
    xmin, xmax = (min(xs), max(xs)) if xs else (1, 10)
    ymin, ymax = (0.0, max(ys) if ys else 1.0)
    if ymax <= 0:
        ymax = 1.0
    if xmin == xmax:
        xmax = xmin + 1
    use_log = xmin > 0 and xmax / xmin >= 2

    def sx(x: float) -> int:
        if use_log:
            t = (math.log10(x) - math.log10(xmin)) / (math.log10(xmax) - math.log10(xmin))
        else:
            t = (x - xmin) / (xmax - xmin)
        return int(round(left + t * plot_w))

    def sy(y: float) -> int:
        t = (y - ymin) / (ymax - ymin) if ymax > ymin else 0.0
        return int(round(top + plot_h - t * plot_h))

    axis = (0, 0, 0)
    _draw_line(pixels, left, top, left, top + plot_h, axis)
    _draw_line(pixels, left, top + plot_h, left + plot_w, top + plot_h, axis)
    for i, (_sample, points) in enumerate(sorted(series.items())):
        color = _hex_rgb(COLORS[i % len(COLORS)])
        coords = [(sx(x), sy(y)) for x, y, _sd, _full in points]
        for (x0, y0), (x1, y1) in zip(coords, coords[1:]):
            _draw_line(pixels, x0, y0, x1, y1, color)
        for (px, py), (_x, _y, _sd, is_full) in zip(coords, points):
            rad = 3 if is_full else 2
            for dy in range(-rad, rad + 1):
                for dx in range(-rad, rad + 1):
                    if dx * dx + dy * dy <= rad * rad:
                        _set_pixel(pixels, px + dx, py + dy, color)
    write_png_bytes(path, pixels)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", nargs="+", type=Path, required=True)
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--out-png", type=Path, required=True)
    parser.add_argument("--out-svg", type=Path, required=True)
    parser.add_argument("--out-mqc", type=Path, required=True)
    parser.add_argument("--title", default="Gene richness rarefaction")
    args = parser.parse_args(argv)

    rows = read_tables(args.tables)
    write_merged_tsv(args.out_tsv, rows)
    series = series_means(rows)
    write_mqc(args.out_mqc, series)
    write_svg(args.out_svg, series, args.title)
    if not write_png_matplotlib(args.out_png, series, args.title):
        write_png_fallback(args.out_png, series)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
