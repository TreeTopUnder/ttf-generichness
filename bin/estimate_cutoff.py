#!/usr/bin/env python3
"""Estimate an LGC/HGC gene-richness cutoff from a cohort.

Gaussian KDE uses Scott's bandwidth (the scipy.stats.gaussian_kde default):
    h = n ** (-1/5) * s
where s is the sample standard deviation (ddof=1) of richness at
downsample_depth. Density is evaluated on a regular grid. Modes are local
maxima whose height is at least ``min_mode_height_frac`` of the global
maximum. If two or more modes remain, the threshold is the grid point of
minimum density *between the two tallest modes* (ordered by richness).
Otherwise the cohort is reported as ``not_bimodal``.

``--richness-threshold`` overrides detection. Cohorts smaller than
``--min-samples`` are reported as ``insufficient_samples``.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Iterable


def scott_bandwidth(values: list[float]) -> float:
    n = len(values)
    if n < 2:
        return 1.0
    mean = sum(values) / n
    var = sum((x - mean) ** 2 for x in values) / (n - 1)
    std = math.sqrt(var) if var > 0 else 1.0
    return (n ** -0.2) * std


def gaussian_kde(values: list[float], grid: list[float], bandwidth: float) -> list[float]:
    n = len(values)
    if n == 0:
        return [0.0] * len(grid)
    bw = max(bandwidth, 1e-12)
    norm = 1.0 / (n * bw * math.sqrt(2.0 * math.pi))
    density = []
    for x in grid:
        acc = 0.0
        for xi in values:
            z = (x - xi) / bw
            acc += math.exp(-0.5 * z * z)
        density.append(norm * acc)
    return density


def local_maxima(xs: list[float], ys: list[float], min_height: float) -> list[tuple[float, float, int]]:
    peaks = []
    for i in range(1, len(ys) - 1):
        if ys[i] >= ys[i - 1] and ys[i] > ys[i + 1] and ys[i] >= min_height:
            peaks.append((xs[i], ys[i], i))
    if not peaks and ys:
        i = max(range(len(ys)), key=lambda j: ys[j])
        if ys[i] >= min_height:
            peaks.append((xs[i], ys[i], i))
    return peaks


def merge_close_peaks(peaks: list[tuple[float, float, int]], min_sep: float) -> list[tuple[float, float, int]]:
    if not peaks:
        return []
    ordered = sorted(peaks, key=lambda item: item[0])
    merged = [ordered[0]]
    for peak in ordered[1:]:
        prev = merged[-1]
        if abs(peak[0] - prev[0]) < min_sep:
            if peak[1] > prev[1]:
                merged[-1] = peak
        else:
            merged.append(peak)
    return merged


def find_bimodal_threshold(
    values: list[float],
    grid_n: int = 1024,
    min_mode_height_frac: float = 0.2,
    bandwidth: float | None = None,
) -> dict:
    n = len(values)
    bw = bandwidth if bandwidth is not None else scott_bandwidth(values)
    vmin, vmax = min(values), max(values)
    pad = max(bw * 3.0, (vmax - vmin) * 0.05 if vmax > vmin else 1.0)
    lo, hi = vmin - pad, vmax + pad
    if hi <= lo:
        hi = lo + 1.0
    xs = [lo + (hi - lo) * i / (grid_n - 1) for i in range(grid_n)]
    ys = gaussian_kde(values, xs, bw)
    ymax = max(ys) if ys else 0.0
    peaks = local_maxima(xs, ys, min_height=min_mode_height_frac * ymax if ymax else 0.0)
    peaks = merge_close_peaks(peaks, min_sep=max(2.0 * bw, 1e-6))
    peaks.sort(key=lambda item: item[1], reverse=True)
    result = {
        "n": n,
        "bandwidth": bw,
        "bandwidth_method": "scott",
        "modes": [{"richness": p[0], "density": p[1]} for p in peaks],
        "n_modes": len(peaks),
        "status": "not_bimodal",
        "threshold": None,
        "grid_x": xs,
        "grid_y": ys,
    }
    if len(peaks) < 2:
        return result
    two = sorted(peaks[:2], key=lambda item: item[2])
    i0, i1 = two[0][2], two[1][2]
    valley_i = min(range(i0, i1 + 1), key=lambda i: ys[i])
    result["status"] = "bimodal"
    result["threshold"] = xs[valley_i]
    result["valley"] = {"richness": xs[valley_i], "density": ys[valley_i]}
    result["modes"] = [{"richness": p[0], "density": p[1]} for p in two]
    return result


def classify(richness: float, threshold: float | None) -> str:
    if threshold is None:
        return ""
    return "LGC" if richness < threshold else "HGC"


def read_sample_stats(paths: Iterable[Path], depth: int) -> list[dict]:
    rows = []
    for path in paths:
        with path.open() as handle:
            first = handle.read(1)
            handle.seek(0)
            if first == "{":
                data = json.load(handle)
                richness_map = {str(k): v for k, v in data.get("richness", {}).items()}
                rows.append(
                    {
                        "sample": data["sample"],
                        "input_reads": data.get("input_reads", 0),
                        "post_qc": data.get("post_qc", 0),
                        "post_host": data.get("post_host", 0),
                        "aligned": data.get("aligned", 0),
                        "mapped_frac": data.get("mapped_frac", 0.0),
                        "below_depth": bool(data.get("below_depth", False)),
                        "richness": richness_map,
                    }
                )
            else:
                reader = csv.DictReader(handle, delimiter="\t")
                for row in reader:
                    richness_map = {}
                    for key, value in row.items():
                        if key.startswith("richness_"):
                            richness_map[key.split("richness_", 1)[1]] = int(value)
                    rows.append(
                        {
                            "sample": row["sample"],
                            "input_reads": int(row.get("input_reads") or 0),
                            "post_qc": int(row.get("post_qc") or 0),
                            "post_host": int(row.get("post_host") or 0),
                            "aligned": int(row.get("aligned") or 0),
                            "mapped_frac": float(row.get("mapped_frac") or 0.0),
                            "below_depth": str(row.get("below_depth", "")).lower() in {"1", "true", "yes"},
                            "richness": richness_map,
                        }
                    )
    return rows


def write_svg(path: Path, xs: list[float], ys: list[float], values: list[float], threshold: float | None, title: str) -> None:
    width, height = 720, 420
    left, right, top, bottom = 70, 20, 40, 50
    plot_w = width - left - right
    plot_h = height - top - bottom
    xmin, xmax = min(xs), max(xs)
    ymax = max(ys) if ys else 1.0
    if xmax <= xmin:
        xmax = xmin + 1.0
    if ymax <= 0:
        ymax = 1.0

    def sx(x: float) -> float:
        return left + (x - xmin) / (xmax - xmin) * plot_w

    def sy(y: float) -> float:
        return top + plot_h - (y / ymax) * plot_h

    pts = " ".join(f"{sx(x):.2f},{sy(y):.2f}" for x, y in zip(xs, ys))
    rug = []
    for v in values:
        rug.append(f'<line x1="{sx(v):.2f}" y1="{top + plot_h:.2f}" x2="{sx(v):.2f}" y2="{top + plot_h - 8:.2f}" stroke="#333" stroke-width="1"/>')
    thresh_line = ""
    if threshold is not None:
        tx = sx(threshold)
        thresh_line = (
            f'<line x1="{tx:.2f}" y1="{top}" x2="{tx:.2f}" y2="{top + plot_h}" '
            f'stroke="#c0392b" stroke-width="2" stroke-dasharray="6,4"/>'
            f'<text x="{tx + 6:.2f}" y="{top + 14}" fill="#c0392b" font-size="12">threshold={threshold:.0f}</text>'
        )
    svg = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}">
  <rect width="100%" height="100%" fill="white"/>
  <text x="{width/2}" y="24" text-anchor="middle" font-size="16" font-family="sans-serif">{title}</text>
  <polyline fill="none" stroke="#1f77b4" stroke-width="2" points="{pts}"/>
  {''.join(rug)}
  {thresh_line}
  <line x1="{left}" y1="{top + plot_h}" x2="{left + plot_w}" y2="{top + plot_h}" stroke="#000"/>
  <line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_h}" stroke="#000"/>
  <text x="{width/2}" y="{height - 12}" text-anchor="middle" font-size="12" font-family="sans-serif">gene richness</text>
  <text x="16" y="{height/2}" text-anchor="middle" font-size="12" font-family="sans-serif" transform="rotate(-90 16,{height/2})">density (Scott KDE)</text>
</svg>
"""
    path.write_text(svg)


def write_png_matplotlib(path: Path, xs: list[float], ys: list[float], values: list[float], threshold: float | None, title: str) -> bool:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return False
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(xs, ys, color="#1f77b4", lw=2, label="Gaussian KDE (Scott)")
    ax.plot(values, [0] * len(values), "|", color="#333", ms=10, label="samples")
    if threshold is not None:
        ax.axvline(threshold, color="#c0392b", ls="--", lw=2, label=f"threshold={threshold:.0f}")
    ax.set_xlabel("gene richness")
    ax.set_ylabel("density")
    ax.set_title(title)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return True


def write_fallback_png(path: Path) -> None:
    """1x1 PNG so the process always emits the declared PNG output."""
    path.write_bytes(
        b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR\x00\x00\x00\x01\x00\x00\x00\x01"
        b"\x08\x02\x00\x00\x00\x90wS\xde\x00\x00\x00\x0cIDATx\x9cc\xf8\xcf"
        b"\xc0\x00\x00\x00\x03\x00\x01\x00\x05\xfe\xd4\xef\x00\x00\x00\x00IEND\xaeB`\x82"
    )


def write_mqc_table(path: Path, rows: list[dict], depth: int) -> None:
    lines = [
        "# id: gene_richness",
        "# section_name: 'Microbial gene richness'",
        "# description: 'IGC gene richness after unique MAPQ filtering and downsampling (Guillén, Noguera-Julian et al. 2019).'",
        "# plot_type: 'table'",
        "# pconfig:",
        "#     namespace: 'Gene richness'",
        "sample\tinput_reads\tpost_qc\tpost_host\taligned\tmapped_frac\tbelow_depth\trichness\tclass",
    ]
    for row in rows:
        lines.append(
            "\t".join(
                [
                    str(row["sample"]),
                    str(row["input_reads"]),
                    str(row["post_qc"]),
                    str(row["post_host"]),
                    str(row["aligned"]),
                    f"{row['mapped_frac']:.6g}",
                    "true" if row["below_depth"] else "false",
                    str(row.get("richness_value", "")),
                    str(row.get("gene_class", "")),
                ]
            )
        )
    path.write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stats", nargs="+", type=Path, required=True)
    parser.add_argument("--downsample-depth", type=int, default=10_000_000)
    parser.add_argument("--min-samples", type=int, default=10)
    parser.add_argument("--keep-below-depth", action="store_true")
    parser.add_argument("--richness-threshold", type=float, default=None)
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-png", type=Path, required=True)
    parser.add_argument("--out-svg", type=Path, required=True)
    parser.add_argument("--out-mqc", type=Path, default=None)
    args = parser.parse_args(argv)

    samples = read_sample_stats(args.stats, args.downsample_depth)
    depth_key = str(args.downsample_depth)
    for row in samples:
        row["richness_value"] = int(row["richness"].get(depth_key, 0))
        extras = {k: v for k, v in row["richness"].items() if k != depth_key}
        row["extra_richness"] = extras

    eligible = [
        row
        for row in samples
        if args.keep_below_depth or not row["below_depth"]
    ]
    values = [float(row["richness_value"]) for row in eligible]
    override = args.richness_threshold
    status = "ok"
    threshold = None
    detection: dict = {}
    warning = None

    if len(values) < args.min_samples:
        status = "insufficient_samples"
        warning = (
            f"Need at least {args.min_samples} samples for cutoff "
            f"(have {len(values)} eligible)"
        )
        if override is not None:
            threshold = float(override)
            status = "user_threshold"
            warning = None
    elif override is not None:
        threshold = float(override)
        status = "user_threshold"
        detection = find_bimodal_threshold(values)
    else:
        detection = find_bimodal_threshold(values)
        if detection["status"] == "bimodal":
            threshold = detection["threshold"]
            status = "bimodal"
        else:
            status = "not_bimodal"
            warning = "Richness density is not bimodal; LGC/HGC class left empty"

    for row in samples:
        row["gene_class"] = classify(float(row["richness_value"]), threshold)

    extra_keys = sorted({k for row in samples for k in row.get("extra_richness", {})})
    header = [
        "sample",
        "input_reads",
        "post_qc",
        "post_host",
        "aligned",
        "mapped_frac",
        f"richness_{args.downsample_depth}",
        *[f"richness_{k}" for k in extra_keys],
        "below_depth",
        "class",
    ]
    lines = ["\t".join(header)]
    for row in samples:
        rec = [
            row["sample"],
            str(row["input_reads"]),
            str(row["post_qc"]),
            str(row["post_host"]),
            str(row["aligned"]),
            f"{row['mapped_frac']:.6g}",
            str(row["richness_value"]),
            *[str(row.get("extra_richness", {}).get(k, "")) for k in extra_keys],
            "true" if row["below_depth"] else "false",
            row["gene_class"],
        ]
        lines.append("\t".join(rec))
    args.out_tsv.write_text("\n".join(lines) + "\n")

    payload = {
        "status": status,
        "threshold": threshold,
        "n_samples": len(samples),
        "n_eligible": len(eligible),
        "min_samples_for_cutoff": args.min_samples,
        "keep_below_depth": args.keep_below_depth,
        "downsample_depth": args.downsample_depth,
        "bandwidth_method": "scott",
        "bandwidth": detection.get("bandwidth"),
        "n_modes": detection.get("n_modes"),
        "modes": [
            {"richness": m["richness"], "density": m["density"]}
            for m in detection.get("modes", [])
        ],
        "warning": warning,
        "note": (
            "Do not reuse the 621,808-gene cutoff from Guillén et al. 2019; "
            "that value is cohort-specific."
        ),
    }
    args.out_json.write_text(json.dumps(payload, indent=2) + "\n")

    grid_x = detection.get("grid_x") or list(range(len(values) or 1))
    grid_y = detection.get("grid_y") or [0.0] * len(grid_x)
    title = f"Gene richness density at {args.downsample_depth} units ({status})"
    write_svg(args.out_svg, grid_x, grid_y, values, threshold, title)
    if not write_png_matplotlib(args.out_png, grid_x, grid_y, values, threshold, title):
        write_fallback_png(args.out_png)

    if args.out_mqc:
        write_mqc_table(args.out_mqc, samples, args.downsample_depth)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
