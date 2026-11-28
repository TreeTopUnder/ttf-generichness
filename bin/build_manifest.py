#!/usr/bin/env python3
"""Build md5sums.txt and manifest.json for ttf-generichness outputs."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Iterable

CHUNK = 1024 * 1024


def md5_file(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        while True:
            chunk = handle.read(CHUNK)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def parse_versions(paths: Iterable[Path]) -> dict[str, str]:
    tools: dict[str, str] = {}
    for path in paths:
        if not path or not path.exists() or not path.is_file():
            continue
        for raw in path.read_text().splitlines():
            line = raw.rstrip()
            if not line or line.startswith("#"):
                continue
            if line.endswith(":") and not line.startswith(" "):
                continue
            if ":" in line:
                key, value = line.split(":", 1)
                key = key.strip().strip('"').strip("'")
                value = value.strip().strip('"').strip("'")
                if value:
                    tools[key] = value
    return tools


def collect(paths: Iterable[Path]) -> list[Path]:
    files: list[Path] = []
    for path in paths:
        if path is None:
            continue
        if path.is_file():
            files.append(path)
        elif path.is_dir():
            for child in sorted(path.rglob("*")):
                if child.is_file():
                    files.append(child)
    return files


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--files", nargs="*", type=Path, default=[])
    parser.add_argument("--versions", nargs="*", type=Path, default=[])
    parser.add_argument("--pipeline-version", default="0.1.1")
    parser.add_argument("--aligner", default="bowtie2")
    parser.add_argument("--host-aligner", default="bowtie2")
    parser.add_argument("--count-unit", default="fragment")
    parser.add_argument("--downsample-depth", type=int, default=10_000_000)
    parser.add_argument("--doi", default="10.1038/s41385-018-0083-7")
    parser.add_argument("--md5sums", type=Path, default=Path("md5sums.txt"))
    parser.add_argument("--manifest", type=Path, default=Path("manifest.json"))
    parser.add_argument("--threshold-json", type=Path, default=None)
    args = parser.parse_args()

    hashed = []
    md5_lines = []
    for path in collect(args.files):
        rel = path.name
        checksum = md5_file(path)
        hashed.append({"path": rel, "size": path.stat().st_size, "md5": checksum})
        md5_lines.append(f"{checksum}  {rel}")
    args.md5sums.write_text("\n".join(md5_lines) + ("\n" if md5_lines else ""))

    tools = parse_versions(args.versions)
    tools["ttf-generichness"] = args.pipeline_version

    threshold = None
    cutoff_status = None
    if args.threshold_json and args.threshold_json.exists():
        payload = json.loads(args.threshold_json.read_text())
        threshold = payload.get("threshold")
        cutoff_status = payload.get("status")

    manifest = {
        "pipeline": "ttf-generichness",
        "version": args.pipeline_version,
        "doi": args.doi,
        "research_use_only": True,
        "aligner": args.aligner,
        "host_aligner": args.host_aligner,
        "count_unit": args.count_unit,
        "downsample_depth": args.downsample_depth,
        "cutoff_status": cutoff_status,
        "richness_threshold": threshold,
        "tool_versions": tools,
        "files": hashed,
    }
    args.manifest.write_text(json.dumps(manifest, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
