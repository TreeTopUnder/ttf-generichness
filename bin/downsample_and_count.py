#!/usr/bin/env python3
"""Count unique IGC alignments, downsample, and compute gene richness.

A mapping *unit* is one fragment (unique QNAME, default) or one read
(QNAME plus mate). Downsampling draws a single seeded permutation of units
and takes prefixes of that permutation for every requested depth, so the
1M subset is nested in the 10M subset.

Gene presence uses min_reads_per_gene retained units mapping to the gene
(each alignment of a retained unit counts). Copy number is count / gene
length; relative abundance is copy number / sum(copy numbers), as in
Guillén, Noguera-Julian et al., Mucosal Immunology 2019.
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable


def parse_sq_lengths(lines: Iterable[str]) -> dict[str, int]:
    lengths: dict[str, int] = {}
    for line in lines:
        if not line.startswith("@SQ"):
            continue
        name = None
        ln = None
        for field in line.rstrip("\n").split("\t")[1:]:
            if field.startswith("SN:"):
                name = field[3:]
            elif field.startswith("LN:"):
                ln = int(field[3:])
        if name is not None and ln is not None:
            lengths[name] = ln
    return lengths


def unit_id(qname: str, flag: int, count_unit: str) -> str:
    if count_unit == "fragment":
        return qname
    if flag & 64:
        return f"{qname}/1"
    if flag & 128:
        return f"{qname}/2"
    return qname


def parse_alignments(
    sam_path: Path,
    min_mapq: int,
    count_unit: str,
) -> tuple[dict[str, list[str]], dict[str, int], int]:
    """Return unit -> gene list, gene lengths, and alignments kept."""
    unit_genes: dict[str, list[str]] = defaultdict(list)
    lengths: dict[str, int] = {}
    kept = 0
    opener = gzip.open if str(sam_path).endswith(".gz") else open
    with opener(sam_path, "rt") as handle:
        header_lines: list[str] = []
        for line in handle:
            if line.startswith("@"):
                header_lines.append(line)
                continue
            if not line.strip():
                continue
            cols = line.split("\t")
            if len(cols) < 5:
                continue
            qname, flag_s, rname, _pos, mapq_s = cols[0], cols[1], cols[2], cols[3], cols[4]
            try:
                flag = int(flag_s)
                mapq = int(mapq_s)
            except ValueError:
                continue
            if flag & 4:
                continue
            if flag & 256 or flag & 2048:
                continue
            if mapq < min_mapq:
                continue
            if rname in (".", "*"):
                continue
            uid = unit_id(qname, flag, count_unit)
            unit_genes[uid].append(rname)
            kept += 1
        lengths.update(parse_sq_lengths(header_lines))
    return dict(unit_genes), lengths, kept


def downsample_units(unit_ids: list[str], seed: int) -> list[str]:
    shuffled = list(unit_ids)
    random.Random(seed).shuffle(shuffled)
    return shuffled


def counts_for_units(unit_genes: dict[str, list[str]], selected: Iterable[str]) -> Counter:
    counts: Counter = Counter()
    for uid in selected:
        for gene in unit_genes.get(uid, []):
            counts[gene] += 1
    return counts


def richness_from_counts(counts: Counter, min_reads_per_gene: int) -> int:
    return sum(1 for n in counts.values() if n >= min_reads_per_gene)


def relative_abundance(counts: Counter, lengths: dict[str, int], min_reads_per_gene: int) -> list[tuple[str, int, int, float, float]]:
    rows = []
    copy_numbers = []
    genes = []
    for gene, n in sorted(counts.items()):
        if n < min_reads_per_gene:
            continue
        length = lengths.get(gene, 0)
        copy = (n / length) if length else 0.0
        genes.append((gene, n, length, copy))
        copy_numbers.append(copy)
    total = sum(copy_numbers)
    for gene, n, length, copy in genes:
        rel = (copy / total) if total else 0.0
        rows.append((gene, n, length, copy, rel))
    return rows


def write_gene_table(path: Path, rows: list[tuple[str, int, int, float, float]]) -> None:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as handle:
        handle.write("gene_id\tcount\tlength\tcopy_number\trel_abundance\n")
        for gene, n, length, copy, rel in rows:
            handle.write(f"{gene}\t{n}\t{length}\t{copy:.10g}\t{rel:.10g}\n")


def parse_int_file(path: Path | None) -> int:
    if path is None or not path.exists():
        return 0
    text = path.read_text().strip().splitlines()
    if not text:
        return 0
    return int(float(text[0].split()[0]))


def parse_depths(primary: int, extra: str) -> list[int]:
    depths = [primary]
    for token in extra.split(","):
        token = token.strip()
        if not token:
            continue
        value = int(token)
        if value not in depths:
            depths.append(value)
    return depths


def parse_rarefaction_depths(raw: str) -> list[int]:
    depths: list[int] = []
    if not raw:
        return depths
    for token in raw.split(","):
        token = token.strip()
        if not token:
            continue
        value = int(token)
        if value <= 0:
            continue
        if value not in depths:
            depths.append(value)
    return depths


def incremental_richness(
    unit_genes: dict[str, list[str]],
    shuffled: list[str],
    targets: list[int],
    min_reads_per_gene: int,
) -> dict[int, int]:
    """Gene richness at nested prefixes of ``shuffled``.

    ``targets`` must be sorted unique depths in ``1..len(shuffled)``.
    Each alignment of a retained unit counts, matching ``counts_for_units``.
    """
    results: dict[int, int] = {}
    if not targets:
        return results
    counts: Counter = Counter()
    present = 0
    target_i = 0
    n_units = len(shuffled)
    for i, uid in enumerate(shuffled, start=1):
        for gene in unit_genes.get(uid, []):
            prev = counts[gene]
            nxt = prev + 1
            counts[gene] = nxt
            if prev < min_reads_per_gene <= nxt:
                present += 1
        while target_i < len(targets) and targets[target_i] == i:
            results[targets[target_i]] = present
            target_i += 1
        if target_i >= len(targets):
            break
    while target_i < len(targets):
        depth = targets[target_i]
        results[depth] = present if depth <= n_units else present
        target_i += 1
    return results


def mean_sd(values: list[float]) -> tuple[float, float]:
    n = len(values)
    if n == 0:
        return 0.0, 0.0
    mean = sum(values) / n
    if n == 1:
        return mean, 0.0
    var = sum((x - mean) ** 2 for x in values) / (n - 1)
    return mean, math.sqrt(var) if var > 0 else 0.0


def rarefaction_rows(
    unit_genes: dict[str, list[str]],
    sample: str,
    requested: list[int],
    seed: int,
    replicates: int,
    min_reads_per_gene: int,
) -> list[dict]:
    """Long-format rarefaction points; depths above available are omitted."""
    units = list(unit_genes.keys())
    n_units = len(units)
    replicates = max(1, int(replicates))
    observed = [d for d in requested if d <= n_units]
    targets = sorted(set(observed) | ({n_units} if n_units > 0 else set()))
    if n_units == 0:
        return [
            {
                "sample": sample,
                "depth": 0,
                "replicate": 1,
                "n_genes": 0,
                "n_genes_mean": 0.0,
                "n_genes_sd": 0.0,
                "is_full_depth": True,
            }
        ]

    per_rep: dict[int, list[int]] = {d: [] for d in targets}
    for rep in range(1, replicates + 1):
        shuffled = downsample_units(units, seed + (rep - 1))
        richness = incremental_richness(unit_genes, shuffled, targets, min_reads_per_gene)
        for depth in targets:
            per_rep[depth].append(int(richness.get(depth, 0)))

    rows: list[dict] = []
    for depth in targets:
        values = per_rep[depth]
        avg, sd = mean_sd([float(v) for v in values])
        is_full = depth == n_units
        for rep_i, n_genes in enumerate(values, start=1):
            rows.append(
                {
                    "sample": sample,
                    "depth": depth,
                    "replicate": rep_i,
                    "n_genes": n_genes,
                    "n_genes_mean": avg,
                    "n_genes_sd": sd,
                    "is_full_depth": is_full,
                }
            )
    return rows


def write_rarefaction_tsv(path: Path, rows: list[dict]) -> None:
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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sam", required=True, type=Path)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--min-mapq", type=int, default=20)
    parser.add_argument("--count-unit", choices=("fragment", "read"), default="fragment")
    parser.add_argument("--downsample-depth", type=int, default=10_000_000)
    parser.add_argument("--extra-depths", default="1000000")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--min-reads-per-gene", type=int, default=1)
    parser.add_argument("--input-reads", type=int, default=None)
    parser.add_argument("--post-qc", type=int, default=None)
    parser.add_argument("--post-host", type=int, default=None)
    parser.add_argument("--input-reads-file", type=Path, default=None)
    parser.add_argument("--post-qc-file", type=Path, default=None)
    parser.add_argument("--post-host-file", type=Path, default=None)
    parser.add_argument("--single-end", action="store_true")
    parser.add_argument("--gene-counts", type=Path, required=True)
    parser.add_argument("--stats-tsv", type=Path, required=True)
    parser.add_argument("--stats-json", type=Path, required=True)
    parser.add_argument(
        "--rarefaction-depths",
        default="",
        help="Comma-separated aligned-unit depths to probe. Depths above available are omitted.",
    )
    parser.add_argument("--rarefaction-seed", type=int, default=None)
    parser.add_argument("--rarefaction-replicates", type=int, default=1)
    parser.add_argument("--rarefaction-tsv", type=Path, default=None)
    args = parser.parse_args(argv)

    input_reads = args.input_reads if args.input_reads is not None else parse_int_file(args.input_reads_file)
    post_qc = args.post_qc if args.post_qc is not None else parse_int_file(args.post_qc_file)
    post_host = args.post_host if args.post_host is not None else parse_int_file(args.post_host_file)

    unit_genes, lengths, n_alignments = parse_alignments(args.sam, args.min_mapq, args.count_unit)
    units = list(unit_genes.keys())
    n_units = len(units)
    shuffled = downsample_units(units, args.seed)

    depths = parse_depths(args.downsample_depth, args.extra_depths)
    richness = {}
    primary_counts: Counter = Counter()
    below_depth = n_units < args.downsample_depth
    for depth in depths:
        selected = shuffled[:depth]
        counts = counts_for_units(unit_genes, selected)
        richness[str(depth)] = richness_from_counts(counts, args.min_reads_per_gene)
        if depth == args.downsample_depth:
            primary_counts = counts

    rows = relative_abundance(primary_counts, lengths, args.min_reads_per_gene)
    write_gene_table(args.gene_counts, rows)

    full_counts = counts_for_units(unit_genes, units)
    richness_available = richness_from_counts(full_counts, args.min_reads_per_gene)

    if args.count_unit == "fragment" and not args.single_end:
        post_host_units = post_host // 2 if post_host else 0
    else:
        post_host_units = post_host
    mapped_frac = (n_units / post_host_units) if post_host_units else 0.0

    stats = {
        "sample": args.sample,
        "input_reads": input_reads,
        "post_qc": post_qc,
        "post_host": post_host,
        "aligned": n_units,
        "aligned_alignments": n_alignments,
        "mapped_frac": mapped_frac,
        "below_depth": below_depth,
        "count_unit": args.count_unit,
        "downsample_depth": args.downsample_depth,
        "seed": args.seed,
        "richness": richness,
        "n_genes_present": richness.get(str(args.downsample_depth), 0),
        "n_units_available": n_units,
        "richness_available": richness_available,
    }
    args.stats_json.write_text(json.dumps(stats, indent=2) + "\n")

    richness_cols = [f"richness_{d}" for d in depths]
    header = [
        "sample",
        "input_reads",
        "post_qc",
        "post_host",
        "aligned",
        "mapped_frac",
        "below_depth",
        *richness_cols,
    ]
    values = [
        args.sample,
        str(input_reads),
        str(post_qc),
        str(post_host),
        str(n_units),
        f"{mapped_frac:.6g}",
        "true" if below_depth else "false",
        *[str(richness[str(d)]) for d in depths],
    ]
    args.stats_tsv.write_text("\t".join(header) + "\n" + "\t".join(values) + "\n")

    if args.rarefaction_tsv is not None:
        if args.rarefaction_replicates < 1:
            raise SystemExit("--rarefaction-replicates must be >= 1")
        raf_seed = args.seed if args.rarefaction_seed is None else args.rarefaction_seed
        raf_rows = rarefaction_rows(
            unit_genes,
            args.sample,
            parse_rarefaction_depths(args.rarefaction_depths),
            raf_seed,
            args.rarefaction_replicates,
            args.min_reads_per_gene,
        )
        write_rarefaction_tsv(args.rarefaction_tsv, raf_rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
