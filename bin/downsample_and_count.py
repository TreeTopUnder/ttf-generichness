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
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
