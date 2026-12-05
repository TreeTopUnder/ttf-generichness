#!/usr/bin/env python3
"""Unit tests for ttf-generichness helper scripts and JSON schemas."""
from __future__ import annotations

import importlib.util
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


CUTOFF = load_module("estimate_cutoff", BIN / "estimate_cutoff.py")
COUNT = load_module("downsample_and_count", BIN / "downsample_and_count.py")
PLOT = load_module("plot_rarefaction", BIN / "plot_rarefaction.py")


class CutoffTests(unittest.TestCase):
    def test_bimodal_finds_valley_between_modes(self) -> None:
        rng = random.Random(0)
        low = [rng.gauss(200_000, 8_000) for _ in range(40)]
        high = [rng.gauss(800_000, 8_000) for _ in range(40)]
        values = low + high
        result = CUTOFF.find_bimodal_threshold(values)
        self.assertEqual(result["status"], "bimodal")
        self.assertGreaterEqual(result["n_modes"], 2)
        self.assertIsNotNone(result["threshold"])
        self.assertGreater(result["threshold"], 300_000)
        self.assertLess(result["threshold"], 700_000)

    def test_unimodal_is_not_bimodal(self) -> None:
        rng = random.Random(1)
        values = [rng.gauss(500_000, 12_000) for _ in range(50)]
        result = CUTOFF.find_bimodal_threshold(values)
        self.assertEqual(result["status"], "not_bimodal")
        self.assertIsNone(result["threshold"])

    def test_cli_labels_lgc_hgc_and_override(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-cutoff-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        stats = []
        for i, richness in enumerate([100, 110, 120, 130, 900, 910, 920, 930, 940, 950]):
            path = tmp / f"s{i}.json"
            path.write_text(
                json.dumps(
                    {
                        "sample": f"s{i}",
                        "input_reads": 100,
                        "post_qc": 90,
                        "post_host": 80,
                        "aligned": 70,
                        "mapped_frac": 0.8,
                        "below_depth": False,
                        "richness": {"50": richness, "20": richness // 2},
                    }
                )
            )
            stats.append(path)
        out_tsv = tmp / "gene_richness.tsv"
        out_json = tmp / "threshold.json"
        cmd = [
            sys.executable,
            str(BIN / "estimate_cutoff.py"),
            "--stats",
            *[str(p) for p in stats],
            "--downsample-depth",
            "50",
            "--min-samples",
            "10",
            "--out-tsv",
            str(out_tsv),
            "--out-json",
            str(out_json),
            "--out-png",
            str(tmp / "d.png"),
            "--out-svg",
            str(tmp / "d.svg"),
            "--out-mqc",
            str(tmp / "mqc.tsv"),
        ]
        subprocess.check_call(cmd)
        payload = json.loads(out_json.read_text())
        self.assertEqual(payload["status"], "bimodal")
        self.assertTrue(tmp.joinpath("d.svg").exists())
        table = out_tsv.read_text().splitlines()
        self.assertIn("class", table[0])
        classes = [line.split("\t")[-1] for line in table[1:]]
        self.assertIn("LGC", classes)
        self.assertIn("HGC", classes)

        out_json2 = tmp / "threshold_user.json"
        subprocess.check_call(
            cmd
            + [
                "--richness-threshold",
                "500",
                "--out-json",
                str(out_json2),
                "--out-tsv",
                str(tmp / "t2.tsv"),
            ]
        )
        payload2 = json.loads(out_json2.read_text())
        self.assertEqual(payload2["status"], "user_threshold")
        self.assertEqual(payload2["threshold"], 500)

    def test_unimodal_cli_leaves_class_empty(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-uni-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        stats = []
        rng = random.Random(2)
        for i in range(40):
            path = tmp / f"s{i}.json"
            path.write_text(
                json.dumps(
                    {
                        "sample": f"s{i}",
                        "input_reads": 10,
                        "post_qc": 10,
                        "post_host": 10,
                        "aligned": 10,
                        "mapped_frac": 1.0,
                        "below_depth": False,
                        "richness": {"50": int(rng.gauss(500, 15))},
                    }
                )
            )
            stats.append(path)
        out_json = tmp / "threshold.json"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "estimate_cutoff.py"),
                "--stats",
                *[str(p) for p in stats],
                "--downsample-depth",
                "50",
                "--min-samples",
                "10",
                "--out-tsv",
                str(tmp / "gene_richness.tsv"),
                "--out-json",
                str(out_json),
                "--out-png",
                str(tmp / "d.png"),
                "--out-svg",
                str(tmp / "d.svg"),
            ]
        )
        payload = json.loads(out_json.read_text())
        self.assertEqual(payload["status"], "not_bimodal")
        self.assertIsNone(payload["threshold"])
        classes = [line.split("\t")[-1] for line in (tmp / "gene_richness.tsv").read_text().splitlines()[1:]]
        self.assertTrue(all(c == "" for c in classes))


class CountDownsampleTests(unittest.TestCase):
    def _sam(self, path: Path) -> None:
        lines = [
            "@HD\tVN:1.6\tSO:unsorted",
            "@SQ\tSN:geneA\tLN:100",
            "@SQ\tSN:geneB\tLN:200",
            "@SQ\tSN:geneC\tLN:50",
        ]
        # 6 fragments: 4 to geneA (PE both mates), 1 to geneB, 1 split A/B
        for i in range(4):
            q = f"fragA{i}"
            lines.append(f"{q}\t99\tgeneA\t1\t30\t10M\t=\t50\t60\tACGTACGTAC\tIIIIIIIIII")
            lines.append(f"{q}\t147\tgeneA\t50\t30\t10M\t=\t1\t-60\tACGTACGTAC\tIIIIIIIIII")
        lines.append("fragB0\t99\tgeneB\t1\t40\t10M\t=\t50\t60\tACGTACGTAC\tIIIIIIIIII")
        lines.append("fragB0\t147\tgeneB\t50\t40\t10M\t=\t1\t-60\tACGTACGTAC\tIIIIIIIIII")
        lines.append("fragAB\t99\tgeneA\t1\t25\t10M\t=\t50\t60\tACGTACGTAC\tIIIIIIIIII")
        lines.append("fragAB\t147\tgeneB\t50\t25\t10M\t=\t1\t-60\tACGTACGTAC\tIIIIIIIIII")
        # secondary / low MAPQ / unmapped must be ignored
        lines.append("fragA0\t256\tgeneC\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII")
        lines.append("lowq\t0\tgeneC\t1\t5\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII")
        lines.append("unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII")
        path.write_text("\n".join(lines) + "\n")

    def _run(self, tmp: Path, extra: list[str], seed: int = 42) -> dict:
        sam = tmp / "hits.sam"
        self._sam(sam)
        stats_json = tmp / f"stats_{seed}.json"
        cmd = [
            sys.executable,
            str(BIN / "downsample_and_count.py"),
            "--sam",
            str(sam),
            "--sample",
            "s1",
            "--min-mapq",
            "20",
            "--count-unit",
            "fragment",
            "--downsample-depth",
            "4",
            "--extra-depths",
            "2",
            "--seed",
            str(seed),
            "--min-reads-per-gene",
            "1",
            "--input-reads",
            "20",
            "--post-qc",
            "18",
            "--post-host",
            "16",
            "--gene-counts",
            str(tmp / f"genes_{seed}.tsv.gz"),
            "--stats-tsv",
            str(tmp / f"stats_{seed}.tsv"),
            "--stats-json",
            str(stats_json),
            *extra,
        ]
        subprocess.check_call(cmd)
        return json.loads(stats_json.read_text())

    def test_seed_is_deterministic_and_extra_depth_nested(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-count-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        a = self._run(tmp, [], seed=42)
        b = self._run(tmp, [], seed=42)
        self.assertEqual(a["richness"], b["richness"])
        self.assertEqual(a["aligned"], 6)
        self.assertFalse(a["below_depth"])
        self.assertIn("4", a["richness"])
        self.assertIn("2", a["richness"])
        self.assertGreaterEqual(a["richness"]["4"], a["richness"]["2"])
        other = self._run(tmp, [], seed=99)
        # Different seed may or may not change richness on this tiny set; aligned stays 6.
        self.assertEqual(other["aligned"], 6)

    def test_below_depth_flag(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-below-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        sam = tmp / "hits.sam"
        self._sam(sam)
        stats_json = tmp / "stats.json"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "downsample_and_count.py"),
                "--sam",
                str(sam),
                "--sample",
                "s1",
                "--downsample-depth",
                "100",
                "--extra-depths",
                "2",
                "--seed",
                "42",
                "--gene-counts",
                str(tmp / "genes.tsv.gz"),
                "--stats-tsv",
                str(tmp / "stats.tsv"),
                "--stats-json",
                str(stats_json),
            ]
        )
        payload = json.loads(stats_json.read_text())
        self.assertTrue(payload["below_depth"])
        self.assertEqual(payload["aligned"], 6)

    def test_read_unit_counts_mates_separately(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-read-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        payload = self._run(tmp, ["--count-unit", "read"], seed=1)
        self.assertEqual(payload["count_unit"], "read")
        self.assertEqual(payload["aligned"], 12)

    def test_rarefaction_skips_above_available_and_matches_full_depth(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-raf-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        sam = tmp / "hits.sam"
        self._sam(sam)
        stats_json = tmp / "stats.json"
        raf = tmp / "rarefaction.tsv"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "downsample_and_count.py"),
                "--sam",
                str(sam),
                "--sample",
                "s1",
                "--downsample-depth",
                "4",
                "--extra-depths",
                "2",
                "--seed",
                "42",
                "--gene-counts",
                str(tmp / "genes.tsv.gz"),
                "--stats-tsv",
                str(tmp / "stats.tsv"),
                "--stats-json",
                str(stats_json),
                "--rarefaction-depths",
                "2,4,100",
                "--rarefaction-seed",
                "7",
                "--rarefaction-replicates",
                "1",
                "--rarefaction-tsv",
                str(raf),
            ]
        )
        payload = json.loads(stats_json.read_text())
        self.assertEqual(payload["aligned"], 6)
        self.assertGreater(payload["richness_available"], 0)
        rows = []
        for line in raf.read_text().splitlines()[1:]:
            if line.strip():
                rec = dict(zip(
                    ["sample", "depth", "replicate", "n_genes", "n_genes_mean", "n_genes_sd", "is_full_depth"],
                    line.split("\t"),
                ))
                rows.append(rec)
        depths = [int(r["depth"]) for r in rows]
        self.assertNotIn(100, depths)
        self.assertIn(2, depths)
        self.assertIn(4, depths)
        self.assertIn(6, depths)
        full = [r for r in rows if r["is_full_depth"] == "true"]
        self.assertEqual(len(full), 1)
        self.assertEqual(int(full[0]["depth"]), 6)
        self.assertEqual(int(full[0]["n_genes"]), payload["richness_available"])
        ordered = sorted((int(r["depth"]), int(r["n_genes"])) for r in rows)
        genes = [n for _d, n in ordered]
        self.assertEqual(genes, sorted(genes))

    def test_rarefaction_does_not_change_downsample_richness(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-raf-compat-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        without = self._run(tmp, [], seed=42)
        sam = tmp / "hits.sam"
        stats_json = tmp / "stats_raf.json"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "downsample_and_count.py"),
                "--sam",
                str(sam),
                "--sample",
                "s1",
                "--min-mapq",
                "20",
                "--count-unit",
                "fragment",
                "--downsample-depth",
                "4",
                "--extra-depths",
                "2",
                "--seed",
                "42",
                "--min-reads-per-gene",
                "1",
                "--input-reads",
                "20",
                "--post-qc",
                "18",
                "--post-host",
                "16",
                "--gene-counts",
                str(tmp / "genes_raf.tsv.gz"),
                "--stats-tsv",
                str(tmp / "stats_raf.tsv"),
                "--stats-json",
                str(stats_json),
                "--rarefaction-depths",
                "1,2,4,8",
                "--rarefaction-seed",
                "99",
                "--rarefaction-replicates",
                "3",
                "--rarefaction-tsv",
                str(tmp / "rarefaction.tsv"),
            ]
        )
        with_raf = json.loads(stats_json.read_text())
        self.assertEqual(without["richness"], with_raf["richness"])
        self.assertEqual(without["n_genes_present"], with_raf["n_genes_present"])
        self.assertEqual(without["below_depth"], with_raf["below_depth"])
        self.assertEqual(without["aligned"], with_raf["aligned"])
        raf_header, *raf_rows = tmp.joinpath("rarefaction.tsv").read_text().splitlines()
        cols = raf_header.split("\t")
        parsed = [dict(zip(cols, line.split("\t"))) for line in raf_rows if line.strip()]
        self.assertTrue(any(int(r["replicate"]) == 3 for r in parsed))
        self.assertTrue(all(float(r["n_genes_sd"]) >= 0 for r in parsed))

    def test_rarefaction_incremental_matches_naive_prefixes(self) -> None:
        unit_genes = {"a": ["g1"], "b": ["g1", "g2"], "c": ["g3"], "d": ["g2"]}
        shuffled = ["b", "a", "d", "c"]
        targets = [1, 2, 4]
        got = COUNT.incremental_richness(unit_genes, shuffled, targets, 1)
        for depth in targets:
            naive = COUNT.richness_from_counts(
                COUNT.counts_for_units(unit_genes, shuffled[:depth]), 1
            )
            self.assertEqual(got[depth], naive)

    def test_relative_abundance_sums_to_one(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-abund-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        self._run(tmp, [], seed=42)
        import gzip

        rows = []
        with gzip.open(tmp / "genes_42.tsv.gz", "rt") as handle:
            header = handle.readline()
            self.assertIn("rel_abundance", header)
            for line in handle:
                rows.append(line.rstrip().split("\t"))
        total = sum(float(r[4]) for r in rows)
        self.assertAlmostEqual(total, 1.0, places=6)

    def test_count_fastq(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-fq-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        fq = tmp / "s.fastq"
        fq.write_text("@a\nACGT\n+\nIIII\n@b\nGG\n+\nII\n")
        out = tmp / "n.txt"
        subprocess.check_call(
            [sys.executable, str(BIN / "count_fastq.py"), str(fq), "--out", str(out)]
        )
        self.assertEqual(out.read_text().strip(), "2")


class RarefactionPlotTests(unittest.TestCase):
    def test_merge_omits_na_and_writes_outputs(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-plot-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        a = tmp / "a.tsv"
        b = tmp / "b.tsv"
        a.write_text(
            "sample\tdepth\treplicate\tn_genes\tn_genes_mean\tn_genes_sd\tis_full_depth\n"
            "sampleA\t10\t1\t2\t2\t0\tfalse\n"
            "sampleA\t20\t1\t4\t4\t0\ttrue\n"
        )
        b.write_text(
            "sample\tdepth\treplicate\tn_genes\tn_genes_mean\tn_genes_sd\tis_full_depth\n"
            "sampleB\t10\t1\t1\t1\t0\tfalse\n"
            "sampleB\t20\t1\tNA\tNA\t0\tfalse\n"
            "sampleB\t15\t1\t3\t3\t0\ttrue\n"
        )
        out_tsv = tmp / "rarefaction_curves.tsv"
        out_png = tmp / "rarefaction_curves.png"
        out_svg = tmp / "rarefaction_curves.svg"
        out_mqc = tmp / "rarefaction_curves_mqc.json"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "plot_rarefaction.py"),
                "--tables",
                str(a),
                str(b),
                "--out-tsv",
                str(out_tsv),
                "--out-png",
                str(out_png),
                "--out-svg",
                str(out_svg),
                "--out-mqc",
                str(out_mqc),
            ]
        )
        parsed = PLOT.read_tables([a, b])
        self.assertEqual({r["sample"] for r in parsed}, {"sampleA", "sampleB"})
        self.assertEqual(len(parsed), 4)
        merged = out_tsv.read_text()
        self.assertIn("sampleA", merged)
        self.assertIn("sampleB", merged)
        self.assertNotIn("\tNA\t", merged)
        payload = json.loads(out_mqc.read_text())
        self.assertEqual(payload["plot_type"], "linegraph")
        self.assertEqual(payload["id"], "rarefaction_curves")
        self.assertIn("sampleA", payload["data"])
        self.assertNotIn("20", payload["data"]["sampleB"])
        self.assertGreater(out_png.stat().st_size, 32)
        self.assertTrue(out_png.read_bytes().startswith(b"\x89PNG"))
        self.assertIn("<svg", out_svg.read_text())


class SchemaTests(unittest.TestCase):
    def test_schemas_are_valid_json_schema(self) -> None:
        try:
            from jsonschema.validators import validator_for
        except ImportError as exc:  # pragma: no cover
            self.skipTest(f"jsonschema is not installed: {exc}")

        for rel in ("nextflow_schema.json", "assets/schema_input.json"):
            path = ROOT / rel
            with path.open() as handle:
                schema = json.load(handle)
            validator_for(schema).check_schema(schema)
            self.assertIn("$schema", schema)
            self.assertEqual(schema["type"] in {"object", "array"}, True)

    def test_input_schema_is_fastq_contract(self) -> None:
        schema = json.loads((ROOT / "assets" / "schema_input.json").read_text())
        props = schema["items"]["properties"]
        self.assertEqual(set(props), {"sample", "fastq_1", "fastq_2"})
        self.assertEqual(props["sample"]["pattern"], "^[A-Za-z0-9._-]{1,100}$")
        self.assertEqual(props["sample"]["meta"], ["id"])
        self.assertIn("fastq|fq", props["fastq_1"]["pattern"])
        self.assertNotEqual(props["fastq_1"].get("format"), "file-path")
        self.assertNotIn("fastq_2", schema["items"]["required"])

    def test_nextflow_schema_exposes_required_params(self) -> None:
        schema = json.loads((ROOT / "nextflow_schema.json").read_text())
        defs = schema.get("$defs") or schema.get("definitions")
        self.assertIsNotNone(defs)
        props = {}
        for group in defs.values():
            props.update(group.get("properties", {}))
        for key in [
            "input",
            "outdir",
            "aligner",
            "host_aligner",
            "host_bowtie2_index",
            "host_bwa_index",
            "host_fasta",
            "skip_host_removal",
            "host_min_mapq",
            "igc_bwa_index",
            "igc_bowtie2_index",
            "igc_fasta",
            "trim_leading",
            "trim_trailing",
            "trim_window_size",
            "trim_window_quality",
            "trim_minlen",
            "adapter_fasta",
            "min_mapq",
            "count_unit",
            "downsample_depth",
            "extra_depths",
            "rarefaction_depths",
            "rarefaction_seed",
            "rarefaction_replicates",
            "seed",
            "keep_below_depth",
            "min_reads_per_gene",
            "min_samples_for_cutoff",
            "richness_threshold",
        ]:
            self.assertIn(key, props)
        self.assertEqual(props["aligner"]["default"], "bowtie2")
        self.assertEqual(props["host_aligner"]["default"], "bowtie2")
        self.assertEqual(props["host_aligner"]["enum"], ["bowtie2", "bwa"])
        self.assertEqual(props["host_min_mapq"]["default"], 20)
        self.assertEqual(props["downsample_depth"]["default"], 10000000)
        self.assertEqual(
            props["rarefaction_depths"]["default"],
            "100000,250000,500000,1000000,2000000,5000000,10000000,20000000",
        )
        self.assertEqual(props["rarefaction_seed"]["default"], 42)
        self.assertEqual(props["rarefaction_replicates"]["default"], 1)
        self.assertEqual(props["count_unit"]["default"], "fragment")
        self.assertEqual(props["trim_leading"]["default"], 30)
        self.assertEqual(props["min_mapq"]["default"], 20)
        self.assertFalse(props["keep_below_depth"]["default"])
        self.assertEqual(props["input"].get("schema"), "assets/schema_input.json")
        self.assertIn("outdir", defs["input_output_options"]["required"])
        self.assertNotIn("input", defs["input_output_options"]["required"])

    def test_nextflow_config_manifest_and_test_profile(self) -> None:
        config = (ROOT / "nextflow.config").read_text()
        self.assertIn("name            = 'ttf-generichness'", config)
        self.assertIn("version         = '0.2.0'", config)
        self.assertIn("rarefaction_depths", config)
        self.assertIn("rarefaction_seed", config)
        self.assertIn("rarefaction_replicates", config)
        self.assertIn("aligner                    = 'bowtie2'", config)
        self.assertIn("host_aligner               = 'bowtie2'", config)
        self.assertIn("host_bowtie2_index         = null", config)
        self.assertIn("host_min_mapq              = 20", config)
        self.assertNotIn("nf-schema", config)
        self.assertNotIn("nf-validation", config)
        self.assertNotRegex(config, r"validation\s*\{")
        self.assertIn("max_cpus                   = 8", config)
        self.assertIn("max_memory                 = '32.GB'", config)
        self.assertIn("max_time                   = '12.h'", config)
        self.assertIn("resourceLimits", config)
        self.assertIn("process.beforeScript = ''", config)
        test_config = (ROOT / "conf" / "test.config").read_text()
        self.assertIn("tests/fixtures/samplesheet.csv", test_config)
        self.assertIn("downsample_depth       = 50", test_config)
        self.assertIn("rarefaction_depths     = '10,20,50,100,1000'", test_config)
        self.assertIn("aligner                = 'bowtie2'", test_config)
        self.assertIn("host_aligner           = 'bowtie2'", test_config)
        self.assertIn("BOWTIE2_BUILD_HOST", test_config)
        self.assertIn("bwa_algorithm          = 'is'", test_config)
        self.assertNotIn("s3://codonyat", test_config)
        self.assertIn("workflow.stubRun", test_config)
        self.assertIn("max_cpus               = 2", test_config)
        self.assertIn("max_memory             = '4.GB'", test_config)
        base = (ROOT / "conf" / "base.config").read_text()
        high = base.split("withLabel: process_high")[1].split("withName:")[0]
        self.assertIn("cpus   = 8", high)
        self.assertIn("32.GB", high)
        self.assertIn("12.h", high)
        self.assertIn("BOWTIE2_ALIGN_HOST", base)
        self.assertIn("BOWTIE2_BUILD_HOST", base)
        readme = (ROOT / "README.md").read_text()
        self.assertIn("Bowtie2 is a substitute for the paper's BWA", readme)
        self.assertIn("Host removal defaults to Bowtie2", readme)
        self.assertIn("paper used bwa", readme.lower())
        self.assertIn("MAPQ > 20 roughly means", readme)
        self.assertIn("rarefaction_depths", readme)
        self.assertIn("rarefaction/rarefaction_curves.tsv", readme)
        self.assertIn("--host_aligner bwa", readme)
        self.assertIn("--aligner bwa", readme)
        workflow = (ROOT / "workflows" / "generichness.nf").read_text()
        self.assertIn("BOWTIE2_ALIGN as BOWTIE2_ALIGN_HOST", workflow)
        self.assertIn("BOWTIE2_BUILD as BOWTIE2_BUILD_HOST", workflow)
        self.assertIn("RAREFACTION_CURVES", workflow)
        self.assertIn("params.rarefaction_depths", workflow)
        self.assertIn("params.host_min_mapq", workflow)
        self.assertIn("resolveBowtie2Index", workflow)
        main_nf = (ROOT / "main.nf").read_text()
        self.assertNotIn("plugin/nf-schema", main_nf)
        self.assertNotIn("samplesheetToList", main_nf)
        self.assertNotIn("validateParameters", main_nf)
        self.assertNotIn("paramsSummaryLog", main_nf)
        self.assertNotIn("paramsHelp", main_nf)
        self.assertIn("splitCsv(header: true)", main_nf)
        self.assertIn("createReadsChannel", main_nf)
        host_filter = (ROOT / "modules" / "local" / "host_filter" / "main.nf").read_text()
        self.assertIn("host_q = (min_mapq as int) + 1", host_filter)
        self.assertIn("-q ${host_q}", host_filter)

    def test_synthetic_fastqs_are_phred33_pairs(self) -> None:
        import gzip

        r1_path = ROOT / "tests" / "data" / "sampleA_R1.fastq.gz"
        r2_path = ROOT / "tests" / "data" / "sampleA_R2.fastq.gz"
        r1 = gzip.open(r1_path, "rt").read().splitlines()
        r2 = gzip.open(r2_path, "rt").read().splitlines()
        self.assertGreaterEqual(len(r1), 8)
        self.assertEqual(len(r1), len(r2))
        names1 = [line[1:].split()[0] for line in r1[0::4]]
        names2 = [line[1:].split()[0] for line in r2[0::4]]
        self.assertEqual(names1, names2)
        self.assertGreaterEqual(len(r1[1]), 75)
        quals = set("".join(r1[3::4] + r2[3::4]))
        self.assertLess(min(ord(c) for c in quals), 59, "Trimmomatic needs a Phred+33-only quality char")


class ManifestTests(unittest.TestCase):
    def test_manifest_records_host_aligner(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="ttf-gr-manifest-"))
        self.addCleanup(shutil.rmtree, tmp, True)
        dummy = tmp / "gene_richness.tsv"
        dummy.write_text("sample\trichness_50\n")
        versions = tmp / "versions.yml"
        versions.write_text("bowtie2: 2.5.4\n")
        threshold = tmp / "threshold.json"
        threshold.write_text(json.dumps({"threshold": None, "status": "not_bimodal"}))
        manifest_path = tmp / "manifest.json"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "build_manifest.py"),
                "--files",
                str(dummy),
                "--versions",
                str(versions),
                "--threshold-json",
                str(threshold),
                "--pipeline-version",
                "0.1.1",
                "--aligner",
                "bowtie2",
                "--host-aligner",
                "bwa",
                "--count-unit",
                "fragment",
                "--downsample-depth",
                "50",
                "--md5sums",
                str(tmp / "md5sums.txt"),
                "--manifest",
                str(manifest_path),
            ]
        )
        payload = json.loads(manifest_path.read_text())
        self.assertEqual(payload["pipeline"], "ttf-generichness")
        self.assertEqual(payload["version"], "0.1.1")
        self.assertEqual(payload["aligner"], "bowtie2")
        self.assertEqual(payload["host_aligner"], "bwa")
        self.assertTrue(payload["research_use_only"])


if __name__ == "__main__":
    os.chdir(ROOT)
    unittest.main(verbosity=2)
