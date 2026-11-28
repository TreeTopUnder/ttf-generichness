#!/usr/bin/env python3
"""Generate tiny host/IGC FASTA and simulated PE FASTQ for the test profile."""
from __future__ import annotations

import gzip
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "tests" / "data"

N_GENES = 80
GENE_LEN = 180
READ_LEN = 80
FRAG_LEN = 160
SEED = 7


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1]


def random_seq(rng: random.Random, length: int, alphabet: str = "ACGT") -> str:
    return "".join(rng.choice(alphabet) for _ in range(length))


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                handle.write(seq[i : i + 60] + "\n")


def phred33_qual(length: int) -> str:
    # Mix characters below ASCII 59 so Trimmomatic can detect Phred+33.
    # All-'I' (73) sits in the Phred33/Phred64 overlap and fails auto-detect.
    # Keep ends at Q20 so LEADING:30/TRAILING:30 trim one base each, leaving
    # READ_LEN-2 >= MINLEN 75.
    if length < 3:
        return "5" * length
    return "5" + ("I" * (length - 2)) + "5"


def write_fastq_gz(path: Path, records: list[tuple[str, str]]) -> None:
    qual = phred33_qual(READ_LEN)
    with gzip.open(path, "wt") as handle:
        for name, seq in records:
            handle.write(f"@{name}\n{seq}\n+\n{qual}\n")


def pe_from_seq(seq: str, read_id: str) -> tuple[tuple[str, str], tuple[str, str]]:
    r1 = seq[0:READ_LEN]
    r2 = revcomp(seq[FRAG_LEN - READ_LEN : FRAG_LEN])
    return (read_id, r1), (read_id, r2)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    genes = []
    for i in range(1, N_GENES + 1):
        genes.append((f"gene_{i:04d}", random_seq(rng, GENE_LEN)))
    write_fasta(OUT / "mini_igc.fa", genes)

    host = [
        ("host_chr1", "AC" * 200 + random_seq(rng, 200, "AC")),
        ("host_chr2", "GT" * 200 + random_seq(rng, 200, "GT")),
    ]
    write_fasta(OUT / "mini_host.fa", host)

    def sample_reads(gene_slice: slice, n_host: int, tag: str) -> None:
        r1, r2 = [], []
        for name, seq in genes[gene_slice]:
            for k in range(2):
                rec1, rec2 = pe_from_seq(seq, f"{tag}.{name}.{k}")
                r1.append(rec1)
                r2.append(rec2)
        for i in range(n_host):
            hname, hseq = host[i % len(host)]
            rec1, rec2 = pe_from_seq(hseq, f"{tag}.host.{hname}.{i}")
            r1.append(rec1)
            r2.append(rec2)
        write_fastq_gz(OUT / f"{tag}_R1.fastq.gz", r1)
        write_fastq_gz(OUT / f"{tag}_R2.fastq.gz", r2)

    # sampleA: first 40 genes (2 fragments each) + host
    sample_reads(slice(0, 40), n_host=8, tag="sampleA")
    # sampleB: last 40 genes + host
    sample_reads(slice(40, 80), n_host=8, tag="sampleB")

    sheet = ROOT / "tests" / "fixtures" / "samplesheet.csv"
    sheet.parent.mkdir(parents=True, exist_ok=True)
    sheet.write_text(
        "sample,fastq_1,fastq_2\n"
        f"sampleA,tests/data/sampleA_R1.fastq.gz,tests/data/sampleA_R2.fastq.gz\n"
        f"sampleB,tests/data/sampleB_R1.fastq.gz,tests/data/sampleB_R2.fastq.gz\n"
    )
    print(f"Wrote {N_GENES} IGC genes, host FASTA, and 2 PE samples under {OUT}")


if __name__ == "__main__":
    main()
