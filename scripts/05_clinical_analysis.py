#!/usr/bin/env python3
"""Extract the published population-frequency and case-level summaries."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import PROCESSED, RAW, RESULTS, TABLES, write_tsv


def main() -> None:
    with (RAW / "population" / "gnomAD_v4.1.2_P4HTM.csv").open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    variant = next(
        row for row in rows
        if row["Transcript"] == "ENST00000383729.9"
        and row["Protein Consequence"] == "p.Glu312Lys"
    )
    population_row = {
        "gnomAD_release": "v4.1.2",
        "gnomAD_ID": variant["gnomAD ID"],
        "transcript": variant["Transcript"],
        "coding_consequence": variant["Transcript Consequence"],
        "protein_consequence": variant["Protein Consequence"],
        "allele_count": int(variant["Allele Count"]),
        "allele_number": int(variant["Allele Number"]),
        "allele_frequency": float(variant["Allele Frequency"]),
        "homozygote_count": int(variant["Homozygote Count"]),
        "joint_filter": variant["Filters - joint"],
    }
    write_tsv(TABLES / "E312K_population_frequency.tsv", [population_row])

    with (PROCESSED / "E312K_published_cases.tsv").open(encoding="utf-8") as handle:
        cases = list(csv.DictReader(handle, delimiter="\t"))
    write_tsv(TABLES / "E312K_published_cases.tsv", cases)
    summary = [
        {"metric": "gnomAD allele count", "value": population_row["allele_count"], "unit": "alleles"},
        {"metric": "gnomAD allele frequency", "value": population_row["allele_frequency"], "unit": "fraction"},
        {"metric": "gnomAD homozygote count", "value": population_row["homozygote_count"], "unit": "individuals"},
        {"metric": "published cases summarized", "value": len(cases), "unit": "cases"},
        {"metric": "homozygous cases", "value": sum(row["zygosity"] == "Homozygous" for row in cases), "unit": "cases"},
        {"metric": "compound-heterozygous cases", "value": sum(row["zygosity"] == "Compound heterozygous" for row in cases), "unit": "cases"},
    ]
    write_tsv(RESULTS / "05_clinical_summary.tsv", summary)


if __name__ == "__main__":
    main()

