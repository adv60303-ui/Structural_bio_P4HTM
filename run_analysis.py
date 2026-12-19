#!/usr/bin/env python3
"""Run the article analyses in order and verify the published values."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def field_values(filename: str) -> dict[str, str]:
    return {row["field"]: row["value"] for row in read_tsv(RESULTS / filename)}


def approximately(observed, expected, tolerance) -> bool:
    return abs(float(observed) - float(expected)) <= tolerance


def run_scripts(skip_figures: bool) -> None:
    scripts = [
        "01_variant_analysis.py",
        "02_transcript_analysis.py",
        "03_structural_analysis.py",
        "04_comparative_analysis.py",
        "05_clinical_analysis.py",
        "06_expression_analysis.py",
    ]
    if not skip_figures:
        scripts.append("07_generate_figures.py")
    for script in scripts:
        print(f"Running {script}", flush=True)
        subprocess.run([sys.executable, str(ROOT / "scripts" / script)], check=True, cwd=ROOT)


def verify_results() -> bool:
    checks: list[dict] = []

    def add(name: str, observed, expected, passed: bool, tolerance="exact") -> None:
        checks.append({
            "check": name,
            "observed": observed,
            "expected_from_article": expected,
            "tolerance": tolerance,
            "status": "PASS" if passed else "FAIL",
        })

    variant = field_values("01_variant_analysis.tsv")
    transcript = field_values("02_transcript_analysis.tsv")
    add("protein length", variant["protein_length_aa"], 502, variant["protein_length_aa"] == "502")
    add("reference codon", variant["reference_codon"], "GAG", variant["reference_codon"] == "GAG")
    add("alternate codon", variant["alternate_codon"], "AAG", variant["alternate_codon"] == "AAG")
    add("AlphaMissense score", variant["alphamissense_score"], 0.9862, approximately(variant["alphamissense_score"], 0.9862, 1e-8), "1e-8")
    add("exon count", transcript["exon_count"], 9, transcript["exon_count"] == "9")
    add("variant exon", transcript["variant_exon"], 6, transcript["variant_exon"] == "6")
    add("position within exon", transcript["position_within_exon"], 47, transcript["position_within_exon"] == "47")

    structural = read_tsv(RESULTS / "03_structural_summary.tsv")
    structural_lookup = {(row["metric"], row["chain"]): row["value"] for row in structural}
    expected_structural = {
        ("AlphaFold mean pLDDT", "NA"): (81.08, 0.01),
        ("AlphaFold E312 pLDDT", "NA"): (92.75, 0.01),
        ("E312 relative SASA", "A"): (0.17, 0.005),
        ("E312 relative SASA", "B"): (0.16, 0.005),
        ("E312 minimum distance to Fe2", "A"): (10.22, 0.01),
        ("E312 minimum distance to Fe2", "B"): (10.41, 0.01),
        ("E312-R358 minimum charged-atom distance", "A"): (2.75, 0.01),
        ("E312-R358 minimum charged-atom distance", "B"): (2.82, 0.01),
        ("AlphaFold-to-6TP5 all-common-CA RMSD", "A"): (0.625, 0.002),
        ("AlphaFold-to-6TP5 all-common-CA RMSD", "B"): (0.477, 0.002),
    }
    for key, (expected, tolerance) in expected_structural.items():
        observed = structural_lookup[key]
        add(f"{key[0]} chain {key[1]}", observed, expected, approximately(observed, expected, tolerance), tolerance)

    comparative = read_tsv(RESULTS / "04_comparative_summary.tsv")
    all_resolved = {row["chain"]: row for row in comparative if row["background"] == "All other resolved residues"}
    for chain, expected_n, expected_percentile in (("A", 369, 10.57), ("B", 355, 10.99)):
        row = all_resolved[chain]
        add(f"all-resolved background n chain {chain}", row["n"], expected_n, int(row["n"]) == expected_n)
        add(f"E312 Fe2 percentile chain {chain}", row["E312_midrank_percentile"], expected_percentile,
            approximately(row["E312_midrank_percentile"], expected_percentile, 0.01), 0.01)
    matched_a = next(row for row in comparative if row["chain"] == "A" and row["background"].startswith("rSASA"))
    gnomad_a = next(row for row in comparative if row["chain"] == "A" and row["background"].startswith("gnomAD"))
    add("rSASA-matched background n chain A", matched_a["n"], 74, int(matched_a["n"]) == 74)
    add("gnomAD-position background n chain A", gnomad_a["n"], 244, int(gnomad_a["n"]) == 244)

    clinical = {row["metric"]: row["value"] for row in read_tsv(RESULTS / "05_clinical_summary.tsv")}
    add("gnomAD allele count", clinical["gnomAD allele count"], 2, clinical["gnomAD allele count"] == "2")
    add("gnomAD allele frequency", clinical["gnomAD allele frequency"], 1.24e-6,
        approximately(clinical["gnomAD allele frequency"], 1.24e-6, 1e-8), 1e-8)
    add("published case count", clinical["published cases summarized"], 2, clinical["published cases summarized"] == "2")

    expression = {row["metric"]: row["value"] for row in read_tsv(RESULTS / "06_expression_summary.tsv")}
    add("HPA tissue count", expression["HPA tissues"], 40, expression["HPA tissues"] == "40")
    add("highest-expression tissue", expression["highest-expression tissue"], "choroid plexus",
        expression["highest-expression tissue"] == "choroid plexus")
    add("cerebral cortex rank", expression["cerebral cortex rank"], 5, expression["cerebral cortex rank"] == "5")
    add("hypothalamus nTPM", expression["hypothalamus expression"], 77.4,
        approximately(expression["hypothalamus expression"], 77.4, 0.01), 0.01)
    add("medulla oblongata nTPM", expression["medulla oblongata expression"], 66.5,
        approximately(expression["medulla oblongata expression"], 66.5, 0.01), 0.01)
    add("pons nTPM", expression["pons expression"], 66.1,
        approximately(expression["pons expression"], 66.1, 0.01), 0.01)

    output = RESULTS / "reproduction_checks.tsv"
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(checks[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(checks)
    failures = [row for row in checks if row["status"] == "FAIL"]
    print(f"Reproduction checks: {len(checks) - len(failures)}/{len(checks)} passed")
    return not failures


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-figures", action="store_true", help="Run numerical analyses without regenerating plots")
    args = parser.parse_args()
    run_scripts(args.skip_figures)
    if not verify_results():
        raise SystemExit("One or more published-value checks failed; see results/reproduction_checks.tsv")


if __name__ == "__main__":
    main()

