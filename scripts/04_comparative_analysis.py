#!/usr/bin/env python3
"""Build the published comparator table and E312 distance backgrounds."""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import PROCESSED, RAW, RESULTS, TABLES, VARIANTS, midrank_percentile, write_tsv


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def in_catalytic_structural_domain(position: int) -> bool:
    return 107 <= position <= 189 or 291 <= position <= 481


def main() -> None:
    metrics = read_tsv(PROCESSED / "all_residue_structural_metrics.tsv")
    by_key = {(row["chain"], int(row["position"])): row for row in metrics}

    table_rows = []
    for variant, position in VARIANTS.items():
        row_a = by_key[("A", position)]
        row_b = by_key[("B", position)]
        if row_a["secondary_structure"] != row_b["secondary_structure"]:
            raise ValueError(f"Chain-specific secondary-structure labels disagree for {variant}")
        table_rows.append({
            "Variant": variant,
            "Secondary_structure": row_a["secondary_structure"],
            "relative_SASA_chain_A": row_a["relative_SASA"],
            "relative_SASA_chain_B": row_b["relative_SASA"],
            "distance_to_Fe2_chain_A_A": row_a["distance_to_Fe2_A"],
            "distance_to_Fe2_chain_B_A": row_b["distance_to_Fe2_A"],
        })
    write_tsv(TABLES / "Table_1_comparative_structural_characteristics.tsv", table_rows)

    with (RAW / "population" / "gnomAD_v4.1.2_P4HTM.csv").open(encoding="utf-8") as handle:
        gnomad_rows = list(csv.DictReader(handle))
    mapping_rows = []
    for row in gnomad_rows:
        if not row["Transcript"].startswith("ENST00000383729"):
            continue
        if "missense_variant" not in row["VEP Annotation"]:
            continue
        if row["Filters - joint"] not in {"", "PASS"}:
            continue
        if row["Filters - exomes"] not in {"", "NA", "PASS"} and row["Filters - genomes"] not in {"", "NA", "PASS"}:
            continue
        match = re.search(r"p\.[A-Za-z*]+(\d+)", row["Protein Consequence"])
        if match is None:
            continue
        position = int(match.group(1))
        resolved = any((chain, position) in by_key for chain in ("A", "B"))
        mapping_rows.append({
            "variant_id": row["gnomAD ID"],
            "protein_consequence": row["Protein Consequence"],
            "AC": row["Allele Count"],
            "AN": row["Allele Number"],
            "AF": row["Allele Frequency"],
            "homozygote_count": row["Homozygote Count"],
            "filters": row["Filters - joint"],
            "transcript": row["Transcript"],
            "position_uniprot": position,
            "mapping_status": "mapped_resolved" if resolved else "unmapped_or_unresolved",
        })
    write_tsv(PROCESSED / "gnomad_position_mapping.tsv", mapping_rows)
    gnomad_positions = {
        int(row["position_uniprot"])
        for row in mapping_rows if row["mapping_status"] == "mapped_resolved"
    }
    ecdf_rows = []
    summary_rows = []
    for chain in ("A", "B"):
        target = by_key[(chain, 312)]
        target_rsa = float(target["relative_SASA"])
        chain_rows = [row for row in metrics if row["chain"] == chain and int(row["position"]) != 312]
        backgrounds = {
            "All other resolved residues": chain_rows,
            "rSASA-matched catalytic-domain residues": [
                row for row in chain_rows
                if in_catalytic_structural_domain(int(row["position"]))
                and abs(float(row["relative_SASA"]) - target_rsa) <= 0.10
            ],
            "gnomAD missense positions": [
                row for row in chain_rows if int(row["position"]) in gnomad_positions
            ],
        }
        for label, rows in backgrounds.items():
            distances = [float(row["distance_to_Fe2_A"]) for row in rows]
            summary_rows.append({
                "chain": chain,
                "background": label,
                "n": len(rows),
                "E312_distance_to_Fe2_A": target["distance_to_Fe2_A"],
                "E312_midrank_percentile": midrank_percentile(distances, float(target["distance_to_Fe2_A"])),
                "self_position_excluded": True,
            })
            if chain == "A":
                ecdf_rows.extend({
                    "background": label,
                    "position": row["position"],
                    "distance_to_Fe2_A": row["distance_to_Fe2_A"],
                } for row in rows)

    write_tsv(PROCESSED / "figure3_ecdf_data.tsv", ecdf_rows)
    write_tsv(RESULTS / "04_comparative_summary.tsv", summary_rows)


if __name__ == "__main__":
    main()
