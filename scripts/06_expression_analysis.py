#!/usr/bin/env python3
"""Extract the HPA tissue, brain-region, and brain cell-group values."""

from __future__ import annotations

import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import PROCESSED, RAW, RESULTS, TABLES, write_tsv

GENE_ID = "ENSG00000178467"


def read_zipped_tsv(path: Path) -> pd.DataFrame:
    with zipfile.ZipFile(path) as archive:
        member = archive.namelist()[0]
        with archive.open(member) as handle:
            return pd.read_csv(handle, sep="\t")


def main() -> None:
    tissue = read_zipped_tsv(RAW / "expression" / "rna_tissue_hpa.tsv.zip")
    brain = read_zipped_tsv(RAW / "expression" / "rna_brain_region_hpa.tsv.zip")
    cells = read_zipped_tsv(RAW / "expression" / "rna_single_nuclei_cell_type_group.tsv.zip")

    tissue = tissue[tissue["Gene"] == GENE_ID].sort_values("nTPM", ascending=False)
    brain = brain[brain["Gene"] == GENE_ID].sort_values("nTPM", ascending=False)
    cells = cells[cells["Gene"] == GENE_ID].sort_values("nCPM", ascending=False)
    if len(tissue) != 40:
        raise ValueError(f"Expected 40 HPA tissues, found {len(tissue)}")

    tissue_rows = tissue[["Gene", "Gene name", "Tissue", "nTPM"]].to_dict("records")
    brain_rows = brain[["Gene", "Gene name", "Brain region", "nTPM"]].to_dict("records")
    cell_rows = cells[["Gene", "Gene name", "Cell type group", "nCPM"]].to_dict("records")
    write_tsv(PROCESSED / "HPA_tissue_expression.tsv", tissue_rows)
    write_tsv(PROCESSED / "HPA_brain_region_expression.tsv", brain_rows)
    write_tsv(PROCESSED / "HPA_brain_cell_group_expression.tsv", cell_rows)
    write_tsv(TABLES / "HPA_tissue_expression.tsv", tissue_rows)
    write_tsv(TABLES / "HPA_brain_region_expression.tsv", brain_rows)
    write_tsv(TABLES / "HPA_brain_cell_group_expression.tsv", cell_rows)

    tissue_rank = {row["Tissue"]: rank for rank, row in enumerate(tissue_rows, start=1)}
    brain_values = {row["Brain region"]: row["nTPM"] for row in brain_rows}
    cell_values = {row["Cell type group"]: row["nCPM"] for row in cell_rows}
    summary = [
        {"metric": "HPA tissues", "value": len(tissue_rows), "unit": "tissues"},
        {"metric": "highest-expression tissue", "value": tissue_rows[0]["Tissue"], "unit": "name"},
        {"metric": "cerebral cortex rank", "value": tissue_rank["cerebral cortex"], "unit": "rank"},
        {"metric": "hypothalamus expression", "value": brain_values["hypothalamus"], "unit": "nTPM"},
        {"metric": "medulla oblongata expression", "value": brain_values["medulla oblongata"], "unit": "nTPM"},
        {"metric": "pons expression", "value": brain_values["pons"], "unit": "nTPM"},
        {"metric": "excitatory neuron-group expression", "value": cell_values["excitatory"], "unit": "nCPM"},
        {"metric": "inhibitory neuron-group expression", "value": cell_values["inhibitory"], "unit": "nCPM"},
    ]
    write_tsv(RESULTS / "06_expression_summary.tsv", summary)


if __name__ == "__main__":
    main()
