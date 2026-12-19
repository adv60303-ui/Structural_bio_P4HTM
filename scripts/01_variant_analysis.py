#!/usr/bin/env python3
"""Validate the E312K sequence consequence and source annotations."""

from __future__ import annotations

import csv
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import RAW, RESULTS, TABLES, write_tsv


def main() -> None:
    protein = str(SeqIO.read(RAW / "sequence" / "Q9NXG6.fasta", "fasta").seq)
    transcript = SeqIO.read(RAW / "sequence" / "NM_177939.3.gb", "genbank")
    cds_feature = next(
        feature for feature in transcript.features
        if feature.type == "CDS" and feature.qualifiers.get("protein_id") == ["NP_808808.1"]
    )
    cds = cds_feature.extract(transcript.seq)
    translated = str(cds.translate(to_stop=True))
    if translated != protein:
        raise ValueError("RefSeq CDS translation does not match the UniProt canonical sequence")

    cdna_position = 934
    codon_start = ((cdna_position - 1) // 3) * 3
    reference_codon = str(cds[codon_start:codon_start + 3])
    mutant_cds = list(str(cds))
    if mutant_cds[cdna_position - 1] != "G":
        raise ValueError("The reference base at c.934 is not G")
    mutant_cds[cdna_position - 1] = "A"
    mutant_codon = "".join(mutant_cds[codon_start:codon_start + 3])
    reference_aa = str(cds[codon_start:codon_start + 3].translate())
    mutant_aa = str(type(cds)(mutant_codon).translate())

    clinvar_root = ET.parse(RAW / "sequence" / "ClinVar_VCV004532794.1.xml").getroot()
    archive = clinvar_root if clinvar_root.tag == "VariationArchive" else clinvar_root.find(".//VariationArchive")
    classification_node = clinvar_root.find(".//GermlineClassification/Description")
    if archive is None or classification_node is None:
        raise ValueError("Expected ClinVar fields were not found")

    with (RAW / "sequence" / "AlphaMissense_Q9NXG6.csv").open(encoding="utf-8") as handle:
        alpha_row = next(row for row in csv.DictReader(handle) if row["protein_variant"] == "E312K")

    values = {
        "hgvs_c": "NM_177939.3:c.934G>A",
        "hgvs_p": "NP_808808.1:p.Glu312Lys",
        "protein_length_aa": len(protein),
        "reference_codon": reference_codon,
        "alternate_codon": mutant_codon,
        "reference_amino_acid": reference_aa,
        "alternate_amino_acid": mutant_aa,
        "clinvar_accession": f"{archive.attrib['Accession']}.{archive.attrib['Version']}",
        "clinvar_variation_id": archive.attrib["VariationID"],
        "clinvar_classification": classification_node.text,
        "alphamissense_score": alpha_row["am_pathogenicity"],
        "alphamissense_class": alpha_row["am_class"],
    }
    rows = [{"field": key, "value": value} for key, value in values.items()]
    write_tsv(RESULTS / "01_variant_analysis.tsv", rows)
    write_tsv(TABLES / "variant_annotation.tsv", [values])


if __name__ == "__main__":
    main()

