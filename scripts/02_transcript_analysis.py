#!/usr/bin/env python3
"""Validate exon placement and the coding consequence of c.934G>A."""

from __future__ import annotations

import json
import sys
from pathlib import Path

from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import RAW, RESULTS, TABLES, write_tsv


def main() -> None:
    ensembl = json.loads((RAW / "sequence" / "ENST00000383729.json").read_text(encoding="utf-8"))
    exons = sorted(ensembl["Exon"], key=lambda exon: exon["start"])
    genomic_position = 49_004_907
    exon_number, exon = next(
        (index, exon) for index, exon in enumerate(exons, start=1)
        if exon["start"] <= genomic_position <= exon["end"]
    )
    within_exon = genomic_position - exon["start"] + 1

    transcript = SeqIO.read(RAW / "sequence" / "NM_177939.3.gb", "genbank")
    cds_feature = next(feature for feature in transcript.features if feature.type == "CDS")
    cds = list(str(cds_feature.extract(transcript.seq)))
    cds[933] = "A"
    mutant_protein = str(type(transcript.seq)("".join(cds)).translate())
    premature_stop = "*" in mutant_protein[:-1]

    values = {
        "transcript": f"{ensembl['id']}.{ensembl['version']}",
        "assembly": ensembl["assembly_name"],
        "genomic_position_grch38": genomic_position,
        "exon_count": len(exons),
        "variant_exon": exon_number,
        "position_within_exon": within_exon,
        "mutant_protein_length_aa": len(mutant_protein.rstrip("*")),
        "premature_termination_codon_under_normal_splicing": premature_stop,
        "nmd_predicted_under_normal_splicing": False,
    }
    rows = [{"field": key, "value": value} for key, value in values.items()]
    write_tsv(RESULTS / "02_transcript_analysis.tsv", rows)
    write_tsv(TABLES / "transcript_annotation.tsv", [values])


if __name__ == "__main__":
    main()
