# P4HTM p.Glu312Lys structural analysis

This repository contains the data, analysis scripts, figures, and tables associated with the structural characterization of the human P4H-TM variant NM_177939.3:c.934G>A (p.Glu312Lys).

## Repository structure

- `data/` — raw and processed data, including source information
- `scripts/` — Python analysis scripts
- `structures/` — experimental structure (PDB: 6TP5), AlphaFold model (AF-Q9NXG6-F1 v6
- `figures/` — final manuscript figures
- `tables/` — structural and clinical analysis tables
- `results/` — quantitative results and reproduction checks

## Reproduction

The analysis was performed using Python 3.13.7 and DSSP 4.6.1.

```bash
pip install -r requirements.txt
python run_analysis.py
```

Molecular figures can be regenerated using the PyMOL scripts provided in `structures/pymol/`.

## Analysis
The workflow includes:
- Sequence and variant characterization.
- Transcript and exon analysis.
- Structural analysis of Glu312.
- Comparative analysis of missense variant positions.
- Population and clinical data analysis.
- Tissue and brain expression analysis.

## Data sources

UniProt, NCBI RefSeq, Ensembl, ClinVar, AlphaMissense, RCSB PDB, AlphaFold DB, gnomAD v4.1.2, and Human Protein Atlas v26.0.
Detailed source information is available in `data/sources.tsv`.
