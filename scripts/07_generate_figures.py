#!/usr/bin/env python3
"""Regenerate the quantitative plots included in the article."""

from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
cache_root = ROOT / "results"
(cache_root / ".mplconfig").mkdir(parents=True, exist_ok=True)
(cache_root / ".cache").mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(cache_root / ".mplconfig"))
os.environ.setdefault("XDG_CACHE_HOME", str(cache_root / ".cache"))
os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import FIGURES, PROCESSED

BLUE = "#356f8a"
PALE = "#a9b3b8"
RED = "#e43d3d"


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def save(figure, name: str) -> None:
    figure.tight_layout()
    figure.savefig(FIGURES / name, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(figure)


def horizontal_bar(rows, label_key: str, value_key: str, xlabel: str, name: str,
                   colors=None, figsize=(8, 5)) -> None:
    labels = [row[label_key] for row in rows][::-1]
    values = [float(row[value_key]) for row in rows][::-1]
    bar_colors = colors[::-1] if colors else [BLUE] * len(rows)
    figure, axis = plt.subplots(figsize=figsize)
    axis.barh(labels, values, color=bar_colors, edgecolor="none")
    axis.set_xlabel(xlabel)
    axis.grid(axis="x", color="#d9e1e5", linewidth=0.8)
    axis.set_axisbelow(True)
    axis.spines[["top", "right", "left"]].set_visible(False)
    save(figure, name)


def main() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "axes.edgecolor": "#cfd8dc",
    })

    plddt = read_tsv(PROCESSED / "plddt_per_residue.tsv")
    x_values = [int(row["position"]) for row in plddt]
    y_values = [float(row["pLDDT"]) for row in plddt]
    figure, axis = plt.subplots(figsize=(9, 3.2))
    axis.plot(x_values, y_values, color="#263f54", linewidth=1.3)
    axis.axvline(312, color=RED, linewidth=1.2, label="E312")
    axis.set(xlabel="Canonical residue position", ylabel="pLDDT", ylim=(0, 102), title="AlphaFold confidence profile")
    axis.grid(color="#c7c7c7", linewidth=0.8)
    axis.legend(loc="upper right", frameon=True, fontsize=8)
    save(figure, "Figure_1B.png")

    ecdf = read_tsv(PROCESSED / "figure3_ecdf_data.tsv")
    order = [
        ("All other resolved residues", "All resolved"),
        ("rSASA-matched catalytic-domain residues", "rSASA matched"),
        ("gnomAD missense positions", "gnomAD positions"),
    ]
    figure, axes = plt.subplots(1, 3, figsize=(12, 3.25), sharey=True)
    for axis, (key, title) in zip(axes, order):
        distances = np.sort([float(row["distance_to_Fe2_A"]) for row in ecdf if row["background"] == key])
        y_ecdf = np.arange(1, len(distances) + 1) / len(distances)
        axis.step(distances, y_ecdf, where="post", color=BLUE, linewidth=1.5)
        axis.axvline(10.223546981811523, color=RED, linewidth=1.3, label="E312")
        axis.set_title(f"{title} (n={len(distances)})")
        axis.set_xlabel("Distance to Fe2+ (Å)")
        axis.set_ylim(0, 1.01)
        axis.legend(loc="upper left", fontsize=8)
    axes[0].set_ylabel("ECDF")
    save(figure, "Figure_3.png")

    tissue = read_tsv(PROCESSED / "HPA_tissue_expression.tsv")[:20]
    tissue_colors = [BLUE if row["Tissue"] in {"choroid plexus", "cerebral cortex"} else PALE for row in tissue]
    labels = [row["Tissue"] for row in tissue][::-1]
    values = [float(row["nTPM"]) for row in tissue][::-1]
    figure, axis = plt.subplots(figsize=(8, 7.2))
    axis.barh(labels, values, color=tissue_colors[::-1], edgecolor="none")
    axis.set(xlabel="P4HTM expression (nTPM)", title="P4HTM expression across human tissues (HPA v26.0)")
    axis.grid(axis="x", color="#d9e1e5", linewidth=0.8)
    axis.set_axisbelow(True)
    axis.spines[["top", "right", "left"]].set_visible(False)
    axis.legend(handles=[Patch(color=BLUE, label="Nervous system"), Patch(color=PALE, label="Other tissues")], loc="lower right", frameon=False)
    save(figure, "Figure_4A.png")

    brain = read_tsv(PROCESSED / "HPA_brain_region_expression.tsv")
    horizontal_bar(brain, "Brain region", "nTPM", "P4HTM expression (nTPM)", "Figure_4B.png", figsize=(8, 5))

    cells = {row["Cell type group"]: row for row in read_tsv(PROCESSED / "HPA_brain_cell_group_expression.tsv")}
    selected = [
        ("excitatory", "Excitatory neurons"),
        ("inhibitory", "Inhibitory neurons"),
        ("astrocytes", "Astrocytes"),
        ("oligodendrocytes", "Oligodendrocytes"),
        ("oligodendrocyte progenitor cells", "Oligodendrocyte precursor cells"),
        ("pericytes", "Pericytes"),
        ("vascular endothelial cells", "Endothelial cells"),
        ("microglia", "Microglia"),
    ]
    cell_rows = [{"label": label, "nCPM": cells[key]["nCPM"]} for key, label in selected]
    horizontal_bar(cell_rows, "label", "nCPM", "P4HTM expression (nCPM)", "Figure_4C.png", figsize=(8, 4.5))


if __name__ == "__main__":
    main()
