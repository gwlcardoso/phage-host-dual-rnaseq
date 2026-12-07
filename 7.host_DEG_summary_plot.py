#!/usr/bin/env python3
"""Fig. 3B/C: host genes per DEG category at each time point of ZC01 and ZC03 infection.

Author: Guilherme Wenceslau
Year: 2026

Usage:
    python 7.host_DEG_summary_plot.py DESEQ2_OUTPUT_DIR [--output-dir DIR] [--total-cds 5961]

Input:  DESEQ2_OUTPUT_DIR/ZC01/DEG_summary.tsv and DESEQ2_OUTPUT_DIR/ZC03/DEG_summary.tsv,
        written by 6.host_DESeq2.R (DEG criteria are applied there).
Output: Fig3BC_DEG_summary.png/.pdf/.svg and Fig3BC_DEG_summary.tsv.

Each bar covers all annotated PA14 CDS genes (--total-cds, 5,961 in the
annotation used): upregulated and downregulated DEGs, genes tested but outside
the DEG criteria, genes retained without an adjusted P value, and genes removed
by the low-count prefilter.

Requires: numpy, pandas, matplotlib.
"""
import argparse
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

parser = argparse.ArgumentParser(description="Fig. 3B/C: host DEG summary per time point.")
parser.add_argument("deseq2_dir", type=Path, help="Output folder of 6.host_DESeq2.R")
parser.add_argument("--output-dir", type=Path, default=Path("Fig3BC"))
parser.add_argument("--total-cds", type=int, default=5961,
                    help="Number of annotated PA14 CDS genes (default: 5961)")
args = parser.parse_args()

PHAGES = ["ZC01", "ZC03"]
TOTAL_CDS = args.total_cds
OUT = args.output_dir.expanduser().resolve()
OUT.mkdir(parents=True, exist_ok=True)

# ---- Read the DESeq2 summaries -------------------------------------------------
tables = []
for phage in PHAGES:
    path = args.deseq2_dir / phage / "DEG_summary.tsv"
    if not path.exists():
        raise SystemExit(f"Missing input: {path}")
    tables.append(pd.read_csv(path, sep="\t"))
df = pd.concat(tables, ignore_index=True)
df["minutes"] = df.timepoint.str.lstrip("T").astype(int)
df = df.sort_values(["phage", "minutes"]).reset_index(drop=True)

# ---- Gene categories (they add up to TOTAL_CDS in every bar) -------------------
if not (df.Up + df.Down == df.Total_DEGs).all():
    raise SystemExit("Up + Down does not equal Total_DEGs in DEG_summary.tsv")
if (df.retained_genes > TOTAL_CDS).any():
    raise SystemExit("More retained genes than --total-cds; check the CDS total")
df["with_padj_not_DEG"] = df.genes_with_padj - df.Total_DEGs
df["retained_without_padj"] = df.retained_genes - df.genes_with_padj
df["not_retained"] = TOTAL_CDS - df.retained_genes
df["Total_DEGs_pct_CDS"] = 100 * df.Total_DEGs / TOTAL_CDS
df.drop(columns="minutes").to_csv(OUT / "Fig3BC_DEG_summary.tsv", sep="\t", index=False,
                                  float_format="%.4f")

# ---- Figure ------------------------------------------------------------------------
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42,
                     "svg.fonttype": "none", "axes.spines.top": False,
                     "axes.spines.right": False})
UP, DOWN = "#C44E52", "#4C72B0"
PHAGE_COLORS = {"ZC01": "#D55E00", "ZC03": "#2F6DAA"}
CATEGORIES = [("Up", "Upregulated", UP),
              ("Down", "Downregulated", DOWN),
              ("with_padj_not_DEG", "With padj; outside DEG criteria", "#D7DADD"),
              ("retained_without_padj", "Retained; no padj", "#BDA5D5"),
              ("not_retained", "Not retained", "#F3F3F3")]
COUNT_COLUMNS = [(1.116, "Up", "Up", UP), (1.308, "Down", "Down", DOWN),
                 (1.51, "Total_DEGs", "Total", "black")]

fig, axes = plt.subplots(1, 2, figsize=(12, 4.7), sharex=True)
for ax, phage in zip(axes, PHAGES):
    z = df[df.phage == phage].reset_index(drop=True)
    y = np.arange(len(z))
    left = np.zeros(len(z))
    for key, _, color in CATEGORIES:
        ax.barh(y, z[key], left=left, height=.64, color=color, edgecolor="white", linewidth=.35)
        left += z[key]
    for yy, row in z.iterrows():
        for xpos, key, _, color in COUNT_COLUMNS:
            ax.text(TOTAL_CDS * xpos, yy, f"{int(row[key]):,}", va="center", ha="center",
                    fontsize=9, color=color, fontweight="bold")
    for xpos, _, label, color in COUNT_COLUMNS:
        ax.text(TOTAL_CDS * xpos, -.65, label, fontsize=9, ha="center", color=color,
                fontweight="bold")
    ax.set_yticks(y, z.timepoint.str[1:] + " min")
    ax.invert_yaxis()
    ax.set_xlim(0, TOTAL_CDS * 1.62)
    ax.set_xticks([0, 1500, 3000, 4500, TOTAL_CDS])
    ax.set_xlabel("Number of annotated PA14 CDS genes")
    ax.set_title(phage, color=PHAGE_COLORS[phage], fontweight="bold", x=.30, pad=13)
    ax.spines["bottom"].set_bounds(0, TOTAL_CDS)
axes[0].set_ylabel("Time post-infection")
fig.legend(handles=[Patch(facecolor=c, edgecolor="#AAAAAA" if k == "not_retained" else "none",
                          label=l) for k, l, c in CATEGORIES],
           loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5, -.03), fontsize=8)
fig.subplots_adjust(wspace=.3, bottom=.27)
for ext in ("png", "pdf", "svg"):
    fig.savefig(OUT / f"Fig3BC_DEG_summary.{ext}", dpi=300, bbox_inches="tight",
                facecolor="white")
plt.close(fig)

(OUT / "run_info.txt").write_text(
    f"Python {platform.python_version()}; matplotlib {matplotlib.__version__}; "
    f"pandas {pd.__version__}; numpy {np.__version__}\n"
    f"Input: {args.deseq2_dir.resolve()}\nAnnotated PA14 CDS genes: {TOTAL_CDS}\n",
    encoding="utf-8")
print(f"Fig. 3B/C written to {OUT}")
