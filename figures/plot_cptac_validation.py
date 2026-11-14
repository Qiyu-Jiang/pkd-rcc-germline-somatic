# -*- coding: utf-8 -*-
"""Reproduce research-note Figure 2 (CPTAC-CCRCC validation) from results tables.

Inputs : results/S13_cptac_validation.tsv, results/S13b_mutation_expression.tsv
Output : figures/Figure2_CPTAC_validation.png (300 dpi)
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "figures", "Figure2_CPTAC_validation.png")

s13 = pd.read_csv(os.path.join(RES, "S13_cptac_validation.tsv"), sep="\t").set_index("gene")
s13b = pd.read_csv(os.path.join(RES, "S13b_mutation_expression.tsv"), sep="\t").set_index("gene")

alias = {"CGAS": "MB21D1", "STING1": "TMEM173"}
genes = ["PKD1", "PKD2", "VHL", "PBRM1", "BAP1", "SETD2", "CGAS", "STING1", "TBK1", "IRF3"]
src = {g: alias.get(g, g) for g in genes}

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))

ax = axes[0]
x = np.arange(len(genes))
w = 0.38
prot = [s13.loc[src[g], "protein_log2FC"] if pd.notna(s13.loc[src[g], "protein_log2FC"]) else np.nan for g in genes]
rna = [s13.loc[src[g], "RNA_log2FC"] if pd.notna(s13.loc[src[g], "RNA_log2FC"]) else np.nan for g in genes]
b1 = ax.bar(x - w / 2, prot, w, label="Protein (110T / 84N)", color="#2166ac")
b2 = ax.bar(x + w / 2, rna, w, label="RNA (110T / 75N)", color="#b2182b")
for bars, series in [(b1, prot), (b2, rna)]:
    for rect, v, g in zip(bars, series, genes):
        if np.isnan(v):
            continue
        col = "protein_FDR" if bars is b1 else "RNA_FDR"
        fdr = s13.loc[src[g], col]
        if pd.notna(fdr) and fdr < 0.05:
            ax.text(rect.get_x() + rect.get_width() / 2,
                    v + (0.03 if v >= 0 else -0.07), "*", ha="center", fontsize=11)
ax.axhline(0, color="black", lw=0.8)
ax.set_xticks(x)
ax.set_xticklabels(genes, rotation=45, ha="right")
ax.set_ylabel("Tumour vs normal log2 fold change")
ax.set_title("A  CPTAC-CCRCC panel validation (* FDR < 0.05)", loc="left", fontsize=11)
ax.legend(fontsize=8, frameon=False)
ax.spines[["top", "right"]].set_visible(False)

ax = axes[1]
mg = [g for g in ["BAP1", "SETD2", "PBRM1"] if g in s13b.index]
diff = [s13b.loc[g, "protein_diff"] for g in mg]
bars = ax.bar(mg, diff, 0.5, color="#1b7837")
ax.set_ylim(min(diff) * 1.6, 0.02)
for rect, g in zip(bars, mg):
    fdr = s13b.loc[g, "protein_FDR"]
    n = int(s13b.loc[g, "n_mut"])
    ax.text(rect.get_x() + rect.get_width() / 2, rect.get_height() * 0.45,
            f"FDR={fdr:.1e}\nn={n}", ha="center", va="top", fontsize=8, color="white")
ax.axhline(0, color="black", lw=0.8)
ax.set_ylabel("Protein log2 difference\n(mutant - wild type)")
ax.set_title("B  Own-gene abundance in mutation carriers", loc="left", fontsize=11)
ax.spines[["top", "right"]].set_visible(False)

plt.tight_layout()
plt.savefig(OUT, dpi=300)
print("written:", OUT)
