#!/usr/bin/env python3
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.makedirs("figures", exist_ok=True)
species = ["tomato", "potato", "pepper", "pennellii", "attenuata"]
labels = {"tomato": "Tomato", "potato": "Potato", "pepper": "Pepper",
          "pennellii": "S. pennellii", "attenuata": "N. attenuata"}

df = pd.read_csv("results/nlr_counts.tsv", sep="\t").set_index("species").loc[species]
colors = {"TNL": "#e41a1c", "CNL": "#377eb8", "RNL": "#4daf4a", "Other": "#999999"}
fig, ax = plt.subplots(figsize=(7, 4.5))
bottom = [0] * len(df)
for c in ["CNL", "TNL", "RNL", "Other"]:
    ax.bar([labels[s] for s in df.index], df[c], bottom=bottom, label=c, color=colors[c])
    bottom = [b + v for b, v in zip(bottom, df[c])]
ax.set_ylabel("NB-ARC proteins")
ax.set_title("NB-ARC-containing proteins per species")
ax.legend(frameon=False)
plt.setp(ax.get_xticklabels(), rotation=20)
fig.tight_layout()
fig.savefig("figures/nlr_counts_by_class.png", dpi=200)
print("wrote figures/nlr_counts_by_class.png")

og = pd.read_csv("results/nlr_orthogroups.tsv", sep="\t").head(30).set_index("orthogroup")
mat = og[species]
fig, ax = plt.subplots(figsize=(6, 9))
im = ax.imshow(mat.values, cmap="viridis", aspect="auto")
ax.set_xticks(range(len(species)))
ax.set_xticklabels([labels[s] for s in species], rotation=30, ha="right")
ax.set_yticks(range(len(mat)))
ax.set_yticklabels(mat.index, fontsize=7)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        ax.text(j, i, int(mat.values[i, j]), ha="center", va="center", color="white", fontsize=6)
fig.colorbar(im, ax=ax, label="NLRs in orthogroup")
ax.set_title("Top 30 orthogroups by NLR count")
fig.tight_layout()
fig.savefig("figures/orthogroup_heatmap.png", dpi=200)
print("wrote figures/orthogroup_heatmap.png")
