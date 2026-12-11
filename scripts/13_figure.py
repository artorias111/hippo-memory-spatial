import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

from hippo_memory_spatial import plot_style as ps
from hippo_memory_spatial.config import FIGURES_DIR, RESULTS_DIR

ps.apply(n_colors=4)

snrna = pd.read_csv(RESULTS_DIR / "snrna_de_positive_controls.tsv", sep="\t")
bulk = pd.read_csv(RESULTS_DIR / "bulk_de_positive_controls.tsv", sep="\t")
bulk["cell_type"] = "Bulk"
controls = pd.concat([bulk, snrna])

snrna_sets = pd.read_csv(RESULTS_DIR / "snrna_gene_sets_perm.tsv", sep="\t")
bulk_sets = pd.read_csv(RESULTS_DIR / "bulk_gene_sets.tsv", sep="\t")
bulk_sets["cell_type"] = "Bulk"
sets = pd.concat([bulk_sets, snrna_sets])

groups = ["Bulk", "DG neuron", "Excitatory neuron", "Inhibitory neuron"]
colors = dict(zip(groups, ps.palette(4)))
markers = dict(zip(groups, ["o", "s", "^", "D"]))
offsets = dict(zip(groups, [0.27, 0.09, -0.09, -0.27]))

fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(7.2, 4.2), gridspec_kw={"width_ratios": [1.5, 1]})

genes = bulk.sort_values("log2FoldChange")["gene_name"].tolist()
for group in groups:
    d = controls[controls["cell_type"] == group].set_index("gene_name")
    for y, gene in enumerate(genes):
        if gene not in d.index:
            continue
        row = d.loc[gene]
        yy = y + offsets[group]
        ax_a.plot([row["ci_low"], row["ci_high"]], [yy, yy], color=colors[group], lw=1.2)
        ax_a.plot(row["log2FoldChange"], yy, marker=markers[group], color=colors[group], ms=4, ls="none")
ax_a.axvline(0, color=ps.INK, lw=0.8)
ax_a.set_yticks(range(len(genes)), genes)
ax_a.set_xlabel("log2 fold change, SOR vs HC (95% CI)")
ax_a.grid(axis="y", visible=False)
ax_a.grid(axis="x", visible=True)
ps.panel_title(ax_a, "A", "Positive controls")

set_names = {"chromatin_remodeling": "Chromatin\nremodeling", "dna_repair": "DNA repair", "te_silencing": "TE silencing"}
set_order = ["te_silencing", "dna_repair", "chromatin_remodeling"]
for group in groups:
    d = sets[sets["cell_type"] == group].set_index("gene_set")
    for y, gene_set in enumerate(set_order):
        row = d.loc[gene_set]
        yy = y + offsets[group]
        ax_b.barh(yy, row["null_abs_score_95th"], height=0.15, color=ps.GRID, zorder=1)
        ax_b.plot(row["score"], yy, marker=markers[group], color=colors[group], ms=4, ls="none", zorder=2)
        ps.annotate(ax_b, max(row["score"], row["null_abs_score_95th"]) + 0.35, yy, f"p={row['perm_pvalue']:.2f}", va="center")
ax_b.axvline(0, color=ps.INK, lw=0.8)
ax_b.set_yticks(range(len(set_order)), [set_names[s] for s in set_order])
ax_b.set_xlabel("ulm score (grey: 95th pct of |null score|)")
ax_b.set_xlim(-2, 9.5)
ax_b.grid(axis="y", visible=False)
ax_b.grid(axis="x", visible=True)
ps.panel_title(ax_b, "B", "Gene sets")

handles = [Line2D([], [], marker=markers[g], color=colors[g], ls="none", label=g) for g in groups]
fig.legend(handles=handles, ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.05))
fig.tight_layout()
ps.finalize(fig)
fig.savefig(FIGURES_DIR / "positive_controls_and_gene_sets.png")
fig.savefig(FIGURES_DIR / "positive_controls_and_gene_sets.pdf")
