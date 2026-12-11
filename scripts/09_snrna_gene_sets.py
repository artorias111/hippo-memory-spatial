import decoupler as dc
import pandas as pd
from scipy.stats import false_discovery_control

from hippo_memory_spatial.config import REPO_ROOT, RESULTS_DIR

de = pd.read_csv(RESULTS_DIR / "snrna_de.tsv", sep="\t")
net = pd.read_csv(REPO_ROOT / "metadata" / "gene_sets" / "go_gene_sets.tsv", sep="\t")

de = de.dropna(subset=["stat", "gene_name"])
de = de.sort_values("baseMean", ascending=False).drop_duplicates(["cell_type", "gene_name"])

all_results = []
for cell_type, d in de.groupby("cell_type"):
    stats = d.set_index("gene_name")[["stat"]].T
    stats.index = [cell_type]
    for name in net["source"].unique():
        n_in = d["gene_name"].isin(net.loc[net["source"] == name, "target"]).sum()
        print(cell_type, name, "genes tested:", n_in)
    scores, pvalues = dc.mt.ulm(data=stats, net=net, tmin=5)
    res = pd.DataFrame({"score": scores.loc[cell_type], "pvalue": pvalues.loc[cell_type]})
    res["cell_type"] = cell_type
    all_results.append(res)

results = pd.concat(all_results)
results.index.name = "gene_set"
results["padj"] = false_discovery_control(results["pvalue"], method="bh")
results.to_csv(RESULTS_DIR / "snrna_gene_sets_ulm.tsv", sep="\t", float_format="%.4g")
print(results.to_string())
