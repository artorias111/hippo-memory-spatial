import itertools

import decoupler as dc
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import false_discovery_control

from hippo_memory_spatial.config import RAW_DIR, REPO_ROOT, RESULTS_DIR

de = pd.read_csv(RESULTS_DIR / "bulk_de.tsv", sep="\t")
net = pd.read_csv(REPO_ROOT / "metadata" / "gene_sets" / "go_gene_sets.tsv", sep="\t")
counts = pd.read_csv(RAW_DIR / "geo" / "GSE223066_tximport-counts_learning1.txt.gz", sep="\t", index_col="gene")
counts = counts.T.round().astype(int)[de["gene_id"]]
gene_names = de.set_index("gene_id")["gene_name"]


def ulm_scores(results):
    results = results.dropna(subset=["stat", "gene_name"])
    results = results.sort_values("baseMean", ascending=False).drop_duplicates("gene_name")
    stat_row = results.set_index("gene_name")[["stat"]].T
    stat_row.index = ["bulk"]
    return dc.mt.ulm(data=stat_row, net=net, tmin=5)


scores, pvalues = ulm_scores(de)
observed = pd.DataFrame({"score": scores.loc["bulk"], "ulm_pvalue": pvalues.loc["bulk"]})
observed["ulm_padj"] = false_discovery_control(observed["ulm_pvalue"], method="bh")
for name in net["source"].unique():
    print(name, "genes tested:", de["gene_name"].isin(net.loc[net["source"] == name, "target"]).sum())

samples = list(counts.index)
splits = [set(c) for c in itertools.combinations(samples, 4) if samples[0] in c]
true_split = {s for s in samples if "HC" in s}
splits = [s for s in splits if s != true_split]
print("permutations:", len(splits))

rows = []
for i, group_a in enumerate(splits):
    meta = pd.DataFrame({"group": ["A" if s in group_a else "B" for s in samples]}, index=samples)
    dds = DeseqDataSet(counts=counts, metadata=meta, design="~group", quiet=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["group", "A", "B"], quiet=True)
    stats.summary()
    res = stats.results_df
    res["gene_name"] = gene_names.reindex(res.index).values
    perm_scores, _ = ulm_scores(res)
    for gene_set in perm_scores.columns:
        rows.append({"perm": i, "gene_set": gene_set, "score": perm_scores.loc["bulk", gene_set]})
    print(i + 1, "of", len(splits), flush=True)

null = pd.DataFrame(rows)
null.to_csv(RESULTS_DIR / "bulk_gene_sets_perm_null.tsv", sep="\t", index=False, float_format="%.4g")

for gene_set, row in observed.iterrows():
    d = null[null["gene_set"] == gene_set]["score"].abs()
    observed.loc[gene_set, "perm_pvalue"] = ((d >= abs(row["score"])).sum() + 1) / (len(d) + 1)
    observed.loc[gene_set, "null_abs_score_95th"] = d.quantile(0.95)

observed.index.name = "gene_set"
observed.to_csv(RESULTS_DIR / "bulk_gene_sets.tsv", sep="\t", float_format="%.4g")
print(observed.to_string())
