import itertools

import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from hippo_memory_spatial.config import PROCESSED_DIR, REPO_ROOT, RESULTS_DIR

pdata = sc.read_h5ad(PROCESSED_DIR / "snrna_pseudobulk.h5ad")
main = pd.read_csv(RESULTS_DIR / "snrna_de.tsv", sep="\t")
observed = pd.read_csv(RESULTS_DIR / "snrna_gene_sets_ulm.tsv", sep="\t")
net = pd.read_csv(REPO_ROOT / "metadata" / "gene_sets" / "go_gene_sets.tsv", sep="\t")

samples = sorted(pdata.obs["sample"].unique())
splits = [set(c) for c in itertools.combinations(samples, 6) if samples[0] in c]
true_split = {s for s in samples if s.startswith("HC")}
splits = [s for s in splits if s != true_split]
print("permutations:", len(splits))

rows = []
for i, group_a in enumerate(splits):
    for cell_type in pdata.obs["cell_type"].unique():
        keep = main.loc[main["cell_type"] == cell_type, "gene_id"]
        pb = pdata[pdata.obs["cell_type"] == cell_type, keep.values].copy()

        counts = pd.DataFrame(np.rint(pb.X).astype(int), index=pb.obs_names, columns=pb.var_names)
        meta = pd.DataFrame({"group": ["A" if s in group_a else "B" for s in pb.obs["sample"]]}, index=pb.obs_names)

        dds = DeseqDataSet(counts=counts, metadata=meta, design="~group", quiet=True)
        dds.deseq2()
        stats = DeseqStats(dds, contrast=["group", "A", "B"], quiet=True)
        stats.summary()

        res = stats.results_df.dropna(subset=["stat"])
        res["gene_name"] = pb.var.loc[res.index, "gene_name"].values
        res = res.sort_values("baseMean", ascending=False).drop_duplicates("gene_name")

        stat_row = res.set_index("gene_name")[["stat"]].T
        stat_row.index = [cell_type]
        scores, _ = dc.mt.ulm(data=stat_row, net=net, tmin=5)
        for gene_set in scores.columns:
            rows.append({"perm": i, "cell_type": cell_type, "gene_set": gene_set, "score": scores.loc[cell_type, gene_set]})
    print(i + 1, "of", len(splits), flush=True)

null = pd.DataFrame(rows)
null.to_csv(RESULTS_DIR / "snrna_gene_sets_perm_null.tsv", sep="\t", index=False, float_format="%.4g")

summary = []
for _, row in observed.iterrows():
    d = null[(null["cell_type"] == row["cell_type"]) & (null["gene_set"] == row["gene_set"])]
    n_as_extreme = (d["score"].abs() >= abs(row["score"])).sum()
    summary.append({
        "cell_type": row["cell_type"],
        "gene_set": row["gene_set"],
        "score": row["score"],
        "ulm_pvalue": row["pvalue"],
        "perm_pvalue": (n_as_extreme + 1) / (len(d) + 1),
        "null_abs_score_95th": d["score"].abs().quantile(0.95),
    })
summary = pd.DataFrame(summary)
summary.to_csv(RESULTS_DIR / "snrna_gene_sets_perm.tsv", sep="\t", index=False, float_format="%.4g")
print(summary.to_string())
