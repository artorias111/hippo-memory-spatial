import tarfile

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from hippo_memory_spatial.config import PROCESSED_DIR, RAW_DIR, REPO_ROOT

# env variables from raw and processed dirs
TARBALL = RAW_DIR / "geo" / "GSE223066_split-pipe_outputs.tar.gz"
OUT_DIR = PROCESSED_DIR / "snrna"
OUT_FILE = PROCESSED_DIR / "snrna_raw.h5ad"
SAMPLES = REPO_ROOT / "metadata" / "samples.tsv"

def extract():
    if (OUT_DIR / "DGE.mtx").exists():
        print("already extracted")
        return
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("extracting")
    with tarfile.open(TARBALL) as tar:
        tar.extractall(OUT_DIR, filter="data")

def main():
    extract()
    obs = pd.read_csv(OUT_DIR / "cell_metadata.csv", index_col="bc_wells")
    var = pd.read_csv(OUT_DIR / "all_genes.csv", index_col="gene_id")
    print("reading DGE.mtx")
    X = sp.csr_matrix(scipy.io.mmread(OUT_DIR / "DGE.mtx"), dtype=np.float32)

    assert X.shape == (len(obs), len(var))
    assert obs.index.is_unique
    assert var.index.is_unique

    obs["condition"] = obs["sample"].str.extract(r"^(HC|SOR)", expand=False)

    sheet = pd.read_csv(SAMPLES, sep="\t")
    snrna = sheet[sheet["assay"] == "snrna"]
    assert set(obs["sample"]) == set(snrna["sample_id"])
    expected = snrna.set_index("sample_id")["condition"]
    assert (obs["condition"] == obs["sample"].map(expected)).all()

    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.write_h5ad(OUT_FILE)

    print(adata)
    print(adata.obs.groupby(["condition", "sample"], observed=True).size())


if __name__ == "__main__":
    main()
