import urllib.request
from datetime import date

import pandas as pd

from hippo_memory_spatial.config import REPO_ROOT

GO_TERMS = {
    "GO:0006281": "dna_repair",
    "GO:0006338": "chromatin_remodeling",
    "GO:0010526": "te_silencing",
}

URL = (
    "https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch"
    "?goId={go}&goUsage=descendants&goUsageRelationships=is_a,part_of,occurs_in"
    "&taxonId=10090&taxonUsage=exact&geneProductType=protein"
    "&selectedFields=symbol&downloadLimit=50000"
)

rows = []
for go_id, name in GO_TERMS.items():
    request = urllib.request.Request(URL.format(go=go_id), headers={"Accept": "text/tsv"})
    with urllib.request.urlopen(request) as response:
        lines = response.read().decode().splitlines()[1:]
    symbols = sorted(set(lines))
    print(go_id, name, len(symbols))
    for symbol in symbols:
        rows.append({"source": name, "target": symbol, "go_id": go_id})

out_dir = REPO_ROOT / "metadata" / "gene_sets"
out_dir.mkdir(exist_ok=True)
pd.DataFrame(rows).to_csv(out_dir / "go_gene_sets.tsv", sep="\t", index=False)
(out_dir / "README.md").write_text(
    f"Downloaded from QuickGO on {date.today()}. Mouse (taxon 10090), proteins, "
    "term plus descendants (is_a, part_of, occurs_in).\n"
    "Frozen: not re-run by `pixi run all`. Re-running changes the lists.\n"
)
