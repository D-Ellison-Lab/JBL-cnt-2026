# Step 2. Extract healthy-reference cortical TAL and DCT1 nuclei (Fig. 5G control)
# Paper: https://doi.org/10.64898/2026.11.13.766571

"""Extract healthy-reference cortical TAL and DCT1 nuclei (raw counts) from the KPMP Atlas v2 snRNA-seq h5ad
for the TAL-DCT1 negative control of the transitional-state discovery procedure.

Cells kept (same filters as 02_extract_healthy_distal.py):
  - Conditions.Subtype = "Healthy Reference Tissue" or "Living Donor Healthy Reference Tissue (KPMP)"
  - CellStateLevel1 = "reference"
  - cortical TAL: SubclassLevel3 labels passed as --tal (macula densa and medullary TAL excluded), randomly
    subsampled to 5,000 (seed 1)
  - DCT1: the same 5,000 DCT1 nuclei already in data/human_atlas/healthy_distal_obs.csv
Usage: python -I 13_extract_tal_dct1.py --inspect          (print TAL / MD label levels and exit)
       python -I 13_extract_tal_dct1.py --tal C-TAL [...]  (extract)
Output: data/human_atlas/healthy_tal_dct1_counts.mtx (+ barcodes, genes, obs CSV), genes x cells.
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

BASE = Path(r"data/human_atlas")
adata = ad.read_h5ad(BASE / "KPMP_v2_snRNA_human_kidney.h5ad", backed="r")
obs = adata.obs
healthy = obs["Conditions.Subtype"].isin(["Healthy Reference Tissue", "Living Donor Healthy Reference Tissue (KPMP)"])
ref = healthy & (obs["CellStateLevel1"] == "reference")

if "--inspect" in sys.argv:
    tal = obs["SubclassLevel2"].astype(str).str.contains("TAL|MD", case=False) | \
          obs["SubclassLevel3"].astype(str).str.contains("TAL|MD|macula", case=False)
    print(pd.crosstab(obs.loc[tal, "SubclassLevel3"].astype(str), obs.loc[tal, "SubclassLevel2"].astype(str)))
    print("\nhealthy reference only:")
    print(obs.loc[tal & ref, "SubclassLevel3"].astype(str).value_counts())
    sys.exit(0)

tal_labels = sys.argv[sys.argv.index("--tal") + 1:]
tal_idx = np.where((ref & obs["SubclassLevel3"].astype(str).isin(tal_labels)).values)[0]
rng = np.random.default_rng(1)
if len(tal_idx) > 5000:
    tal_idx = np.sort(rng.choice(tal_idx, 5000, replace=False))
dct_cells = pd.read_csv(BASE / "healthy_distal_obs.csv")
dct_cells = dct_cells.loc[dct_cells["SubclassLevel3"] == "DCT1", "cell"].values
dct_idx = np.sort(obs.index.get_indexer(dct_cells))
assert (dct_idx >= 0).all()
chosen = np.sort(np.concatenate([tal_idx, dct_idx]))
print("TAL:", len(tal_idx), "DCT1:", len(dct_idx))

raw = adata.raw
X = sp.vstack([sp.csr_matrix(raw.X[chosen[s:s + 5000], :]) for s in range(0, len(chosen), 5000)]).tocsr()
print("integer counts:", np.allclose(X.data, np.round(X.data)))
genes = raw.var["feature_name"].astype(str).values if "feature_name" in raw.var else adata.var.loc[raw.var_names, "feature_name"].astype(str).values
sub_obs = obs.iloc[chosen][["donor_id", "assay", "region", "SubclassLevel2", "SubclassLevel3", "Conditions.Subtype",
                            "nCount_RNA", "nFeature_RNA", "sex", "Age"]].copy()
sub_obs.insert(0, "cell", obs.index[chosen])
sio.mmwrite(str(BASE / "healthy_tal_dct1_counts.mtx"), X.T.tocsc())
pd.Series(sub_obs["cell"]).to_csv(BASE / "healthy_tal_dct1_barcodes.tsv", index=False, header=False)
pd.Series(genes).to_csv(BASE / "healthy_tal_dct1_genes.tsv", index=False, header=False)
sub_obs.to_csv(BASE / "healthy_tal_dct1_obs.csv", index=False)
print(sub_obs["SubclassLevel3"].value_counts()); print("donors:", sub_obs["donor_id"].nunique())
