# Step 1. Extract healthy-reference distal nuclei from the KPMP Atlas v2 h5ad
# Paper: https://doi.org/10.64898/2026.11.13.766571

"""Extract healthy-reference distal nuclei (raw counts) from the KPMP Atlas v2 snRNA-seq h5ad.

Cells kept:
  - Conditions.Subtype = "Healthy Reference Tissue" or "Living Donor Healthy Reference Tissue (KPMP)"
    (stone-donor reference excluded)
  - CellStateLevel1 = "reference" (no adaptive/degenerative states)
  - SubclassLevel3 in DCT1, DCT2, CNT, CNT-PC, CCD-PC
  - DCT1 and CCD-PC randomly subsampled to 5,000 each (seed 1); others kept in full.
Output: data/human_atlas/healthy_distal_counts.mtx (+ barcodes, genes, obs CSV), genes as HGNC symbols.
"""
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
keep_types = ["DCT1", "DCT2", "CNT", "CNT-PC", "CCD-PC"]
sel = healthy & (obs["CellStateLevel1"] == "reference") & obs["SubclassLevel3"].isin(keep_types)
idx = np.where(sel.values)[0]

rng = np.random.default_rng(1)
types = obs["SubclassLevel3"].values[idx].astype(str)
chosen = []
for t in keep_types:
    ii = idx[types == t]
    if t in ("DCT1", "CCD-PC") and len(ii) > 5000:
        ii = np.sort(rng.choice(ii, 5000, replace=False))
    chosen.append(ii)
chosen = np.sort(np.concatenate(chosen))
print("cells selected:", len(chosen))

# Raw counts live in adata.raw (X is normalized). Read in row blocks.
raw = adata.raw
blocks = []
for start in range(0, len(chosen), 5000):
    rows = chosen[start:start + 5000]
    blocks.append(sp.csr_matrix(raw.X[rows, :]))
    print("read", start + len(rows))
X = sp.vstack(blocks).tocsr()
print("integer counts:", np.allclose(X.data, np.round(X.data)), "max:", X.data.max())

genes = raw.var["feature_name"].astype(str).values if "feature_name" in raw.var else adata.var.loc[raw.var_names, "feature_name"].astype(str).values
sub_obs = obs.iloc[chosen][["donor_id", "assay", "region", "SubclassLevel2", "SubclassLevel3", "Conditions.Subtype",
                            "nCount_RNA", "nFeature_RNA", "sex", "Age"]].copy()
sub_obs.insert(0, "cell", obs.index[chosen])

sio.mmwrite(str(BASE / "healthy_distal_counts.mtx"), X.T.tocsc())  # genes x cells for R
pd.Series(sub_obs["cell"]).to_csv(BASE / "healthy_distal_barcodes.tsv", index=False, header=False)
pd.Series(genes).to_csv(BASE / "healthy_distal_genes.tsv", index=False, header=False)
sub_obs.to_csv(BASE / "healthy_distal_obs.csv", index=False)
print(sub_obs["SubclassLevel3"].value_counts())
print("donors:", sub_obs["donor_id"].nunique())
