# Extract normal, reference-state distal nuclei from the KPMP v2 mouse atlas
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Used by Supplemental Figs. 18G-I and 20.

"""Extract normal (Ref + Sham), reference-state distal nuclei from the KPMP v2 mouse atlas.

Kept: disease == normal; CellStateLevel2 == reference; SubclassLevel3 in DCT1, DCT2, CNT, CNT-PC, CCD-PC
(DCT and CCD-PC are kept as neighbours for comparison; the CNT analysis starts from CNT + CNT-PC).
Writes raw counts (genes x cells, MatrixMarket), gene symbols, barcodes and metadata to data/mouse_atlas/.

Usage: python -I 03_extract_normal_distal.py <h5ad> <out_dir>
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

h5ad, out = sys.argv[1], Path(sys.argv[2])
a = ad.read_h5ad(h5ad, backed="r")
o = a.obs
keep_types = ["DCT1", "DCT2", "CNT", "CNT-PC", "CCD-PC"]
m = ((o["disease"].astype(str) == "normal") & (o["CellStateLevel2"].astype(str) == "reference")
     & o["SubclassLevel3"].astype(str).isin(keep_types)).values
idx = np.where(m)[0]
print("nuclei kept:", len(idx))
raw = a.raw
X = raw.X[idx, :] if raw is not None else a.X[idx, :]
X = sp.csr_matrix(X)
print("max value (should be integer counts):", X.max(), "| non-integer entries:", int((X.data % 1 != 0).sum()))
var = raw.var if raw is not None else a.var
sym = var["feature_name"].astype(str).values if "feature_name" in var.columns else a.var.loc[var.index, "feature_name"].astype(str).values
sio.mmwrite(out / "normal_distal_counts.mtx", X.T.tocsc())
pd.Series(sym).to_csv(out / "normal_distal_genes.tsv", index=False, header=False)
pd.Series(o.index[idx]).to_csv(out / "normal_distal_barcodes.tsv", index=False, header=False)
cols = ["donor_id", "library", "experiment", "source", "assay", "condition_level2", "injury_condition", "sex", "age_group",
        "SubclassLevel3", "SubclassLevel2", "SubclassLevel1", "Clusters", "nCount_RNA", "nFeature_RNA", "percent.mt"]
meta = o.iloc[idx][cols].copy(); meta.index.name = "cell"
meta.to_csv(out / "normal_distal_obs.csv")
print(meta.groupby(["SubclassLevel3", "condition_level2"], observed=True).size().unstack())
