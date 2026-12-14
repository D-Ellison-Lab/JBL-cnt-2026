# Step 6. starCAT projection of the full-gene mouse CNT programs into human nuclei
# Paper: https://doi.org/10.64898/2026.11.13.766571

"""Project the full-gene mouse CNT programs into healthy human distal nuclei with starCAT.

Usage: python -I 04_starcat_project_human.py <K>
Query: all healthy-reference distal nuclei extracted earlier (DCT1, DCT2, CNT, CNT-PC, CCD-PC;
data/human_atlas/healthy_distal_*), raw counts. Reference: starcat_spectra_k<K>_HUMAN.txt.
Output: cnmf/full_genes/results/human_projection_k<K>_usage.csv (normalized usage per nucleus).
"""
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
import scipy.io as sio
from starcat import starCAT

K = int(sys.argv[1])
BASE = Path(r".")
d = BASE / "cnmf/full_genes/results/cnt_full_cnmf"
hdir = BASE / "data/human_atlas"

X = sio.mmread(hdir / "healthy_distal_counts.mtx").tocsr().T.tocsr()   # stored genes x cells
genes = pd.read_csv(hdir / "healthy_distal_genes.tsv", header=None)[0].astype(str).values
cells = pd.read_csv(hdir / "healthy_distal_barcodes.tsv", header=None)[0].astype(str).values
q = ad.AnnData(X=X)
q.obs_names = cells
q.var_names = genes
q.var_names_make_unique()

model = starCAT(reference=str(d / f"starcat_spectra_k{K}_HUMAN.txt"), cachedir=str(d / "starcat_cache"))
usage, _ = model.fit_transform(q)
usage.to_csv(d.parent / f"human_projection_k{K}_usage.csv")
print("usage:", usage.shape, list(usage.columns))
