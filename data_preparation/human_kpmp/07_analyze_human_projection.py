# Step 7. Human program usage tables
# Paper: https://doi.org/10.64898/2026.11.13.766571

"""Is the mouse CNTt program used in healthy human CNT?

Usage: python -I 05_analyze_human_projection.py <K> <CNT1 program> <CNTt program> <CNT2 program>
Programs are given by the mouse mapping (e.g. K=5: P2 = CNT1, P1 = CNTt, P3 = CNT2).

Calibration: the mouse VEH CNT cells are projected with starCAT through the SAME ortholog-
restricted gene set as the human query, so mouse and human are compared on equal terms.
Usage is renormalized over the three CNT programs (other programs = ambient / immune).

Reports, for mouse (calibration) and human:
  - mean CNT-program usage by state / atlas label
  - fraction of nuclei whose highest CNT program is CNTt
  - CNTt usage along the CNT1->CNT2 axis (does it peak in the middle?)
  - per-donor fraction of CNTt-dominant nuclei (human, confident CNT)
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io as sio
from starcat import starCAT

K = int(sys.argv[1]); p_cnt1, p_cntt, p_cnt2 = sys.argv[2:5]
BASE = Path(r".")
R = BASE / "cnmf/full_genes/results"
d = R / "cnt_full_cnmf"
out = R / f"human_projection_k{K}_analysis"; out.mkdir(exist_ok=True)
pd.set_option("display.width", 220, "display.max_columns", 20)

# ---- Mouse calibration: same ortholog-restricted reference, mouse gene names -----------
orth = pd.read_csv(BASE / "data/orthologs/mouse_human_one2one_ensembl_jun2026.csv")
h2m = dict(zip(orth.human_symbol, orth.mouse_symbol))
href = pd.read_csv(d / f"starcat_spectra_k{K}_HUMAN.txt", sep="\t", index_col=0)
hdir = BASE / "data/human_atlas"
hgenes = set(pd.read_csv(hdir / "healthy_distal_genes.tsv", header=None)[0].astype(str))
shared_h = [g for g in href.columns if g in hgenes]                 # genes actually usable in human
mref = href[shared_h].copy(); mref.columns = [h2m[g] for g in shared_h]
mref_file = out / "starcat_spectra_mouse_ortholog_restricted.txt"; mref.to_csv(mref_file, sep="\t")

fg = BASE / "cnmf/full_genes"
Xm = sio.mmread(fg / "cnt_full_counts.mtx").tocsr()
qm = ad.AnnData(X=Xm)
qm.obs_names = pd.read_csv(fg / "cnt_full_barcodes.tsv", header=None)[0].astype(str).values
qm.var_names = pd.read_csv(fg / "cnt_full_genes.tsv", header=None)[0].astype(str).values
mu, _ = starCAT(reference=str(mref_file), cachedir=str(out / "cache")).fit_transform(qm)
mu.columns = [c.replace("GEP", "") for c in mu.columns]
mstates = pd.read_csv(fg / "cnt_full_cell_states.csv", index_col="cell")

hu = pd.read_csv(R / f"human_projection_k{K}_usage.csv", index_col=0)
hu.columns = [c.replace("GEP", "") for c in hu.columns]
hobs = pd.read_csv(hdir / "healthy_distal_obs.csv", index_col="cell")
final = set(pd.read_csv(BASE / "results/human_atlas_CNT/reanalysis/tables/final_nuclei_label_transfer.csv").cell)

def renorm(u):
    v = u[[p_cnt1, p_cntt, p_cnt2]].copy()
    v = v.div(v.sum(axis=1), axis=0)
    v.columns = ["CNT1_prog", "CNTt_prog", "CNT2_prog"]
    v["top"] = v[["CNT1_prog", "CNTt_prog", "CNT2_prog"]].idxmax(axis=1).str.replace("_prog", "")
    v["axis"] = v["CNT2_prog"] - v["CNT1_prog"]
    v["cnt_share_raw"] = u[[p_cnt1, p_cntt, p_cnt2]].sum(axis=1) / u.sum(axis=1)
    return v

m = renorm(mu).join(mstates)
h = renorm(hu).join(hobs)
h["confident_CNT"] = h.index.isin(final)

def summarize(df, group, label):
    s = df.groupby(group).agg(n=("top", "size"),
                              CNT1_prog=("CNT1_prog", "mean"), CNTt_prog=("CNTt_prog", "mean"), CNT2_prog=("CNT2_prog", "mean"),
                              pct_top_CNT1=("top", lambda x: 100 * (x == "CNT1").mean()),
                              pct_top_CNTt=("top", lambda x: 100 * (x == "CNTt").mean()),
                              pct_top_CNT2=("top", lambda x: 100 * (x == "CNT2").mean()),
                              raw_CNT_share=("cnt_share_raw", "median"))
    s.insert(0, "dataset", label)
    return s.round(3)

t1 = summarize(m, "state", "mouse (calibration)")
t2 = summarize(h, "SubclassLevel3", "human healthy (all distal)")
t3 = summarize(h[h.confident_CNT], "SubclassLevel3", "human confident CNT")
summary = pd.concat([t1, t2, t3]); summary.to_csv(out / "usage_by_group.csv")
print("== Renormalized CNT-program usage by group\n", summary)

# CNTt usage along the axis (10 bins of the CNT2-CNT1 axis), mouse vs human confident CNT
def along_axis(df, label):
    b = pd.cut(df["axis"], bins=np.linspace(-1, 1, 11))
    r = df.groupby(b, observed=True).agg(n=("CNTt_prog", "size"), mean_CNTt=("CNTt_prog", "mean"),
                                         pct_top_CNTt=("top", lambda x: 100 * (x == "CNTt").mean()))
    r.insert(0, "dataset", label); return r.round(3)
ax = pd.concat([along_axis(m, "mouse"), along_axis(h[h.confident_CNT], "human confident CNT")])
ax.to_csv(out / "cntt_along_axis.csv"); print("\n== CNTt program along the CNT1->CNT2 axis\n", ax)

# per donor
hc = h[h.confident_CNT]
pdn = hc.groupby("donor_id").agg(n=("top", "size"), pct_top_CNTt=("top", lambda x: 100 * (x == "CNTt").mean()),
                                 mean_CNTt=("CNTt_prog", "mean"))
pdn = pdn[pdn.n >= 50]; pdn.to_csv(out / "per_donor_cntt.csv")
print(f"\n== Per donor (>= 50 confident CNT nuclei, n = {len(pdn)}): % CNTt-dominant median {pdn.pct_top_CNTt.median():.1f} "
      f"(IQR {pdn.pct_top_CNTt.quantile(.25):.1f}-{pdn.pct_top_CNTt.quantile(.75):.1f}); mean CNTt usage median {pdn.mean_CNTt.median():.3f}")
mrep = m.groupby("Rep").agg(pct_top_CNTt=("top", lambda x: 100 * (x == "CNTt").mean()), mean_CNTt=("CNTt_prog", "mean"))
print("Mouse per replicate:\n", mrep.round(3))
h.to_csv(out / "human_usage_per_nucleus.csv"); m.to_csv(out / "mouse_calibration_usage_per_cell.csv")
