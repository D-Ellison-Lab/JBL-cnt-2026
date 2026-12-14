# Gaussian mixtures (1-5 components), K by BIC
# Paper: https://doi.org/10.64898/2026.11.13.766571

"""Fit Gaussian mixtures (1-5 components, full covariance) to the two smoothed program scores, choose K by BIC.

Usage: python -I gmm_select.py <in.csv with columns cell,k1,k2> <out_prefix>
Writes <out_prefix>_bic.csv, <out_prefix>_components.csv (means, weights), <out_prefix>_assign.csv (cell, comp, maxpost).
"""
import sys

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

d = pd.read_csv(sys.argv[1]); X = d[["k1", "k2"]].to_numpy(); pre = sys.argv[2]
fits, rows = {}, []
for k in range(1, 6):
    g = GaussianMixture(n_components=k, covariance_type="full", n_init=10, random_state=1).fit(X)
    fits[k] = g; rows.append({"K": k, "BIC": g.bic(X)})
bic = pd.DataFrame(rows); bic.to_csv(pre + "_bic.csv", index=False)
best = int(bic.loc[bic.BIC.idxmin(), "K"]); g = fits[best]
comp = pd.DataFrame({"comp": range(best), "mean_k1": g.means_[:, 0], "mean_k2": g.means_[:, 1], "weight": g.weights_})
comp.to_csv(pre + "_components.csv", index=False)
P = g.predict_proba(X)
pd.DataFrame({"cell": d.cell, "comp": P.argmax(1), "maxpost": P.max(1)}).to_csv(pre + "_assign.csv", index=False)
print("best K:", best); print(bic.round(1).to_string(index=False)); print(comp.round(3).to_string(index=False))
