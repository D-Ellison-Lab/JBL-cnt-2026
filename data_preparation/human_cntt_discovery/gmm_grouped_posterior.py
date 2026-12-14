# Grouped posteriors per nucleus
# Paper: https://doi.org/10.64898/2026.11.13.766571

"""Re-fit the BIC-chosen mixture (same settings, same seed) and write per-group posteriors, where a group sums the
posteriors of all components with the same name (CNT1-like / both (CNTt) / CNT2-like). A nucleus is assigned to a
group if its summed posterior >= 0.8, else 'uncertain'.

Usage: python -I gmm_grouped_posterior.py <prefix>   (reads <prefix>_scores.csv, <prefix>_bic.csv; writes <prefix>_grouped.csv)
"""
import sys

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

pre = sys.argv[1]
d = pd.read_csv(pre + "_scores.csv"); X = d[["k1", "k2"]].to_numpy()
bic = pd.read_csv(pre + "_bic.csv"); k = int(bic.loc[bic.BIC.idxmin(), "K"])
g = GaussianMixture(n_components=k, covariance_type="full", n_init=10, random_state=1).fit(X)
m = g.means_
both = (m[:, 0] >= 0.25) & (m[:, 0] <= 0.75) & (m[:, 1] >= 0.25) & (m[:, 1] <= 0.75)
name = np.where(both, "both (CNTt)", np.where(m[:, 0] > m[:, 1], "CNT1-like", "CNT2-like"))
P = g.predict_proba(X)
G = pd.DataFrame({n: P[:, name == n].sum(1) for n in ["CNT1-like", "both (CNTt)", "CNT2-like"]})
top = G.idxmax(axis=1); call = np.where(G.max(axis=1) >= 0.8, top, "uncertain")
out = pd.concat([d[["cell"]], G.add_prefix("post_"), pd.DataFrame({"call": call})], axis=1)
out.to_csv(pre + "_grouped.csv", index=False)
print(pre, "K =", k, "| components:", list(zip(name, np.round(m, 2).tolist())))
print(pd.Series(call).value_counts(normalize=True).mul(100).round(1).to_string())
