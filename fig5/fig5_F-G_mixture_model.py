# Figure 5F-G. Gaussian mixture models (human CNT and the TAL/DCT1 control)
# Paper: https://doi.org/10.64898/2026.11.13.766571
#
# Python (scikit-learn) part of the figure.


# ============================================================================
# Figure 5F: Mixture model of CNT1-end and CNT2-end scores in human CNT
# ============================================================================

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

data_dir = "."
scores = pd.read_csv(data_dir + "/data/human_atlas/human_cnt_program_scores.csv")
X = scores[["cnt1_score", "cnt2_score"]].to_numpy()

# Fit 1 to 5 components and keep the number with the lowest BIC
fits = {}
bic = {}
for k in range(1, 6):
    fits[k] = GaussianMixture(n_components=k, covariance_type="full", n_init=10, random_state=1).fit(X)
    bic[k] = fits[k].bic(X)
best_k = min(bic, key=bic.get)
model = fits[best_k]
print("BIC:", {k: round(v, 1) for k, v in bic.items()}, "| best number of components:", best_k)

# Name each component by its center
centers = model.means_
both = (centers[:, 0] >= 0.25) & (centers[:, 0] <= 0.75) & (centers[:, 1] >= 0.25) & (centers[:, 1] <= 0.75)
names = np.where(both, "CNTt", np.where(centers[:, 0] > centers[:, 1], "CNT1", "CNT2"))
clouds = pd.DataFrame({"name": names, "cnt1_score": centers[:, 0], "cnt2_score": centers[:, 1],
                       "weight": model.weights_})
print(clouds.round(2))
clouds.to_csv(data_dir + "/data/human_atlas/human_cnt_gmm_clouds.csv", index=False)

# Probability of each group = sum over its components; assign if >= 0.8
prob = model.predict_proba(X)
group_prob = pd.DataFrame({g: prob[:, names == g].sum(axis=1) for g in ["CNT1", "CNTt", "CNT2"]})
call = np.where(group_prob.max(axis=1) >= 0.8, group_prob.idxmax(axis=1), "uncertain")

calls = pd.concat([scores[["cell"]], group_prob.add_prefix("prob_"), pd.DataFrame({"call": call})], axis=1)
calls.to_csv(data_dir + "/data/human_atlas/human_cnt_gmm_calls.csv", index=False)
print(calls["call"].value_counts(normalize=True).mul(100).round(1))

# ============================================================================
# Figure 5G: The same model applied to two adjacent segments, TAL and DCT1
# ============================================================================

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

data_dir = r.data_dir
scores = pd.read_csv(data_dir + "/data/human_atlas/human_tal_dct1_program_scores.csv")
X = scores[["tal_score", "dct1_score"]].to_numpy()

fits = {}
bic = {}
for k in range(1, 6):
    fits[k] = GaussianMixture(n_components=k, covariance_type="full", n_init=10, random_state=1).fit(X)
    bic[k] = fits[k].bic(X)
best_k = min(bic, key=bic.get)
model = fits[best_k]

centers = model.means_
both = (centers[:, 0] >= 0.25) & (centers[:, 0] <= 0.75) & (centers[:, 1] >= 0.25) & (centers[:, 1] <= 0.75)
names = np.where(both, "transitional", np.where(centers[:, 0] > centers[:, 1], "TAL", "DCT1"))
clouds = pd.DataFrame({"name": names, "tal_score": centers[:, 0], "dct1_score": centers[:, 1],
                       "weight": model.weights_})
print(clouds.round(2))
clouds.to_csv(data_dir + "/data/human_atlas/human_tal_dct1_gmm_clouds.csv", index=False)

prob = model.predict_proba(X)
group_prob = pd.DataFrame({g: prob[:, names == g].sum(axis=1) for g in ["TAL", "transitional", "DCT1"]})
call = np.where(group_prob.max(axis=1) >= 0.8, group_prob.idxmax(axis=1), "uncertain")

calls = pd.concat([scores[["cell"]], group_prob.add_prefix("prob_"), pd.DataFrame({"call": call})], axis=1)
calls.to_csv(data_dir + "/data/human_atlas/human_tal_dct1_gmm_calls.csv", index=False)
print(calls["call"].value_counts(normalize=True).mul(100).round(1))
