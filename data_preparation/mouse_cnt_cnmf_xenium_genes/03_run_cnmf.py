# Step 3. Run cNMF (Xenium genes)
# Paper: https://doi.org/10.64898/2026.11.13.766571

# -*- coding: utf-8 -*-
"""
Created on Mon Sep 28 10:12:04 2026

"""

from pathlib import Path
import numpy as np
from cnmf import cNMF


# -----------------------------
# PATHS
# -----------------------------

project_dir = Path(r".")

analysis_dir = (
    project_dir
    / "cnmf"
    / "xenium_genes"
)

counts_file = (
    analysis_dir
    / "CNT_VEH_XeniumGenes_counts.h5ad"
)

genes_file = (
    analysis_dir
    / "genes_for_cnmf.txt"
)

results_dir = (
    analysis_dir
    / "results"
)

results_dir.mkdir(
    parents=True,
    exist_ok=True
)


# -----------------------------
# SETTINGS
# -----------------------------

analysis_name = "xenium_cnmf"

components = np.arange(2, 11)

n_iter = 100

seed = 14


print("Counts file:", counts_file)
print("Genes file:", genes_file)
print("Results directory:", results_dir)
print("K values:", components)


# -----------------------------
# CHECK FILES EXIST
# -----------------------------

assert counts_file.exists(), \
    f"Counts file not found: {counts_file}"

assert genes_file.exists(), \
    f"Genes file not found: {genes_file}"


# -----------------------------
# INITIALIZE cNMF
# -----------------------------

cnmf_obj = cNMF(
    output_dir=str(results_dir),
    name=analysis_name
)


# -----------------------------
# STEP 1: PREPARE
# -----------------------------

print("\n--- PREPARE ---")

cnmf_obj.prepare(
    counts_fn=str(counts_file),
    components=components,
    n_iter=n_iter,
    seed=seed,
    genes_file=str(genes_file)
)

print("Prepare complete.")


# -----------------------------
# STEP 2: FACTORIZE
# -----------------------------

print("\n--- FACTORIZE ---")

cnmf_obj.factorize(
    worker_i=0,
    total_workers=1
)

print("Factorization complete.")


# -----------------------------
# STEP 3: COMBINE
# -----------------------------

print("\n--- COMBINE ---")

cnmf_obj.combine()

print("Combine complete.")


# -----------------------------
# STEP 4: K SELECTION
# -----------------------------

print("\n--- K SELECTION ---")

cnmf_obj.k_selection_plot(
    close_fig=False
)

print("K-selection complete.")


print("\nAll cNMF pre-consensus steps finished.")
