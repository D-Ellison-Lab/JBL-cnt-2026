# Step 4. cNMF consensus and export (K = 6)
# Paper: https://doi.org/10.64898/2026.11.13.766571

# -*- coding: utf-8 -*-
"""
Created on Mon Sep 28 11:14:17 2026

"""

from pathlib import Path
import pandas as pd
from cnmf import cNMF


# ============================================================
# PATHS
# ============================================================

project_dir = Path(r".")

analysis_dir = (
    project_dir
    / "cnmf"
    / "xenium_genes"
)

results_dir = (
    analysis_dir
    / "results"
)

analysis_name = "xenium_cnmf"


# ============================================================
# SETTINGS
# ============================================================

# K chosen from the K-selection plot
chosen_k = 6

density_threshold = 0.1

# Number of top genes to export for each program
n_top_genes = 100


# ============================================================
# SAFETY CHECK
# ============================================================

if chosen_k is None:
    raise ValueError(
        "Choose K first! Change chosen_k = None to something like chosen_k = 6."
    )


# ============================================================
# INITIALIZE EXISTING cNMF ANALYSIS
# ============================================================

cnmf_obj = cNMF(
    output_dir=str(results_dir),
    name=analysis_name
)


# ============================================================
# STEP 1: CONSENSUS
# ============================================================

print()
print("======================================")
print("RUNNING CONSENSUS")
print("======================================")
print("K:", chosen_k)
print("Density threshold:", density_threshold)
print()


cnmf_obj.consensus(
    k=chosen_k,
    density_threshold=density_threshold,
    show_clustering=True,
    close_clustergram_fig=False
)


print()
print("Consensus complete.")


# ============================================================
# STEP 2: LOAD FINAL RESULTS
# ============================================================

print()
print("======================================")
print("LOADING RESULTS")
print("======================================")
print()


usage, spectra_scores, spectra_tpm, top_genes = cnmf_obj.load_results(
    K=chosen_k,
    density_threshold=density_threshold,
    n_top_genes=n_top_genes,
    norm_usage=True
)


# ============================================================
# INSPECT DIMENSIONS
# ============================================================

print("Usage matrix:")
print(usage.shape)

print()
print("Gene spectra scores:")
print(spectra_scores.shape)

print()
print("Gene spectra TPM:")
print(spectra_tpm.shape)

print()
print("Top genes:")
print(top_genes.shape)


# ============================================================
# STEP 3: CREATE EXPORT FOLDER
# ============================================================

export_dir = (
    analysis_dir
    / "exports"
    / f"K{chosen_k}"
)

export_dir.mkdir(
    parents=True,
    exist_ok=True
)


# ============================================================
# STEP 4: EXPORT RESULTS
# ============================================================

usage.to_csv(
    export_dir / f"K{chosen_k}_program_usage.csv"
)

spectra_scores.to_csv(
    export_dir / f"K{chosen_k}_gene_spectra_scores.csv"
)

spectra_tpm.to_csv(
    export_dir / f"K{chosen_k}_gene_spectra_tpm.csv"
)

top_genes.to_csv(
    export_dir / f"K{chosen_k}_top_genes.csv",
    index=False
)


# ============================================================
# STEP 5: QUICK SUMMARY
# ============================================================

print()
print("======================================")
print("EXPORT COMPLETE")
print("======================================")

print()
print("Files saved to:")
print(export_dir)

print()
print("Number of cells:", usage.shape[0])
print("Number of programs:", usage.shape[1])
print("Number of genes scored:", spectra_scores.shape[0])

print()
print("First few rows of program usage:")
print(usage.head())

print()
print("Top genes:")
print(top_genes.head(20))

print()
print("DONE.")
