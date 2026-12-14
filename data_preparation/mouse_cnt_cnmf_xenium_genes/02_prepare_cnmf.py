# Step 2. Prepare the h5ad for cNMF (Xenium genes)
# Paper: https://doi.org/10.64898/2026.11.13.766571

# -*- coding: utf-8 -*-
"""
Created on Mon Sep 28 09:54:00 2026

"""

from pathlib import Path
from scipy.io import mmread
import pandas as pd
import anndata as ad

# -----------------------------
# PATHS
# -----------------------------

project_dir = Path(r".")
cnmf_dir = project_dir / "cnmf" / "xenium_genes"

matrix_file = cnmf_dir / "raw_counts.mtx"
barcode_file = cnmf_dir / "barcodes.tsv"
gene_file = cnmf_dir / "genes.tsv"

output_file = cnmf_dir / "CNT_VEH_XeniumGenes_counts.h5ad"


# -----------------------------
# LOAD FILES
# -----------------------------

X = mmread(matrix_file).tocsr()

barcodes = pd.read_csv(
    barcode_file,
    header=None,
    sep="\t"
)[0].astype(str).values

genes = pd.read_csv(
    gene_file,
    header=None,
    sep="\t"
)[0].astype(str).values


# -----------------------------
# CHECK DIMENSIONS
# -----------------------------

print("Matrix shape:", X.shape)
print("Number of barcodes:", len(barcodes))
print("Number of genes:", len(genes))

assert X.shape[0] == len(barcodes), \
    "Matrix rows do not match number of barcodes"

assert X.shape[1] == len(genes), \
    "Matrix columns do not match number of genes"


# -----------------------------
# CREATE ANNDATA
# -----------------------------

adata = ad.AnnData(X=X)

adata.obs_names = barcodes
adata.var_names = genes

adata.var_names_make_unique()


# -----------------------------
# SAVE
# -----------------------------

adata.write_h5ad(output_file)

print()
print("Saved:", output_file)
print(adata)

# -----------------------------
# SANITY CHECKS
# -----------------------------

import numpy as np

print("Minimum count:", X.min())
print("Maximum count:", X.max())
print(
    "Cells with zero total counts:",
    np.sum(np.asarray(X.sum(axis=1)).ravel() == 0)
)
print(
    "Genes with zero total counts:",
    np.sum(np.asarray(X.sum(axis=0)).ravel() == 0)
)

# -----------------------------
# CHECK WHETHER COUNTS ARE INTEGER
# -----------------------------

values = X.data

fractional_values = values[values % 1 != 0]

print("Non-zero entries:", len(values))
print("Fractional non-zero entries:", len(fractional_values))
print(
    "Percent fractional:",
    100 * len(fractional_values) / len(values)
)

print("First 20 non-zero values:")
print(values[:20])

print("First 20 fractional values:")
print(fractional_values[:20])

# -----------------------------
# REMOVE ZERO-COUNT GENES
# -----------------------------

import numpy as np

gene_totals = np.asarray(X.sum(axis=0)).ravel()
keep_genes = gene_totals > 0

X = X[:, keep_genes]
genes = genes[keep_genes]

print("Genes before filtering:", len(gene_totals))
print("Genes after filtering:", X.shape[1])

print(
    "Zero-count genes after filtering:",
    np.sum(np.asarray(X.sum(axis=0)).ravel() == 0)
)

print(
    "Zero-count cells after filtering:",
    np.sum(np.asarray(X.sum(axis=1)).ravel() == 0)
)

adata = ad.AnnData(X=X)

adata.obs_names = barcodes
adata.var_names = genes
adata.var_names_make_unique()

adata.write_h5ad(output_file)

print(adata)
print("Saved:", output_file)

# -----------------------------
# SAVE GENES USED FOR cNMF
# -----------------------------

genes_file = cnmf_dir / "genes_for_cnmf.txt"

pd.Series(genes).to_csv(
    genes_file,
    index=False,
    header=False
)

print("Gene list saved:", genes_file)
print("Genes for cNMF:", len(genes))
