# Step 7. starCAT projection of the K = 6 programs into Xenium sample 2
# Paper: https://doi.org/10.64898/2026.11.13.766571

from pathlib import Path
import pandas as pd
import anndata as ad
from scipy.io import mmread
from starcat import starCAT

matrix_file = Path(r'cnmf/xenium_projection2/xenium_counts.mtx')
barcode_file = Path(r'cnmf/xenium_projection2/barcodes.tsv')
gene_file = Path(r'cnmf/xenium_projection2/genes.tsv')
reference_file = Path(r'cnmf/xenium_genes/results/xenium_cnmf/xenium_cnmf.starcat_spectra.k_6.dt_0_1.txt')
usage_file = Path(r'cnmf/xenium_projection2/xenium_K6_program_usage.csv')

print('Loading Xenium counts...')
X = mmread(matrix_file).tocsr()

barcodes = pd.read_csv(barcode_file, header=None, sep='\t')[0].astype(str).values
genes = pd.read_csv(gene_file, header=None, sep='\t')[0].astype(str).values

print('Matrix shape:', X.shape)
print('Number of barcodes:', len(barcodes))
print('Number of genes:', len(genes))

assert X.shape[0] == len(barcodes)
assert X.shape[1] == len(genes)

adata = ad.AnnData(X=X)
adata.obs_names = barcodes
adata.var_names = genes
adata.var_names_make_unique()

print('Loading fixed cNMF reference...')
model = starCAT(reference=str(reference_file))

print('Projecting fixed programs into Xenium...')
usage, scores = model.fit_transform(adata)

print('Usage matrix:', usage.shape)
print('Program names:', list(usage.columns))

usage.to_csv(usage_file)

print('Saved:', usage_file)
