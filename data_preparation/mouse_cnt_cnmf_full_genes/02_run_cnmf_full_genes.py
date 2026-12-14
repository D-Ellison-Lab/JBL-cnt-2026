# Step 2. Full-gene CNT-only cNMF (K = 5 chosen)
# Paper: https://doi.org/10.64898/2026.11.13.766571

"""Full-gene CNT-only cNMF (CALB1-INTACT VEH CNT nuclei, all genes).

Mirrors cnmf/02_run_cnmf.py (K = 2..10, 100 iterations, seed 14, Frobenius), except the gene
input: instead of the 4,472 Xenium-panel genes, cNMF selects its standard 2,000 most variable
genes from all genes. Factorization runs in 12 parallel workers.
"""
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import scanpy as sc
import scipy.io as io

BASE = Path(r"cnmf/full_genes")
NAME = "cnt_full_cnmf"
H5AD = BASE / "cnt_full_counts.h5ad"
N_WORKERS = 12


def main():
    from cnmf import cNMF
    if not H5AD.exists():
        X = io.mmread(BASE / "cnt_full_counts.mtx").tocsr()
        ad = sc.AnnData(X=X)
        ad.obs_names = pd.read_csv(BASE / "cnt_full_barcodes.tsv", header=None)[0].astype(str).values
        ad.var_names = pd.read_csv(BASE / "cnt_full_genes.tsv", header=None)[0].astype(str).values
        ad.write(H5AD)
    out = BASE / "results"; out.mkdir(exist_ok=True)
    c = cNMF(output_dir=str(out), name=NAME)
    c.prepare(counts_fn=str(H5AD), components=list(range(2, 11)), n_iter=100, seed=14,
              num_highvar_genes=2000, beta_loss="frobenius")
    env = dict(os.environ, OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
    code = ("from cnmf import cNMF; import sys; "
            f"c = cNMF(output_dir=r'{out}', name='{NAME}'); c.factorize(worker_i=int(sys.argv[1]), total_workers={N_WORKERS})")
    procs = [subprocess.Popen([sys.executable, "-I", "-c", code, str(i)], env=env) for i in range(N_WORKERS)]
    if any(p.wait() for p in procs):
        raise SystemExit("factorize failed")
    c.combine()
    c.k_selection_plot(close_fig=True)
    import numpy as np
    f = np.load(out / NAME / f"{NAME}.k_selection_stats.df.npz", allow_pickle=True)
    stats = pd.DataFrame(f["data"], index=f["index"], columns=f["columns"])
    stats.to_csv(out / NAME / f"{NAME}.k_selection_stats.csv", index=False)
    print(stats)


if __name__ == "__main__":
    main()
