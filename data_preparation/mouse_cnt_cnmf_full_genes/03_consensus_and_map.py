# Step 3. cNMF consensus, program-to-state mapping and human-ortholog starCAT reference
# Paper: https://doi.org/10.64898/2026.11.13.766571

"""Consensus for the chosen K, map programs to mouse CNT states, and build a human-ortholog
starCAT reference.

Usage: python -I 03_consensus_and_map.py <K>
Outputs (cnmf/full_genes/results/cnt_full_cnmf/):
  program_usage_by_state_k<K>.csv    mean normalized usage per mouse state (CNT1/CNTt/CNT2)
  program_top_genes_k<K>.csv         top 30 genes per program (gene spectra score)
  starcat_spectra_k<K>_HUMAN.txt     starCAT reference spectra with genes renamed to human
                                     symbols (strict one-to-one orthologs only)
"""
import sys
from pathlib import Path

import pandas as pd
from cnmf import cNMF

BASE = Path(r"cnmf/full_genes")
NAME = "cnt_full_cnmf"
OUT = BASE / "results"
K = int(sys.argv[1])
DT = 0.1

c = cNMF(output_dir=str(OUT), name=NAME)
c.consensus(k=K, density_threshold=DT, show_clustering=True, close_clustergram_fig=True)
d = OUT / NAME
tag = f"k_{K}.dt_0_1"

usage = pd.read_csv(d / f"{NAME}.usages.{tag}.consensus.txt", sep="\t", index_col=0)
usage = usage.div(usage.sum(axis=1), axis=0)
usage.columns = [f"P{x}" for x in usage.columns]
states = pd.read_csv(BASE / "cnt_full_cell_states.csv", index_col="cell")
by_state = usage.loc[states.index].groupby(states["state"]).mean().loc[["CNT1", "CNTt", "CNT2"]]
by_state.to_csv(d / f"program_usage_by_state_k{K}.csv")
by_rep = usage.loc[states.index].groupby([states["Rep"], states["state"]]).mean()
by_rep.to_csv(d / f"program_usage_by_state_and_rep_k{K}.csv")
print("Mean normalized usage by state:\n", by_state.round(3))
print("\nBy replicate:\n", by_rep.round(3))

score = pd.read_csv(d / f"{NAME}.gene_spectra_score.{tag}.txt", sep="\t", index_col=0)
top = pd.DataFrame({f"P{p}": score.loc[p].sort_values(ascending=False).index[:30].tolist() for p in score.index})
top.to_csv(d / f"program_top_genes_k{K}.csv", index=False)
print("\nTop 15 genes per program:")
for col in top.columns:
    print(" ", col, ", ".join(top[col][:15]))

orth = pd.read_csv(Path(r"data/orthologs/mouse_human_one2one_ensembl_jun2026.csv"))
m2h = dict(zip(orth.mouse_symbol, orth.human_symbol))
sc_ref = pd.read_csv(d / f"{NAME}.starcat_spectra.{tag}.txt", sep="\t", index_col=0)
keep = [g for g in sc_ref.columns if g in m2h]
human_ref = sc_ref[keep].copy()
human_ref.columns = [m2h[g] for g in keep]
human_ref.index = [f"P{x}" for x in human_ref.index]
human_ref.to_csv(d / f"starcat_spectra_k{K}_HUMAN.txt", sep="\t")
print(f"\nstarCAT reference: {sc_ref.shape[1]} mouse genes -> {human_ref.shape[1]} with one-to-one human orthologs")
