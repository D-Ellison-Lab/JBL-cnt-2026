# Distinct calcium, sodium, and water programs characterize mouse and human connecting tubule

Preprint: [bioRxiv, doi:10.64898/2026.11.13.766571](https://doi.org/10.64898/2026.11.13.766571)

## How to cite

Bahena-Lopez JP, Reyes JV, Su M, Su X-T, Curry JN, Thaitongsuk P, Bachmann S, Yang C-L, Nelson JW, Ellison DH.
Distinct calcium, sodium, and water programs characterize mouse and human connecting tubule.
*bioRxiv* 2026. doi:[10.64898/2026.11.13.766571](https://doi.org/10.64898/2026.11.13.766571)

```bibtex
@article{BahenaLopez2026CNT,
  title   = {Distinct calcium, sodium, and water programs characterize mouse and human connecting tubule},
  author  = {Bahena-Lopez, J. P. and Reyes, J. V. and Su, M. and Su, X.-T. and Curry, J. N. and
             Thaitongsuk, P. and Bachmann, S. and Yang, C.-L. and Nelson, J. W. and Ellison, D. H.},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.11.13.766571},
  url     = {https://www.biorxiv.org/content/10.64898/2026.11.13.766571v1},
  note    = {Preprint}
}
```

## What is in this repository

One folder per main figure (`fig1`–`fig6`) and, inside `supplemental/`, one per supplemental figure (`figS1`–`figS21`). Each folder holds
plain R scripts (and, where a step used Python, `.py` files) with the code that made that figure's panels. Each script starts with the list of packages
(`library()` calls), followed by one section per panel, labeled with the final panel letter.

These scripts are a record of how each figure was made. They are not tested to run top to bottom.
Sections marked "Prerequisite" create cell annotations that the panel code needs. When several figures
use the same annotation, its code appears in each of those scripts.

Figures made from microscope images or other platforms have a short README instead of code.

## Panels and scripts

| Figure | Panels | Script |
|---|---|---|
| 1 | Immunostaining | none (images) |
| 2 | A–H | `fig2/fig2.R` |
| 3 | A–D | `fig3/fig3.R` |
| 3 | E | `fig3/fig3E.R` |
| 4 | Immunofluorescence | none (images) |
| 5 | A–C (mouse Xenium) | `fig5/fig5_A-C_xenium.R` |
| 5 | D–I (human KPMP) | `fig5/fig5_D-I_human.R`, with `fig5/fig5_F-G_mixture_model.py` for the mixture models |
| 6 | Schematic | none (made in Powerpoint) |
| S1, S2 | Immunostaining | none (images) |
| S3–S9 | all | `supplemental/figS3/figS3.R` … `supplemental/figS9/figS9.R` |
| S10 | A–B | `supplemental/figS10/figS10.R` |
| S11 | A–F | `supplemental/figS11/figS11.R` |
| S12 (Xenium sample 1) | A–D | `supplemental/figS12/figS12.R` |
| S13 (Xenium sample 2) | A–E | `supplemental/figS13/figS13.R` |
| S14 | A–B | `supplemental/figS14/figS14.R` |
| S15 | A–B | `supplemental/figS15/figS15.R` |
| S16 | A–B | `supplemental/figS16/figS16.R` |
| S17 | A, C, D | `supplemental/figS17/figS17_A_C_D.R` |
| S17 | B | `supplemental/figS17/figS17.R` |
| S18 | A–I | `supplemental/figS18/figS18.R` |
| S19 | A–F | `supplemental/figS19/figS19.R` |
| S20 | A–B | `supplemental/figS20/figS20.R` |
| S21 | A–B | `supplemental/figS21/figS21.R`, after `01_intermediacy_gene_level.R` and `02_intermediacy_five_datasets.R` in the same folder |

`data_preparation/` holds code that makes the objects the figure scripts read. Files numbered `01_`, `02_`, …
are run in that order.

| Folder or file | What it makes | Used by |
|---|---|---|
| `snRNAseq_GEO_object.R` | cleaned CALB1-INTACT snRNA-seq object deposited in GEO | Figs. 2, 3, S3–S9 |
| `snRNAseq_prepare_from_GEO.R` | the GEO object with the column and cell names the other scripts use (run first) | Figs. 3E, 5D–I, S10, S11, S17–S21 |
| `xenium_sample1_distal_annotation.R`, `xenium_sample2_distal_annotation.R` | Xenium distal tubule subsets and annotations, saved as the annotation CSV files in `fig5/data/` | Fig. 5A–C, S12–S16 |
| `orthologs/` | mouse–human one-to-one ortholog table (Ensembl) | human analyses |
| `mouse_cnt_cnmf_full_genes/` | full-gene cNMF of the 6,892 VEH CNT nuclei (K = 5) | Figs. 3E, 5, S17, S18, S21 |
| `mouse_cnt_cnmf_xenium_genes/` | Xenium-gene cNMF (K = 6) and starCAT projection into both Xenium samples | S10, S11 |
| `human_kpmp/` | KPMP Atlas v2 extraction, re-analysis and the 12,559 confident human CNT nuclei | Figs. 5D–I, S17–S21 |
| `mouse_kpmp/` | KPMP mouse atlas extraction | S18G–I, S21 |
| `transfer_method/` | label transfer from the VEH CNT reference to the mouse and human atlases | Fig. 5, S17, S18, S21 |
| `human_cntt_discovery/` | two program scores and Gaussian mixture model; mouse positive control | S17, S21 |

## Data

Large data files (Seurat objects, count matrices, h5ad files) are not stored in this repository.

- CALB1-INTACT single-nucleus RNA-seq: GEO accession GSE358436
  (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358436).
- Mouse kidney Xenium: GEO accession GSE334656
  (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334656), reanalyzed (two male kidneys).
- Human kidney single-nucleus RNA-seq: KPMP Atlas v2, Kidney Precision Medicine Project
  (https://atlas.kpmp.org/).
- Mouse whole-kidney single-nucleus RNA-seq: KPMP mouse atlas.

## Contact

Questions about the code: open an issue in this repository.
