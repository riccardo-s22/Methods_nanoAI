# 05 · Revision analyses

Scripts behind the supplemental figures added in revision. They are the as-run scripts with
only their paths made portable through [`rev_paths.py`](rev_paths.py): inputs are read from
`data/` or from the locations named by the environment variables below, and every table and
figure is written to `results/05_revision_analyses/`. No statistic, model, seed, permutation
count, filter or plot content was changed.

These scripts are not part of `reproduce.sh`. Only `R2.1_analysis.py` (Figure S16) runs from the
files shipped in `data/`; it was rerun for this repository and reproduces the per-well scores of
the as-run output (largest absolute difference 9e-14). The other scripts need inputs that are
not in `data/` and were not rerun here.

| Revised figure | Scripts, in run order | Inputs outside `data/` |
|---|---|---|
| Figure S1 | `R1.7_plot.py` (writes `R1.7_spectral_differences.csv`), then `R2.3_plot.py` | first blast experiment (`EXP1_DIR`, with `tbi/` and `tbi_24/`) |
| Figure S3F–H | `xexp_permtest.py` (writes `xexp_perm.json`, `xexp_perm_nulls.npz`), `xexp_replicate.py` (writes `xexp_results.json`), then `make_fig_R4.py`; loader `xexp_load.py`, style `rc_style.py` | `EXP1_DIR`; `EXP3_DIR` with the 3 h and 6 h reads |
| Figure S6F–H | `R2.16_figure.py` (C–E), `R2.27_figure.py` (F), `R2.26_figure.py` (G, H) | Geneformer project tree (`GF_WORK`): held-out predictions, labelled datasets, cell embeddings, sample metadata, evaluation log |
| Figure S8 | `r2_13_agematch.py`, `r2_13_stratum_permutation.py`, then `R2.13_figure.py` | `GF_WORK` (stage-01 AnnData, cell embeddings, state embeddings, sample metadata); `donor_table.tsv` in the output folder |
| Figure S9 | `r2_14_lodo.py`, `r2_14_drugs_tbi.py`, then `R2.14_figure.py`; helper `fast_ranksums.py` | `GF_WORK` (tokenized dataset, perturbation chunks and tables); `eligible_tokens.csv`, `background_symbols.txt` and `donor_table.tsv` in the output folder; internet (Enrichr) |
| Figure S10 | `r2_12_dge.py`, `r2_12_cmap.py`, `r2_12_compare.py`, `r2_12_sensitivity.py`, `r2_12_welch_permutation.py`, then `R2.12_figure.py` | `GF_WORK` (stage-01 AnnData); `r2_12_threshold_sweep.tsv` in the output folder; internet (Enrichr) |
| Figure S13 | `R2.22_figure.py` | `EXP3_DIR` with the 3 h and 6 h reads and `exp3_{3,6}H_chirality_peak_features.csv` |
| Figure S16 | `R2.1_analysis.py` | none |

Every script here computes a reported result or draws a panel; none is a verification-only or
document-editing script. `r2_12_welch_permutation.py` gives the 454-allocation comparison of the
Welch test and `r2_13_stratum_permutation.py` the exact permutation p value of the later-injury
group, both quoted in the STAR Methods. The `R2.*_figure.py` scripts draw the panels and assert
that their inputs agree with the saved tables before drawing.

The file names carry the reviewer-comment numbers the analyses were written for (R2.12 is
reviewer 2, comment 12).

## Paths

| Variable | Default | Meaning |
|---|---|---|
| `NANOAI_RESULTS` | `results/` | outputs go to `$NANOAI_RESULTS/05_revision_analyses/`; intermediates are read back from there |
| `EXP1_DIR` | `work/exp1` | first blast experiment (not shipped) |
| `EXP2_ROOT` | `data/01_swcnt_blast_classification/spectra` | folder holding `2h/` and `24h/` |
| `EXP3_DIR` | `data/04_drug_response_prediction/spectra` | drug experiment; `data/` holds the 3 h read only |
| `GF_WORK` | `work/Geneformer_TBI` | project tree of the fine-tuned Geneformer pipeline, as in section 02 |

`R2.13_figure.py`, `R2.16_figure.py`, `R2.26_figure.py` and `R2.27_figure.py` also accept the
Geneformer directory as their first argument, as in the as-run versions.

## What is not here

- `donor_table.tsv`, `r2_12_threshold_sweep.tsv`, `eligible_tokens.csv` and
  `background_symbols.txt` (the last is written by `r2_12_dge.py`) are intermediate tables. The
  scripts that wrote the first three are not in this folder; place the tables in
  `results/05_revision_analyses/` before running the scripts that read them.
- The published panels were laid out and restyled from the outputs of these scripts with
  separate assembly scripts (vector layout, Inkscape rendering), which are not included. Panel
  content comes from the scripts above; fonts, sizes and panel arrangement differ from their
  direct output.
- `r2_14_lodo.py` and `r2_14_drugs_tbi.py` import `perturb_safeguards` from
  `02_geneformer_in_silico_screen/03_in_silico_perturbation/ft_excitatory/`.
- `R2.27_figure.py` and `R2.26_figure.py` need PyArrow, `R2.27_figure.py` also PyMuPDF; the
  `r2_12_*` and `r2_13_*` scripts need anndata and gseapy. PyArrow, PyMuPDF and anndata are not in
  `envs/spectral.yml`.
