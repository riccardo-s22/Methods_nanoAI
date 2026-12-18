# Coupling foundation AI with nanosensor profiling of organoid culture media for neuroprotective drug discovery

Analysis code for Sirtori, Monroy Lopez, Roxbury and Fallini.

Ryan Institute for Neuroscience and College of Engineering, University of Rhode Island.
Correspondence: riccardo-s@uri.edu

The pipeline links a Geneformer in-silico perturbation screen of a public human
TBI single-nucleus RNA-seq cohort to (GT)15-ssDNA SWCNT nanosensor readouts of
blast-injured human cortical organoids. This repository holds the scripts that
produced the figures and reported statistics, **organized by Results section**.

---

## Reproducing the paper

Everything that can be rerun from this repository on an ordinary CPU machine runs with one
command, from any working directory, without editing a path:

```bash
git clone https://github.com/riccardo-s22/Methods_nanoAI.git
cd Methods_nanoAI
mamba env create -f envs/spectral.yml      # or: conda env create -f envs/spectral.yml
conda activate nanoai-spectral             # pip users: pip install -r envs/requirements-spectral.txt
bash reproduce.sh --list                   # every step and whether it can run here; runs nothing
bash reproduce.sh                          # all four sections, then a comparison with data/
```

`bash reproduce.sh 01 04` runs a subset, `--skip-slow` leaves out the permutation-heavy steps,
`--offline` leaves out the steps that query web services. Each section also has its own runner,
`bash <section>/run_section.sh`. Inputs are read from `data/` (never written to); outputs go to
`results/<section>/` and logs to `results/<section>/logs/`, both git-ignored.

Measured with `bash reproduce.sh` from a clean tree on an 8-core workstation (WSL2, 10 GB RAM):

| Section | Wall time | Steps passed / failed / skipped | Needs |
|---|---|---|---|
| 01 SWCNT blast classification | 1 h 04 min | 33 / 0 / 4 | nothing beyond `data/` |
| 02 Geneformer in-silico screen (CPU half) | 3 min | 16 / 0 / 13 | internet (Enrichr, STRING) |
| 03 Protein corona proteomics | 2.5 min | 2 / 0 / 0 | internet (UniProt, g:Profiler, Enrichr) |
| 04 Drug response prediction | 39 min | 17 / 0 / 7 | nothing beyond `data/` |
| all, `bash reproduce.sh` | 1 h 48 min | 68 / 0 / 24 | |
| all, `bash reproduce.sh --skip-slow` | 15 min | 52 / 0 / 40 | |


### Running with a coding agent

[`AGENTS.md`](AGENTS.md) is the operating manual for a coding agent (Codex and others read it
automatically; [`CLAUDE.md`](CLAUDE.md) imports it for Claude Code): setup, the one-command
rerun, a figure-to-command table, what must not be attempted locally, the known caveats, and the
rules (never edit analysis logic, never write under `data/`, report mismatches). Asking an agent
to "rerun the paper" or "regenerate Supp. Fig. 6" from the repository root is enough.

---

## Layout

| Directory | Results section | Figures |
|---|---|---|
| [`01_swcnt_blast_classification/`](01_swcnt_blast_classification) | SWCNT nano-sensor classifies blast TBI cortical organoid model | Fig. 1; Supp. Figs. 1–4 |
| [`02_geneformer_in_silico_screen/`](02_geneformer_in_silico_screen) | TBI-induced dysregulation of the mechanical pathway … by a foundational transformer model | Fig. 2; Supp. Figs. 5–6 |
| [`03_protein_corona_proteomics/`](03_protein_corona_proteomics) | SWCNT nano-sensor's corona carries brain-specific markers and shows condition-specific differences | Fig. 3 |
| [`04_drug_response_prediction/`](04_drug_response_prediction) | SWCNT nanosensor enables early prediction of drugs' neuroprotective effect | Fig. 4; Supp. Figs. 7–10 |
| [`05_revision_analyses/`](05_revision_analyses) | analyses added in revision (reviewer-requested checks) | Figures S1, S3F–H, S6F–H, S8, S9, S10, S13, S16 |
| [`shared/`](shared) | — | path resolution for every script (`repo_paths.py`, `env.sh`); SVG regeneration harness used by sections 1 and 4 |
| [`data/`](data) | all four | source spectra, proteomics report, Geneformer result tables (read-only) |
| [`envs/`](envs) | — | environment files: `spectral.yml`, `requirements-spectral.txt`, `geneformer.yml`, `refit.yml` |
| [`docs/`](docs) | — | [`EXPECTED_RESULTS.md`](docs/EXPECTED_RESULTS.md): paper value, rerun value and where to read it |
| [`repro/`](repro) | — | `check_results.py` (regenerated tables against `data/`), `steps.tsv` (the list behind `reproduce.sh --list`) |
| `reproduce.sh` | all four | runs every section runner, then `repro/check_results.py` |

Figure numbers in this repository follow its directory order. In the manuscript the protein
corona figure is Figure 2 and the Geneformer figure is Figure 3, so "Fig. 2" below is manuscript
Figure 3 and "Fig. 3" is manuscript Figure 2.

Each section directory has its own README mapping every script to the panel or
statistic it produces, in run order, and a `run_section.sh` that runs them.

Within a section:

- top level — the analysis pipeline, in run order
- `figures/` — scripts whose output is a published panel
- `supporting_checks/` — robustness checks behind a methodological choice stated
  in the paper; not themselves figures
- `sensitivity_true_log_ratios/` — see *Chirality feature definition* below

## Figure index

The first column uses the numbering of the revised manuscript; the second gives the number in
the original submission. Directory, script and output names, and the other documents in this
repository, keep the original-submission numbers (the "Figures" column of the layout table
above included), so `supp_fig2_auc/` belongs to revised Figure S3A–E.

| Panel | Original submission | Script | Output of a rerun |
|---|---|---|---|
| Figure 1A | new in revision | no script — workflow schematic | — |
| Figure 1B, 1C | Fig. 1a, 1b | `01_swcnt_blast_classification/exp2_analysis2.py` | `results/01_swcnt_blast_classification/exp2_24h_sham_tbi.png`; SVG panels in `results/01_swcnt_blast_classification/svg/exp2_24h/` |
| Figure 1D | Fig. 1c | `01_swcnt_blast_classification/exp2_mixes.py`, `exp2_mix_intermediate.py` | `results/01_swcnt_blast_classification/exp2_24h_dose_drivers.png`, `exp2_24h_mix_intermediate.png`; SVG panels in `svg/exp2_24h/` |
| Figure 1E | Fig. 1d | `01_swcnt_blast_classification/exp2_classifier_compare.py` | `results/01_swcnt_blast_classification/exp2_24h_classifier_dose_compare.png`; SVG panels in `svg/exp2_24h/` |
| Figure 2A–C | Fig. 3 | `03_protein_corona_proteomics/ms_analysis.py` | `results/03_protein_corona_proteomics/figures/`, `TBI_blast_proteomics_results.xlsx`, `summary.json` |
| Figure 3A | Fig. 2a | `02_geneformer_in_silico_screen/figures/mt_cls_umap_RECONSTRUCTED.py` (see note below) | not regenerated: MT checkpoint not available |
| Figure 3B | Fig. 2b | `02_geneformer_in_silico_screen/figures/make_fig2_panelB.py` | `results/02_geneformer_in_silico_screen/figures/Figure2b_crossmodel_consensus.{svg,png}` |
| Figure 4A | Fig. 4a | no script — experimental timeline | — |
| Figure 4B | Fig. 4b | `04_drug_response_prediction/exp3_drug_axis.py` | `results/04_drug_response_prediction/exp3_3H_drug_axis.png`; `svg/exp3_3H_drug_axis__panel_a.svg` |
| Figure 4C | Fig. 4c | no script — representative western blots | — |
| Figure 4D–F | Fig. 4d–f | no script — GraphPad bar charts of day-7 densitometry | — |
| Figure 4G | Fig. 4g | `04_drug_response_prediction/exp3_3H_organoid_score.py` (scores; scatter assembled outside the script) | `results/04_drug_response_prediction/exp3_3H_organoid_scores.csv` |
| Figure S1 | new in revision | `05_revision_analyses/R1.7_plot.py`, then `R2.3_plot.py` | `results/05_revision_analyses/`; needs `EXP1_DIR` (first blast experiment, not in `data/`) |
| Figure S2 | Supp. Fig. 1 | `01_swcnt_blast_classification/exp2_analysis2.py` (`EXP2_TAG=2h`) | `results/01_swcnt_blast_classification/exp2_2h_sham_tbi.png` (a, b), `exp2_2h_mix_intermediate.png` (c), `exp2_2h_decision_dose_response.png` (d); SVG panels in `svg/exp2_2h/` |
| Figure S3A–E | Supp. Fig. 2 | `01_swcnt_blast_classification/figures/make_supp_auc_compute.py` → `make_supp_auc_figure.py` | `results/01_swcnt_blast_classification/supp_fig2_auc/supp_auc_results.json`, `supp_auc_blast_vs_sham.{svg,pdf,png}` |
| Figure S3F–H | new in revision | `05_revision_analyses/xexp_permtest.py`, `xexp_replicate.py`, then `make_fig_R4.py` | `results/05_revision_analyses/`; needs `EXP1_DIR` and the 6 h read (`EXP3_DIR`) |
| Figure S4 | Supp. Fig. 3 | `01_swcnt_blast_classification/figures/exp2_chirality_classify.py` | `results/01_swcnt_blast_classification/supp_fig3_chirality/` — only with `EXP2_PEAKFEATS_DIR` (input not in `data/`) |
| Figure S5 | Supp. Fig. 4 | `01_swcnt_blast_classification/figures/make_suppfig4_dilution_readouts.py`, `make_suppfig4_gaussian_readouts.py` | `results/01_swcnt_blast_classification/supp_fig4_dilution/suppfig4_dilution_readouts.{svg,png,tif}`; the Gaussian version only with `EXP2_PEAKFEATS_DIR` |
| Figure S6A | Supp. Fig. 5a | `02_geneformer_in_silico_screen/figures/umap_all_celltypes_expression.py` (gene-expression UMAP) | `results/02_geneformer_in_silico_screen/umap/` — only with `--with-project-tree` |
| Figure S6B | Supp. Fig. 5b | `02_geneformer_in_silico_screen/figures/umap_excit_ft.py` (FT CLS embeddings) | `results/02_geneformer_in_silico_screen/umap/` — only with `--with-project-tree` |
| Figure S6C–E | Supp. Fig. 5, metric panels | `02_geneformer_in_silico_screen/figures/make_suppfig5_model_metrics.py` | `results/02_geneformer_in_silico_screen/figures/suppfig5_metrics__*.{svg,png}` |
| Figure S6F–H | new in revision | `05_revision_analyses/R2.16_figure.py`, `R2.27_figure.py` (F), `R2.26_figure.py` (G, H) | `results/05_revision_analyses/`; needs the Geneformer project tree (`GF_WORK`) |
| Figure S7 | Supp. Fig. 6 | `02_geneformer_in_silico_screen/04_pathway_enrichment/excit_pathway_heatmap_FT.py`, `excit_pathway_heatmap_MT.py` | `results/02_geneformer_in_silico_screen/pathway_heatmap/excit_pathway_enrichment_heatmap_{FT,MT}.png` and the two source matrices |
| Figure S8 | new in revision | `05_revision_analyses/r2_13_agematch.py`, `r2_13_stratum_permutation.py`, then `R2.13_figure.py` | `results/05_revision_analyses/`; needs `GF_WORK` |
| Figure S9 | new in revision | `05_revision_analyses/r2_14_lodo.py`, `r2_14_drugs_tbi.py`, then `R2.14_figure.py` | `results/05_revision_analyses/`; needs `GF_WORK` |
| Figure S10 | new in revision | `05_revision_analyses/r2_12_dge.py`, `r2_12_cmap.py`, `r2_12_compare.py`, `r2_12_sensitivity.py`, then `R2.12_figure.py` | `results/05_revision_analyses/`; needs `GF_WORK` and internet (Enrichr) |
| Figure S11 | Supp. Fig. 7 | `04_drug_response_prediction/exp3_perm_power.py` | `results/04_drug_response_prediction/exp3_3H_perm_power.png`; `svg/exp3_3H_perm_power__panel_{a,b}.svg` |
| Figure S12 | Supp. Fig. 8 | `04_drug_response_prediction/exp3_drug_axis.py` | `results/04_drug_response_prediction/exp3_3H_drug_axis.png`; `svg/exp3_3H_drug_axis__panel_{a,b}.svg` |
| Figure S13 | new in revision | `05_revision_analyses/R2.22_figure.py` | `results/05_revision_analyses/`; needs the 6 h read (`EXP3_DIR`) |
| Figure S14 | Supp. Fig. 9 | no script — GraphPad bar charts from western-blot densitometry | — |
| Figure S15A | Supp. Fig. 10a | no script — GraphPad | — |
| Figure S15B, S15C | Supp. Fig. 10b–c | `04_drug_response_prediction/figures/plot_wb_swcnt_corr.py` | `results/04_drug_response_prediction/figures/wb_swcnt_corr/` — only with `EXP3_WB_XLSX` (workbook not in `data/`) |
| Figure S16 | new in revision | `05_revision_analyses/R2.1_analysis.py` | `results/05_revision_analyses/`; runs from `data/` |

The exact command for each panel is in [`AGENTS.md`](AGENTS.md).

Western blots and their bar charts were quantified in ImageJ and plotted in
GraphPad Prism; no code is involved and none is included.

---

## Chirality feature definition

The published chirality analyses compute pairwise features as
`log10((H_i + 1e-6) / (H_j + 1e-6))`. Fitted peak intensities `H` are of order
1e-14 to 1e-12, so that floor dominates the ratio and turns the features into
scaled height *differences* rather than log ratios.

`sensitivity_true_log_ratios/` re-runs the affected analyses with the true ratio
`log10(H_i / H_j)` and no floor. All `H` are strictly positive in every cache, so
no floor is needed. Nothing else changes — same caches, labels, seeds and
pipelines. `04_drug_response_prediction/sensitivity_true_log_ratios/README_truelog.md`
tabulates old against new for every affected statistic. The blast-classification
result is unchanged (LOO AUC 1.00 at both time points); the drug-experiment
chirality AUC moves from 0.938 to 0.887, and the day-7 NfL correlation loses
nominal significance.

The main text reports the floored values. The sensitivity re-run is included so
the dependency is inspectable.

---

## Data

Source data is in [`data/`](data), in subdirectories matching the four Results
sections — see [`data/README.md`](data/README.md) for formats, plate layouts and
column schemas.

| Directory | Contents |
|---|---|
| `data/01_swcnt_blast_classification/` | NIR excitation–emission spectra (2 h and 24 h reads), chirality peak features and permutation nulls |
| `data/02_geneformer_in_silico_screen/` | FT in-silico perturbation statistics (4 arms), pathway-enrichment matrices (FT and MT), drug-signature enrichment and cross-model consensus tables |
| `data/03_protein_corona_proteomics/` | Spectronaut 17 directDIA protein-group report |
| `data/04_drug_response_prediction/` | NIR spectra of the drug experiment (3 h read), chirality peak feature tables, per-well disease-axis scores |

Not in the repository, and why:

- **DIA raw files** — 18 files, 3.4 GB, each 167–212 MB, so each exceeds GitHub's
  100 MB per-file limit. Mass-spectrometry raw data belongs in a ProteomeXchange
  repository (PRIDE) and should be deposited there for the paper. `data/` holds
  the processed Spectronaut report.
- **snRNA-seq data** — public, at NCBI GEO
  [GSE209552](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE209552)
  (Garza et al. 2023). `02_geneformer_in_silico_screen/01_dataset_preparation/fetch_geo_GSE209552.sh`
  downloads it and the other scripts in that directory process it.
- **Geneformer-V2-104M** — [ctheodoris/Geneformer](https://huggingface.co/ctheodoris/Geneformer).
- **MT in-silico perturbation tables and the MT checkpoint** — not available.
  The MT model's derived pathway and drug tables are included.
- **Western blots and densitometry** — ImageJ and GraphPad Prism; available from
  the corresponding author.

Every script resolves its inputs and outputs relative to the repository, through
[`shared/repo_paths.py`](shared/repo_paths.py) (and `gf_paths.py` in section 02): inputs default
to `data/`, outputs to `results/`, and `NANOAI_DATA` / `NANOAI_RESULTS` override both. The
analysis code is otherwise unchanged: no statistic, model, seed, permutation count, filter or
plot content was touched when the paths were made portable. The as-run version, with the
absolute paths of the machines the analyses were run on (a Windows workstation for the spectral
and proteomic analyses, the URI Unity cluster for the Geneformer work), is commit `2f6dd48`.

## Software

The analyses were run with more than one software stack. The table lists each
version combination, what it runs, and whether it was rerun for this repository.

| Combination | Versions | Runs | Status |
|---|---|---|---|
| **A. Spectral** ([`envs/spectral.yml`](envs/spectral.yml)) | Python 3.13.13, NumPy 2.5.1, SciPy 1.18.0, scikit-learn 1.9.0, pandas 3.0.3, matplotlib 3.11.0, joblib 1.5.3, statsmodels 0.15.0, gseapy 1.3.1 | sections 01, 03 and 04 from the cached peak features, and the CPU half of section 02: everything `bash reproduce.sh` runs | rerun in full; reproduces the values in [`docs/EXPECTED_RESULTS.md`](docs/EXPECTED_RESULTS.md) |
| **B. Peak fitting** ([`envs/refit.yml`](envs/refit.yml)) | Python 3.10.20, NumPy 2.2.6, SciPy 1.15.3, scikit-learn 1.7.2, pandas 2.3.3, matplotlib 3.10.9 | the split-Gaussian fits behind the cached chirality features (`exp3_build_cache.py`, `exp3_peakfit.py`, `exp3_peakfit_ratios.py`) | rerun; regenerates the shipped drug-experiment cache bit for bit and prints the published AUCs (0.613 / 0.938 / 0.920). The rest of the pipeline was not rerun under this stack |
| **C. Geneformer, as published** ([`envs/geneformer.yml`](envs/geneformer.yml)) | Python 3.10.18, PyTorch 2.7.1 (CUDA 11.8), transformers 4.46.3, datasets 4.8.5, accelerate 1.13.0, Geneformer V2, scanpy 1.11.5, anndata 0.11.4, NumPy 1.26.4, SciPy 1.15.2, scikit-learn 1.7.1, pandas 2.3.1, umap-learn 0.5.9.post2, gseapy 1.2.1 | dataset preparation, fine-tuning, in-silico perturbation and perturbation statistics of section 02 (GPU, Slurm array jobs, bf16) | the cluster environment of the published results; transcribed, not rerun here |
| **D. Geneformer, CPU steps as rerun** | Python 3.10.20, NumPy 2.2.6, SciPy 1.15.3, scikit-learn 1.7.2, pandas 2.3.3, transformers 4.57.6, datasets 4.8.5, umap-learn 0.5.12 | the CPU-side steps of section 02 that need the project tree: h5ad build, QC sweep, perturbation statistics and candidate filter, detection table, confounder check, UMAP and cosine-shift figures | rerun; reproduces the original outputs, except the UMAP coordinates of Supp. Fig. 5b (see below) and the order of a few rows with exactly tied values |

Environment files, with exact versions, are in [`envs/`](envs):

| File | For | Status |
|---|---|---|
| [`envs/spectral.yml`](envs/spectral.yml), [`envs/requirements-spectral.txt`](envs/requirements-spectral.txt) | everything `bash reproduce.sh` runs: sections 01, 03, 04 and the CPU half of 02 | versions of the interpreter that reproduced the results; both files were tested: the environment was created from the yml with mamba, the requirements were installed with pip into a venv, and `bash reproduce.sh --skip-slow` passed with each |
| [`envs/geneformer.yml`](envs/geneformer.yml) | the Geneformer pipeline of section 02 (GPU stages, dataset preparation) | transcribed from the paper's key resources table and the `00_environment` scripts; not created or run. Its header says which versions were exercised |
| [`envs/refit.yml`](envs/refit.yml) | optional: refitting the chirality peaks from raw spectra (three scripts of section 04) | versions of the environment that regenerated the shipped peak-feature cache bit for bit |

Section 03 additionally imports requests, statsmodels, adjustText, openpyxl and gseapy; section 01
imports joblib and Pillow. All are in the spectral environment.

