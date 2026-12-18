"""Path resolution for the revision analyses (section 05).

The scripts in this folder were run inside the authors' project tree, with the
absolute paths of that machine. Only those paths were replaced, by the names
below; no analysis line was changed.

    OUT       results/05_revision_analyses/   every table and figure written here,
                                              and every intermediate read back from here
    EXP1      $EXP1_DIR                       first blast experiment (tbi/, tbi_24/); not in data/
    EXP2      $EXP2_ROOT or data/01_swcnt_blast_classification/spectra   (2h/, 24h/)
    EXP3      $EXP3_DIR  or data/04_drug_response_prediction/spectra     (3 h read; the 6 h read is not in data/)
    GF_WORK   $GF_WORK   or work/Geneformer_TBI   project tree of the fine-tuned Geneformer pipeline
    DATA04    data/04_drug_response_prediction
    GF_DRUG   data/02_geneformer_in_silico_screen/drug_signature_enrichment
"""
import os, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "shared"))
from repo_paths import data_path, results_dir, repo_path, env_path

OUT = Path(results_dir("05_revision_analyses"))
EXP1 = Path(os.environ.get("EXP1_DIR") or repo_path("work", "exp1"))
EXP2 = Path(os.environ.get("EXP2_ROOT") or data_path("01_swcnt_blast_classification", "spectra"))
EXP3 = Path(env_path("EXP3_DIR", data_path("04_drug_response_prediction", "spectra")))
GF_WORK = Path(os.environ.get("GF_WORK") or repo_path("work", "Geneformer_TBI"))
DATA04 = Path(data_path("04_drug_response_prediction"))
GF_DRUG = Path(data_path("02_geneformer_in_silico_screen", "drug_signature_enrichment"))
FT_CODE = HERE.parent / "02_geneformer_in_silico_screen" / "03_in_silico_perturbation" / "ft_excitatory"
H5 = str(GF_WORK / "h5ad" / "celltype_subsets_paperQC_nGene1000" / "excitatory_neurons_raw_geneformer_ready.h5ad")
