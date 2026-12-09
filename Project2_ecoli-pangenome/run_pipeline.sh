#!/usr/bin/env bash
# Reproduce the whole analysis on a fresh clone.
#   bash run_pipeline.sh            # 4 cores
#   bash run_pipeline.sh 8          # 8 cores
#   bash run_pipeline.sh 4 -n       # dry run (extra arguments go to snakemake)
# Needs conda or mamba (Miniforge: https://github.com/conda-forge/miniforge) and internet access.
set -euo pipefail
cd "$(dirname "$0")"
CORES="${1:-4}"; shift || true

command -v conda >/dev/null 2>&1 || { echo "conda/mamba not found. Install Miniforge first."; exit 1; }
source "$(conda info --base)/etc/profile.d/conda.sh"
SOLVER=conda; command -v mamba >/dev/null 2>&1 && SOLVER=mamba

# 1. environment that contains Snakemake (each tool gets its own env from workflow/envs/)
conda env list | grep -q "^ecoli-pangenome " || "$SOLVER" env create -f environment.yml -y
conda activate ecoli-pangenome

# 2. run the workflow: downloads the genomes listed in config/accessions.txt into data/genomes,
#    then ANI check, Prokka, Panaroo, IQ-TREE, MLST, abricate, phylogroups, figures, tables and PDFs
snakemake --use-conda --conda-frontend "$SOLVER" --cores "$CORES" "$@"
echo "Done. Tables: results/summary/  figures: figures/"
