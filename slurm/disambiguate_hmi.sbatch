#!/bin/bash
#SBATCH --partition=aiub
#SBATCH --job-name=dis_hmi
#SBATCH --array=0-30
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=logs/dis_hmi_%A_%a.out
# HMI-based azimuth disambiguation of all 6302 ME scans: one array task per
# line of tasks.txt (<= 20 scans; set --array to its line count). The submit
# folder holds tools/disambiguate_hmi.py, disambiguate_me.py,
# penumbra_sectors.py, auto_align.py (SST_HMI_alignment_tool), the
# prep_hmi.py output in hmi_prep/ and tasks.txt ("folder scan,scan,..." lines):
#   cd /unibe/scratch/zbindenj/dis_hmi && sbatch disambiguate_hmi.sbatch
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate milne
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "task $SLURM_ARRAY_TASK_ID on $(hostname) at $(date)"
python -u disambiguate_hmi.py --hmi-prep hmi_prep --out out --list tasks.txt --task "$SLURM_ARRAY_TASK_ID"
echo "done $(date)"
