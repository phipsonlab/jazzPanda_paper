#!/bin/bash
#SBATCH --partition=regular
#SBATCH --job-name=R1-M1_03_build_background_vectors
#SBATCH --output=revision/R1-M1/R1-M1_03_%j.out
#SBATCH --error=revision/R1-M1/R1-M1_03_%j.err
#SBATCH --time=06:00:00
#SBATCH --mem=200G
#SBATCH --cpus-per-task=2

# Submit from the repo root:
#   sbatch revision/R1-M1/R1-M1_03_build_background_vectors.sh

echo "------------------------------------------------------------------------"
echo "Job Started on $(date)"
echo "Node: $SLURM_NODELIST"
echo "Job ID: $SLURM_JOB_ID"
echo "------------------------------------------------------------------------"
module load R/4.5.1
module load gdal/3.9.0
module load gcc/14.2

export JAZZPANDA_DATA=/vast/projects/xenium_5k/data/jazzPanda_paper_dataset
export TMPDIR=$(mktemp -d -p .)
/usr/bin/time -v Rscript revision/R1-M1/R1-M1_03_build_background_vectors.R
rm -rf $TMPDIR

echo "------------------------------------------------------------------------"
echo "Job Completed on $(date)"
echo "------------------------------------------------------------------------"
