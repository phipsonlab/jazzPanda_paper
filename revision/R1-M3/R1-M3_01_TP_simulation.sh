#!/bin/bash
#SBATCH --partition=regular
#SBATCH --job-name=R1-M3_01_TP_simulation
#SBATCH --output=revision/R1-M3/R1-M3_01_%j.out
#SBATCH --error=revision/R1-M3/R1-M3_01_%j.err
#SBATCH --time=08:00:00
#SBATCH --mem=250G
#SBATCH --cpus-per-task=2

# Submit from the repo root:
#   sbatch revision/R1-M3/R1-M3_01_TP_simulation.sh
# Output: revision/R1-M3/results/cosmx_hlc_simulation_TP/

echo "------------------------------------------------------------------------"
echo "Job Started on $(date)"
echo "Node: $SLURM_NODELIST"
echo "Job ID: $SLURM_JOB_ID"
echo "------------------------------------------------------------------------"
module load R/4.5.1
module load gdal/3.9.0
module load gcc/14.2

export JAZZPANDA_DATA=/vast/projects/xenium_5k/data/jazzPanda_paper_dataset
# absolute path: the R script changes directory before it writes the plots
export TMPDIR=$(mktemp -d -p "$PWD")
/usr/bin/time -v Rscript revision/R1-M3/R1-M3_01_TP_simulation.R
rm -rf $TMPDIR

echo "------------------------------------------------------------------------"
echo "Job Completed on $(date)"
echo "------------------------------------------------------------------------"
