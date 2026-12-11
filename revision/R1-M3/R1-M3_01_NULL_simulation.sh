#!/bin/bash
#SBATCH --partition=regular
#SBATCH --job-name=R1-M3_01_NULL_simulation
#SBATCH --output=revision/R1-M3/R1-M3_02_%A_%a.out
#SBATCH --error=revision/R1-M3/R1-M3_02_%A_%a.err
#SBATCH --array=1-10
#SBATCH --time=24:00:00
#SBATCH --mem=250G
#SBATCH --cpus-per-task=6


echo "------------------------------------------------------------------------"
echo "Job Started on $(date)"
echo "Node: $SLURM_NODELIST"
echo "Job ID: $SLURM_JOB_ID"
echo "------------------------------------------------------------------------"
module load R/4.5.1
module load gdal/3.9.0
module load gcc/14.2

export JAZZPANDA_DATA=/vast/projects/xenium_5k/data/jazzPanda_paper_dataset
export TMPDIR=$(mktemp -d -p "$PWD")
/usr/bin/time -v Rscript revision/R1-M3/R1-M3_02_NULL_simulation.R $SLURM_ARRAY_TASK_ID
rm -rf $TMPDIR

echo "------------------------------------------------------------------------"
echo "Job Completed on $(date)"
echo "------------------------------------------------------------------------"
