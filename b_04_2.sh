#!/bin/bash
##SBATCH --error=slurm.err
##SBATCH --output=test.out
#SBATCH --mem-per-cpu=1G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=50
#SBATCH --array=1-10
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=pw134@duke.edu

module purge
module load JAGS/4.3.2-rhel9
module load R/4.3.1-rhel8

cd /hpc/home/pw134/ra_clad_sim/20260403

Rscript b_04_oc_check.R 2 $SLURM_ARRAY_TASK_ID 