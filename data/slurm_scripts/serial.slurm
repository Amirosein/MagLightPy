#!/bin/bash -l
#SBATCH -J JOBNAME
#SBATCH -o ./%x.%j.out
#SBATCH -e ./%x.%j.err
#SBATCH -D ./     
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --partition=usm-cluster
#SBATCH --mem=32GB
#SBATCH --time=48:00:00

ml purge
ml spack/2024.07
ml openmpi/5.0.0-gcc-13.2.0

export OMP_NUM_THREADS=1

