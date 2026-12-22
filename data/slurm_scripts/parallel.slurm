#!/bin/bash -l
#SBATCH -J JOBNAME
#SBATCH -o ./%x.%j.out
#SBATCH -e ./%x.%j.err
#SBATCH -D ./     
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --partition=usm-cluster
#SBATCH --mem=72GB
#SBATCH --time=04:00:00

ml purge
ml spack/2024.07
ml openmpi/5.0.0-gcc-13.2.0

export OMP_NUM_THREADS=1

EXEC=SERIAL_EXE_PATH

for parfile in parfiles/*_cone.par; do
    echo "$parfile"
done | sort -r | xargs -P 64 -I {} bash -c '
    "$2" "$1" > /dev/null 2>&1
    status=$?
    if [ $status -ne 0 ]; then
        echo "Failed: $1 (exit code $status)"
    else
        echo "Completed: $1"
        rm -rf "$1"
    fi
' _ {} "$EXEC"

rm -rf *.used
