#!/bin/bash -l
#SBATCH -J JOBNAME
#SBATCH -o ./%x.%j.out
#SBATCH -e ./%x.%j.err
#SBATCH -D ./     
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --partition=usm-cluster
#SBATCH --mem=32GB
#SBATCH --time=02:00:00

module load python/3.12-2024.10
export OMP_NUM_THREADS=1

configs=(
    # "config/multicos/mc_bao.toml"
    "config/multicos/mc_0153.toml"
    "config/multicos/mc_0189.toml"
    "config/multicos/mc_0200.toml"
    "config/multicos/mc_0204.toml"
    "config/multicos/mc_0222.toml"
    "config/multicos/mc_0232.toml"
    "config/multicos/mc_0268.toml"
    "config/multicos/mc_0272a1.toml"
    "config/multicos/mc_0272a2.toml"
    "config/multicos/mc_0272w1.toml"
    "config/multicos/mc_0272w2.toml"
    "config/multicos/mc_0301.toml"
    "config/multicos/mc_0304.toml"
    "config/multicos/mc_0342.toml"
    "config/multicos/mc_0363.toml"
    "config/multicos/mc_0400.toml"
    "config/multicos/mc_0406.toml"
    "config/multicos/mc_0428.toml"
)

start_time=$(date +%s)
printf '%s\n' "${configs[@]}" | xargs -P 8 -I {} bash -c '
    config="$1"
    echo "Starting: $config"
    python main.py --config "$config" > /dev/null 2>&1
    status=$?
    if [ $status -ne 0 ]; then
        echo "$config Failed (exit code $status)"
    else
        echo "$config Completed"
    fi
' _ {}

echo "All LightCones have been produced successfully."

end_time=$(date +%s)
runtime=$((end_time - start_time))
hours=$((runtime / 3600))
minutes=$(( (runtime % 3600) / 60 ))
seconds=$((runtime % 60))
printf "Total runtime: %02d:%02d:%02d (HH:MM:SS)\n" "$hours" "$minutes" "$seconds"