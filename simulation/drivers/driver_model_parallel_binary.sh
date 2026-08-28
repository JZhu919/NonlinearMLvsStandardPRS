#!/bin/bash --login
#SBATCH -p multicore    # (or --partition=) 
#SBATCH -c 36           # (or --cpus-per-task=) Number of cores to use for OpenMP (2--40)
#SBATCH --mem=4G        # optional, 4GB of memory per core by default
#SBATCH -t 7-00:00:00   # (or --time=d-h:m:s) max 7 days
#SBATCH -a 0-11       # (or --array=0-11) Array job with 12 tasks (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11)

module purge
module load apps/gcc/R/4.5.0

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK   # Tell OpenMP apps how many cores are available

SECONDS=0

# ── CONFIGURATIONS ────────────────────────────────────────
SCRIPT="xgboost_binary.R"

PARAMS=("0" "0.1" "0.2" "0.3" "0.4" "0.5") 
N_INTS=("20" "199")
PREVS=("0.1")

CONFIGS=()
for param in "${PARAMS[@]}"; do
  for n_int in "${N_INTS[@]}"; do
    for prev in "${PREVS[@]}"; do
      CONFIGS+=("$param $n_int $prev")
    done
  done
done

# ── Pick config for this array task ───────────────────────
CONFIG="${CONFIGS[$SLURM_ARRAY_TASK_ID]}"
read -r PARAM N_INT PREV <<< "$CONFIG"

echo "Array Task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Parameter (p_I): ${PARAM}"
echo "N_int_pairs: ${N_INT}"
echo "Prevalence: ${PREV}"
echo "----------------------------------"

for s in $(seq 1 100); do
  Rscript code/${SCRIPT} ${s} ${PARAM} ${N_INT} ${PREV}
done

echo "----------------------------------"
echo "Elapsed: $((SECONDS / 3600))h $(((SECONDS % 3600) / 60))m"