#!/bin/bash --login
#SBATCH -p serial     # (or --partition=serial, optional, the default partition is serial)
#SBATCH -n 1          # (or --ntasks=1) 
#SBATCH --mem=4G      # (optional, 4GB core by default)
#SBATCH -t 1-00:00:00 # (or --time=d-h:m:s) max 7 days
#SBATCH -a 0-23       # (or --array=0-11) Array job with 12 tasks (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11)

module purge
module load apps/gcc/R/4.5.0

SECONDS=0

# ── CONFIGURATIONS ─────────────────────────────
SCRIPTS=("elastic_net.R")
PARAMS=("0" "0.1" "0.2" "0.3" "0.4" "0.5")
N_INTS=("1" "2" "20" "199")

CONFIGS=()

for script in "${SCRIPTS[@]}"; do
  for param in "${PARAMS[@]}"; do
    for n_int in "${N_INTS[@]}"; do
      CONFIGS+=("$script $param $n_int")
    done
  done
done

# ── Pick config for this array task ───────────────────────
CONFIG="${CONFIGS[$SLURM_ARRAY_TASK_ID]}"

read -r SCRIPT PARAM N_INT <<< "$CONFIG"

echo "Array Task ID: ${SLURM_ARRAY_TASK_ID}"
echo "Script: ${SCRIPT}"
echo "Parameter: ${PARAM}"
echo "N_int_pairs: ${N_INT}"
echo "----------------------------------"

for s in $(seq 1 100); do
  Rscript code/${SCRIPT} ${s} ${PARAM} ${N_INT}
done


echo "----------------------------------"
echo "Elapsed: $((SECONDS / 3600))h $(((SECONDS % 3600) / 60))m"