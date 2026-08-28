#!/bin/bash --login
#SBATCH -p serial
#SBATCH -n 1
#SBATCH --mem=4G
#SBATCH -t 1-00:00:00

module purge
module load apps/gcc/R/4.5.0

n_list=(10000 100000)
n_int_list=(2 20 199)
prev_list=(0.1)

for n in "${n_list[@]}"; do
  for n_int in "${n_int_list[@]}"; do
    Rscript code/plot_p3.R "$n" "$n_int" 
  done
done

# for n in "${n_list[@]}"; do
#   for n_int in "${n_int_list[@]}"; do
#     for prev in "${prev_list[@]}"; do
#       Rscript code/plot_p3_binary.R "$n" "$n_int" "$prev"
#     done
#   done
# done