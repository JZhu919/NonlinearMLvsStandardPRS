#!/bin/bash --login
#SBATCH -p serial     # (or --partition=serial, optional, the default partition is serial)
#SBATCH -n 1          # (or --ntasks=1) 
#SBATCH --mem=4G      # (optional, 4GB core by default)
#SBATCH -t 1-00:00:00 # (or --time=d-h:m:s) max 7 days

module purge
module load apps/gcc/R/4.5.0 

Rscript code/combine_p3.R
# Rscript code/combine_p3_binary.R