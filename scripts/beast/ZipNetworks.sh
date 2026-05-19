#!/bin/bash
#SBATCH --job-name=ZipNetworks
#SBATCH --nodes=1
#SBATCH --account=def-mmosmond
#SBATCH --time=00:20:00
#SBATCH --mail-user=mete.yuksel@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=ZipNetworks.out

module load StdEnv/2023
module load r/4.3.1

Rscript ZipNetworks.R
