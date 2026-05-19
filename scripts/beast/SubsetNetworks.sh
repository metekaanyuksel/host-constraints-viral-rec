#!/bin/bash
#SBATCH --job-name=SubsetNetworks
#SBATCH --nodes=1
#SBATCH --account=def-mmosmond
#SBATCH --time=01:00:00
#SBATCH --mail-user=mete.yuksel@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=SubsetNetworks.out

module load StdEnv/2023
module load r/4.3.1

Rscript SubsetNetworks.R