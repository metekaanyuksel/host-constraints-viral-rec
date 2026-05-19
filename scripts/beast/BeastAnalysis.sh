#!/bin/bash
#SBATCH --job-name=BeastAnalysis
#SBATCH --nodes=1
#SBATCH --account=def-mmosmond
#SBATCH --time=00:40:00
#SBATCH --mail-user=mete.yuksel@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=BeastAnalysis.out

module load StdEnv/2023
module load r/4.3.1

Rscript BeastAnalysis.R
