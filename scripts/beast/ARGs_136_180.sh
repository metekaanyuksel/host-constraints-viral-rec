#!/bin/bash
#SBATCH --job-name=ARGinference_136_180
#SBATCH --nodes=1
#SBATCH --account=def-mmosmond
#SBATCH --time=23:59:00
#SBATCH --mail-user=mete.yuksel@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=ARGinference_136_180.out

module load StdEnv/2023
module load beast/2.7.7
unset JAVA_TOOL_OPTIONS
module load r/4.3.1

Rscript ARGs.R 136 180