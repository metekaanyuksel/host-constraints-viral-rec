#!/bin/bash
#SBATCH --job-name=ARGinference_271_315
#SBATCH --nodes=1
#SBATCH --account=def-mmosmond
#SBATCH --time=23:59:00
#SBATCH --mail-user=mete.yuksel@mail.utoronto.ca
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --output=ARGinference_271_315.out

module load StdEnv/2023
module load beast/2.7.7
unset JAVA_TOOL_OPTIONS
module load r/4.3.1

Rscript ARGs.R 271 315