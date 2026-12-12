#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=100gb
#SBATCH --time=1:00:00     # 7 days, 0 hrs
#SBATCH --error=raw.%J.errout15
#SBATCH --output=raw.%J.stdout15
#SBATCH --mail-user=adamyazori@gmail.com
#SBATCH --mail-type=ALL
#SBATCH --job-name="metawrap"


gzip SRR23959446_2.fastq 
