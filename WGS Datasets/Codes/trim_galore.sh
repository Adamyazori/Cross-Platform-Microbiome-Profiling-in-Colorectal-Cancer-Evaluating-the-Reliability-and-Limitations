#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=100gb
#SBATCH --time=7-00:00:00     # 7 days, 0 hrs
#SBATCH --error=CNLE.%j.err
#SBATCH --output=CNL.%j.std
#SBATCH --mail-user=adamssei@msu.edu
#SBATCH --mail-type=ALL
#SBATCH --job-name="SNAKE"

#module load fastqc/0.12
module purge
module load Miniforge3
conda activate trimGalore


#pair-end metageomic sequencing
for i in $(cat pair_end_sample_id); do
	trim_galore --gzip --paired ${i}_1.fastq.gz  ${i}_2.fastq.gz
done
