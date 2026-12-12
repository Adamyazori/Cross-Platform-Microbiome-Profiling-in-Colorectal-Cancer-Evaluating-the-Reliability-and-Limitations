#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=350G
#SBATCH --time=5:00:00     # 7 days, 0 hrs
#SBATCH --error=raw.%J.errout15
#SBATCH --output=raw.%J.stdout15
#SBATCH --mail-user=adamyazori@gmail.com
#SBATCH --mail-type=ALL
#SBATCH --job-name="metawrap"


module purge
module load Miniforge3
conda activate kraken2
cd /mnt/scratch/adamssei/COLONIZATION_DYNAMICS/PRJNA941834/WGS/Reads_Clean/UN5/
mkdir -p kraken_out reports

for R1 in *_Clean.R1.fastq.gz
do
    SAMPLE=$(basename $R1 _Clean.R1.fastq.gz)
    R2=${SAMPLE}_Clean.R2.fastq.gz
    kraken2 \
      --db /mnt/scratch/adamssei/COLONIZATION_DYNAMICS/KRAKEN_DB \
      --threads 16 \
      --paired $R1 $R2 \
      --gzip-compressed \
      --report reports/${SAMPLE}.report \
      --output kraken_out/${SAMPLE}.out \
      --use-names \
      --confidence 0.1
done
