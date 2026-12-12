#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=60gb
#SBATCH --time=10:00:00     # 7 days, 0 hrs
#SBATCH --error=raw.%J.errout15
#SBATCH --output=raw.%J.stdout15
#SBATCH --mail-user=adamyazori@gmail.com
#SBATCH --mail-type=ALL
#SBATCH --job-name="metawrap"


module purge
module load Miniforge3
conda activate kraken2_env

#mkdir -p bracken_out


for REPORT in reports/*_Clean.report
do
    SAMPLE=$(basename $REPORT _Clean.report)

    bracken \
      -d /mnt/scratch/adamssei/COLONIZATION_DYNAMICS/KRAKEN_DB \
      -i $REPORT \
      -o bracken_out/${SAMPLE}.domain \
      -r 150 \
      -l D
done
