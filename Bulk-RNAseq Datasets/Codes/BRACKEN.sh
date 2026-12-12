#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=10
#SBATCH --mem=300G
#SBATCH --time=3:00:00     # 7 days, 0 hrs
#SBATCH --error=raw.%J.errout15
#SBATCH --output=raw.%J.stdout15
#SBATCH --mail-user=adamyazori@gmail.com
#SBATCH --mail-type=ALL
#SBATCH --job-name="metawrap"


module purge
module load Miniforge3
conda activate kraken2_env

#mkdir -p bracken_out


for REPORT in /mnt/scratch/adamssei/COLONIZATION_DYNAMICS/PRJEB6070/WGS/reports/*.report
do
    SAMPLE=$(basename $REPORT .report)

    bracken \
      -d /mnt/scratch/adamssei/COLONIZATION_DYNAMICS/KRAKEN_DB \
      -i $REPORT \
      -o bracken_out/${SAMPLE}.species \
      -r 150 \
      -l S
done
