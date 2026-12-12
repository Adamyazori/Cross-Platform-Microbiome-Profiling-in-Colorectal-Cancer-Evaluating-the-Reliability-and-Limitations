#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=500G
#SBATCH --time=6-00:00:00     # 7 days, 0 hrs
#SBATCH --error=checkm.%J.errout15
#SBATCH --output=checkm.%J.stdout15
#SBATCH --mail-user=adamyazori@gmail.com
#SBATCH --mail-type=ALL
#SBATCH --job-name="HostReadMapping"


module purge
module load Miniforge3
conda activate megahit

cd /mnt/scratch/adamssei/COLONIZATION_DYNAMICS/PRJNA941834/WGS/Reads_Clean/ # this should be the folder that has all your fastqs for a sample group


R1s=`ls ./*.R1.fastq.gz | python -c 'import sys; print(",".join([x.strip() for x in sys.stdin.readlines()]))'`
R2s=`ls ./*.R2.fastq.gz | python -c 'import sys; print(",".join([x.strip() for x in sys.stdin.readlines()]))'`



megahit -1 $R1s -2 $R2s --min-contig-len 1000 -m 0.85 --k-min 27 --k-max 127 --k-step 10 -o ASSEMBLY -t 64 --continue -o ASSEMBLY
