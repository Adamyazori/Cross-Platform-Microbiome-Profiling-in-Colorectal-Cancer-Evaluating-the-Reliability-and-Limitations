#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --mem=300gb
#SBATCH --time=5-00:00:00     # 7 days, 0 hrs
#SBATCH --error=checkm.%J.errout15
#SBATCH --output=checkm.%J.stdout15
#SBATCH --mail-user=adamyazori@gmail.com
#SBATCH --mail-type=ALL
#SBATCH --job-name="HostReadMapping"



module purge
module load Miniforge3
conda activate bowtie2

echo 
#How many Threads to Use
Threads="4"

#Bowtie2 parameters
host_database="/mnt/scratch/adamssei/COLONIZATION_DYNAMICS/HSTGNMONE/GRCh38_index"
echo $host_database
bowtie2 --version


mkdir Reads_Clean

for file1 in /mnt/scratch/adamssei/COLONIZATION_DYNAMICS/PRJNA941834/WGS/TRIM/*R1*fq*gz ;
do 
	file2=${file1/R1/R2}
	N=$(basename $file1 R1.fq.gz)
	bowtie2 -x $host_database -1 $file1 -2 $file2 --un-conc ./Reads_Clean/$N-host-removed.fastq --threads $Threads > $N.txt ; done

