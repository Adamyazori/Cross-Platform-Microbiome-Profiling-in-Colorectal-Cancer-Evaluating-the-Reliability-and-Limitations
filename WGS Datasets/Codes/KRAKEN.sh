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
conda activate kraken2

cd KRAKEN_DB

kraken2-build --standard --threads 16 --db kraken2_db
