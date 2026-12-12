ls *.fastq.gz | sed -E 's/_[12]\.fastq\.gz$//' | sort | uniq > pair_end_sample_id  
