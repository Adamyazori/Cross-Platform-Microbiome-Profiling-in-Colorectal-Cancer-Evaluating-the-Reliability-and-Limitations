for bam in *.sorted.bam
do
    sample=${bam%.sorted.bam}

    echo "Processing $sample"

    # Extract read pairs where both reads are unmapped
    samtools view -b -f 12 -F 256 "$bam" > "${sample}.nonhuman.bam"

    # Name sort
    samtools sort -n -o "${sample}.nonhuman.name_sorted.bam" \
        "${sample}.nonhuman.bam"

    # Convert to paired-end FASTQ
    samtools fastq \
        -1 "${sample}.nonhuman_R1.fastq.gz" \
        -2 "${sample}.nonhuman_R2.fastq.gz" \
        -0 /dev/null \
        -s /dev/null \
        -n \
        "${sample}.nonhuman.name_sorted.bam"

    echo "Finished $sample"

done
