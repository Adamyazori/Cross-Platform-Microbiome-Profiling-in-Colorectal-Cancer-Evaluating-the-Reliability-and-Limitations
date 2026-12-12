cd bracken_out
# Extract header (taxonomy names)
cut -f1 *.domain | sort | uniq > taxa_domain_list.txt
# Create merged table
echo -e "Taxon\t$(ls *.domain | sed 's/.domain//g' | tr '\n' '\t')" > merged_domain_abundance.tsv
# Fill table
while read taxon; do
    echo -ne "$taxon\t" >> merged_domain_abundance.tsv
    for file in *.domain; do
        val=$(awk -v t="$taxon" '$1==t {print $1}' $file)
        echo -ne "${val:-0}\t" >> merged_domain_abundance.tsv
    done
    echo "" >> merged_domain_abundance.tsv
done < taxa_domain_list.txt
