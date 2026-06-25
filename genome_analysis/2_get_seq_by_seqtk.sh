GENOME=/mnt/e/Projects/GenomeIntronStats/Genome/GRCm39.genome.fa
BEDFILE1=/mnt/e/Projects/GenomeIntronStats/Genome//exon_data_M38_3ss_junction.bed
BEDFILE2=/mnt/e/Projects/GenomeIntronStats/Genome/exon_data_M38_5ss_junction.bed
OUTPUT1=/mnt/e/Projects/GenomeIntronStats/Genome/exons_introns_junction_M38_3ss_seq.fa
OUTPUT2=/mnt/e/Projects/GenomeIntronStats/Genome/exons_introns_junction_M38_5ss_seq.fa
echo "Getting sequences for 3'ss junctions"
seqtk subseq $GENOME $BEDFILE1 > $OUTPUT1
echo "Getting sequences for 5'ss junctions"
seqtk subseq $GENOME $BEDFILE2 > $OUTPUT2