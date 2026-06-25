"""
1. merge the exon info file, junction file, and the sequence file
2. reverse-complement the sequence of the sequences if it is on the negative strand
"""
import pandas as pd
import numpy as np
from Bio import SeqIO
import os


if __name__ == '__main__':
    # read in exon info file
    exons_file = '/mnt/e/Projects/GenomeIntronStats/Genome/exon_data_M38.csv'
    junctions_file = '/mnt/e/Projects/GenomeIntronStats/Genome/exon_data_M38_3ss_junction.bed'
    seq_file = '/mnt/e/Projects/GenomeIntronStats/Genome/exons_introns_junction_M38_3ss_seq.fa'
    # merge exon info file and junction file
    exons_table = pd.read_csv(exons_file)
    junctions_table = pd.read_csv(junctions_file, sep='\t', header=None)
    junctions_table.columns = ['chromosome', 'junction_start', 'junction_end', 'strand']
    exons_table = pd.concat([exons_table, junctions_table.loc[:,['junction_start', 'junction_end']]], axis=1)
    # read in sequence file
    total_records_num = len(exons_table)
    for i,record in enumerate(SeqIO.parse(seq_file, 'fasta')):
        chrom_loc = record.id
        #
        strand = exons_table.loc[i, 'strand']
        junction_start = exons_table.loc[i, 'junction_start']
        junction_end = exons_table.loc[i, 'junction_end']
        chrom = exons_table.loc[i, 'chromosome']
        if strand == '-':
            seq = str(record.seq.reverse_complement())
        elif strand == '+':
            seq = str(record.seq)
        else:
            print('strand is not + or -')
            break
        if chrom_loc == chrom + ':' + str(junction_start+1) + '-' + str(junction_end):
            exons_table.loc[i, 'sequence'] = seq
            
        else:
            print('chromosome location does not match')
            exons_table.loc[i, 'sequence'] = ''
        print(f'processed {i+1}/{total_records_num} records')
    exons_table.to_csv('/mnt/e/Projects/GenomeIntronStats/Genome/exons_introns_junction_seq_full_info_3ss_M38.csv', index=False)
    

    
    