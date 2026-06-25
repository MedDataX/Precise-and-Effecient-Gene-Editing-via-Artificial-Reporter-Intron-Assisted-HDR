import pandas as pd
from tqdm import tqdm
import os

def get_exon_data_table(gtf_file, output_file):
    gtf_data = pd.read_csv(gtf_file, sep='\t', comment='#', header=None)
    exon_data = gtf_data[gtf_data[2] == 'exon']
    exon_data = exon_data.reset_index(drop=True)
    exon_data.columns = ['chromosome', 'source', 'feature','start', 'end','score','strand', 'frame', 'attribute']
    exon_data.drop(['source', 'feature','score', 'frame', 'attribute'], axis=1, inplace=True)
    #   for debugging
    # exon_data = exon_data[exon_data['chromosome'] == 'chr8']    
    exon_data.to_csv(output_file, index=False)
    print(f'Exon data table created, contains {len(exon_data)} records')
    print('Exon data table saved to', output_file)
    
    
def get_junction_location_3ss(exon_info_table):
    junc_info_table = pd.DataFrame(columns=['chrom','start', 'end','strand'])
    
    for i,exon_info in tqdm(exon_info_table.iterrows(), total=len(exon_info_table)):
        start = int(exon_info['start'])
        end = int(exon_info['end'])
        ##判断链的方向
        if exon_info['strand'] == '+':
                ##从对应染色体上截取序列
                ##因为python为左开右闭，所以end不做处理
                junction_loc = start
                junc_start, junc_end = junction_loc-7, junction_loc+4

        elif exon_info['strand'] == '-':
                ##如果为反义链，需做反向互补操作
                ##从对应染色体上截取序列
                junction_loc = end
                junc_start, junc_end = junction_loc-5, junction_loc+6
        junc_info_table.loc[len(junc_info_table)] = [exon_info['chromosome'], junc_start, junc_end, exon_info['strand']]
        
    return junc_info_table

def get_junction_location_5ss(exon_info_table):
    junc_info_table = pd.DataFrame(columns=['chrom','start', 'end','strand'])
    
    for i,exon_info in tqdm(exon_info_table.iterrows(), total=len(exon_info_table)):
        start = int(exon_info['start'])
        end = int(exon_info['end'])
        ##判断链的方向
        if exon_info['strand'] == '+':
                ##从对应染色体上截取序列
                ##因为python为左开右闭，所以end不做处理
                junction_loc = end
                junc_start, junc_end = junction_loc-4, junction_loc+7

        elif exon_info['strand'] == '-':
                ##如果为反义链，需做反向互补操作
                ##从对应染色体上截取序列
                junction_loc = start
                junc_start, junc_end = junction_loc-8, junction_loc+3
        junc_info_table.loc[len(junc_info_table)] = [exon_info['chromosome'], junc_start, junc_end, exon_info['strand']]
        
    return junc_info_table

if __name__ == '__main__':  
    genome_file = '/mnt/e/Projects/GenomeIntronStats/Genome/GRCm39.genome.fa'
    gtf_file = '/mnt/e/Projects/GenomeIntronStats/Genome/gencode.vM38.annotation.gtf'
    output_dir = '/mnt/e/Projects/GenomeIntronStats/Genome'
    exon_info_file  = '/mnt/e/Projects/GenomeIntronStats/Genome/exon_data_M38.csv'
    
    get_exon_data_table(gtf_file, exon_info_file)
    exon_info = pd.read_csv(exon_info_file)
    print('Converting exon info to BED format...')
    junc_info = get_junction_location_3ss(exon_info)
    junc_info.to_csv(exon_info_file.replace('.csv', '_3ss_junction.bed'), sep='\t', header=False, index=False)
    
    junc_info = get_junction_location_5ss(exon_info)
    junc_info.to_csv(exon_info_file.replace('.csv', '_5ss_junction.bed'), sep='\t', header=False, index=False)