import numpy as np
import pandas as pd
from tqdm import tqdm 


def calculate_base_frequency(sequences_table):
    """计算剪接位点附近碱基频率"""
    sequences = sequences_table['sequence'].tolist()
    
    # 初始化位置频率矩阵
    freq_matrix = np.zeros((4, 11))  # 4种碱基，20个位置
    
    base_to_idx = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    
    for seq in tqdm(sequences, '计算碱基频率'):
        if str(seq) != 'nan':
            for pos, base in enumerate(seq):
                if base in base_to_idx:
                    freq_matrix[base_to_idx[base], pos] += 1
    
    # 转换为频率
    freq_matrix = freq_matrix / len(sequences)
    
    return freq_matrix

def calculate_base_frequency_split(sequences_table):
    """计算剪接位点附近碱基频率"""

    
    # 初始化位置频率矩阵
    freq_matrix1 = np.zeros((4, 11))  # 4种碱基，20个位置
    freq_matrix2 = np.zeros((4, 11))  # 4种碱基，20个位置
    plus_num, minus_num = 0, 0
    base_to_idx = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    
    for i,record in tqdm(sequences_table.iterrows(), '计算碱基频率', len(sequences_table)):
        seq = record['sequence']        
        strand = record['strand']    
        if strand == '+':
            plus_num += 1
            for pos, base in enumerate(seq):
                    if base in base_to_idx:
                        freq_matrix1[base_to_idx[base], pos] += 1
        else:
            minus_num += 1
            for pos, base in enumerate(seq):
                if base in base_to_idx:
                    freq_matrix2[base_to_idx[base], pos] += 1
    
    # 转换为频率
    freq_matrix1 = freq_matrix1 / plus_num
    freq_matrix2 = freq_matrix2 / minus_num
    
    return freq_matrix1, freq_matrix2


if __name__ == '__main__':
    datatable = pd.read_csv('/mnt/e/Projects/GenomeIntronStats/Genome/exons_introns_junction_seq_full_info_5ss.csv')
    # freq_matrix_plus, freq_matrix_minus = calculate_base_frequency_split(datatable)
    # freq_table_plus= pd.DataFrame(freq_matrix_plus.T, columns=['A', 'C', 'G', 'T'], index=list(range(1, 12)))
    # freq_table_minus= pd.DataFrame(freq_matrix_minus.T, columns=['A', 'C', 'G', 'T'], index=list(range(1, 12)))
    # freq_table_plus.to_csv('/mnt/e/Projects/GenomeIntronStats/Genome/exons_introns_junction_seq_base_frequency_5ss_plus.csv')
    # freq_table_minus.to_csv('/mnt/e/Projects/GenomeIntronStats/Genome/exons_introns_junction_seq_base_frequency_5ss_minus.csv')
    freq_matrix = calculate_base_frequency(datatable)
    freq_table = pd.DataFrame(freq_matrix.T, columns=['A', 'C', 'G', 'T'], index=list(range(1, 12)))
    freq_table.to_csv('/mnt/e/Projects/GenomeIntronStats/Genome/exons_introns_junction_seq_base_frequency_5ss.csv')
    
    pass