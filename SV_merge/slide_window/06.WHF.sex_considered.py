#!/usr/bin/env python3
"""
=========================================================================================
:  (WHF) 
=========================================================================================
:
1.  100kb  (All_100kbwindow.csv)。
2.  pybedtools  (map) DEL  INS  BED ，
    SV (unique_hap_count)
3. [] ：
   -  TOTAL_HAPS = 252
   - chrX、chrY (hap_count)
4.  WHF_del  WHF_ins

: 
- All_100kbwindow.csv ()
- ../sv_del.no_telo-cenSat-Haps.bed (DEL)
- ../sv_ins.no_telo-cenSat-Haps.bed (INS)

: 
- All_100kbwindow_with_WHF.csv
=========================================================================================
"""

import pandas as pd
import pybedtools
import os

# ==========================================
# 0.  ()
# ==========================================
N_MALES = 65    # <--- 
N_FEMALES = 61  # <--- 

INPUT_CSV = "All_100kbwindow.sex_considered.csv"
DEL_HAPS_BED = "../sv_del.no_telo-cenSat-Haps.bed"
INS_HAPS_BED = "../sv_ins.no_telo-cenSat-Haps.bed"
OUTPUT_CSV = "All_100kbwindow_with_WHF.sex_considered.csv"

# ==========================================
# 1. 
# ==========================================
print("1. Loading and sorting reference windows...")
df_all = pd.read_csv(INPUT_CSV, sep='\t') 

#  sort()， bedtools 
windows_bed = pybedtools.BedTool.from_dataframe(df_all[['chrom', 'start', 'end']]).sort()

# ==========================================
# 2.  DEL 
# ==========================================
print("2. Counting unique DEL haplotypes per window...")
del_haps_bed = pybedtools.BedTool(DEL_HAPS_BED).sort()
del_whf_counts = windows_bed.map(del_haps_bed, c=4, o='count_distinct')

df_whf_del = pd.read_csv(del_whf_counts.fn, sep='\t', header=None, 
                         names=['chrom', 'start', 'end', 'unique_hap_count_del'])
df_whf_del['unique_hap_count_del'] = df_whf_del['unique_hap_count_del'].replace('.', 0).astype(int)

# ==========================================
# 3.  INS 
# ==========================================
print("3. Counting unique INS haplotypes per window...")
ins_haps_bed = pybedtools.BedTool(INS_HAPS_BED).sort()
ins_whf_counts = windows_bed.map(ins_haps_bed, c=4, o='count_distinct')

df_whf_ins = pd.read_csv(ins_whf_counts.fn, sep='\t', header=None, 
                         names=['chrom', 'start', 'end', 'unique_hap_count_ins'])
df_whf_ins['unique_hap_count_ins'] = df_whf_ins['unique_hap_count_ins'].replace('.', 0).astype(int)

# ==========================================
# 4. WHF 
# ==========================================
print("4. Merging data and calculating ploidy-corrected WHF...")

#  DEL  INS 
merged_df = pd.merge(df_all, df_whf_del[['chrom', 'start', 'end', 'unique_hap_count_del']], on=['chrom', 'start', 'end'], how='left')
merged_df = pd.merge(merged_df, df_whf_ins[['chrom', 'start', 'end', 'unique_hap_count_ins']], on=['chrom', 'start', 'end'], how='left')

# 
merged_df.fillna({
    'unique_hap_count_del': 0, 
    'unique_hap_count_ins': 0
}, inplace=True)

# 
def get_chrom_hap_count(chrom):
    chrom_str = str(chrom)
    if 'X' in chrom_str:
        return N_FEMALES * 2 + N_MALES
    elif 'Y' in chrom_str:
        return N_MALES
    else:
        return (N_FEMALES + N_MALES) * 2

# 
merged_df['hap_count'] = merged_df['chrom'].apply(get_chrom_hap_count)

#  WHF
merged_df['WHF_del'] = merged_df['unique_hap_count_del'] / merged_df['hap_count']
merged_df['WHF_ins'] = merged_df['unique_hap_count_ins'] / merged_df['hap_count']

# ==========================================
# 5. 
# ==========================================
merged_df.to_csv(OUTPUT_CSV, sep='\t', index=False)
print(f"All done! ，: {OUTPUT_CSV}")