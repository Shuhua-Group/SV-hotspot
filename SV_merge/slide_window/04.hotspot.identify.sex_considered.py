#!/usr/bin/env python3
"""
=========================================================================================
:  (Negative Binomial Regression)  SV 
=========================================================================================

: 
- chm13_masked_del_100kb_input.txt
- chm13_masked_ins_100kb_input.txt

: 
- Core_Shared_Hotspots_alpha05.bed ()
- DEL_hot_alpha05.bed / INS_hot_alpha05.bed ()
- All_100kbwindow.csv ()
- SV_Hotspots_Venn_alpha05.pdf / .png ()
=========================================================================================
"""

import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from scipy.stats import nbinom
import matplotlib.pyplot as plt
from matplotlib_venn import venn2

# ==========================================
# 0.  (！)
# ==========================================
N_MALES = 65    # 
N_FEMALES = 61  # 

# ==========================================
# 1.  ( NaN  + )
# ==========================================
print("1. ...")
del_df = pd.read_csv("chm13_masked_del_100kb_input.txt", sep='\t', header=0, 
                     names=['chrom', 'start', 'end', 'sv_del_ac_sum', 'gc', 'map', 'repeat_prop'])
ins_df = pd.read_csv("chm13_masked_ins_100kb_input.txt", sep='\t', header=0, 
                     names=['chrom', 'start', 'end', 'sv_ins_ac_sum', 'gc', 'map', 'repeat_prop'])

merged_df = pd.merge(del_df, ins_df, on=['chrom', 'start', 'end','gc', 'map', 'repeat_prop'], how='outer')
merged_df['sv_del_ac_sum'] = merged_df['sv_del_ac_sum'].fillna(0)
merged_df['sv_ins_ac_sum'] = merged_df['sv_ins_ac_sum'].fillna(0)
merged_df['sv_ac_sum'] = merged_df['sv_del_ac_sum'] + merged_df['sv_ins_ac_sum']

#  GC 
merged_df['gc_sq'] = merged_df['gc'] ** 2

# 
def assign_chrom_attributes(row):
    chrom = str(row['chrom'])
    if 'X' in chrom:
        return pd.Series(['chrX', N_FEMALES * 2 + N_MALES])
    elif 'Y' in chrom:
        return pd.Series(['chrY', N_MALES])
    else:
        return pd.Series(['Auto', (N_FEMALES + N_MALES) * 2])

merged_df[['chrom_type', 'hap_count']] = merged_df.apply(assign_chrom_attributes, axis=1)

# ==========================================
# 2.  (Robust Background + Ploidy Correction)
# ==========================================
def call_hotspots(df, target_col, prefix, alpha_fixed=0.5, p_cutoff=0.01, oe_cutoff=2.0, min_af=0.02):
    print(f"\n[{prefix}]  Pipeline...")
    
    #  A： 1% ，“”
    cutoff = df[target_col].quantile(0.99)
    train_df = df[df[target_col] <= cutoff].copy()
    
    #  B： NB 。 C(chrom_type) 
    formula = f"{target_col} ~ gc + gc_sq + map + C(chrom_type)"
    model = smf.negativebinomial(formula=formula, data=train_df).fit(maxiter=100, method='newton', disp=False)
    
    #  C：
    expected_col = f'{prefix}_expected'
    df[expected_col] = model.predict(df)
    
    #  D： P-value  OE (Observed/Expected)
    n_param = 1 / alpha_fixed
    p_param = n_param / (n_param + df[expected_col])
    p_col = f'{prefix}_p'
    oe_col = f'{prefix}_oe'
    
    df[p_col] = nbinom.sf(df[target_col] - 1, n_param, p_param)
    df[oe_col] = df[target_col] / df[expected_col]
    
    #  E： +  ( AC  =  * min_af)
    dynamic_min_ac = df['hap_count'] * min_af
    hotspot_mask = (df[p_col] < p_cutoff) & (df[oe_col] > oe_cutoff) & (df[target_col] >= dynamic_min_ac)
    df[f'is_{prefix}_hot'] = hotspot_mask
    
    print(f"[{prefix}] ！ {hotspot_mask.sum()}  (Alpha={alpha_fixed}, P<{p_cutoff}, OE>{oe_cutoff}, AF>={min_af})")
    print(f"[{prefix}] : {df[hotspot_mask]['chrom_type'].value_counts().to_dict()}")
    
    return df

# ==========================================
# 3.  DEL  INS 
# ==========================================
#  min_af=0.02 ( AC=5， Y  AC=1)
merged_df = call_hotspots(merged_df, 'sv_del_ac_sum', 'DEL', alpha_fixed=0.5, min_af=0.02)
merged_df = call_hotspots(merged_df, 'sv_ins_ac_sum', 'INS', alpha_fixed=0.5, min_af=0.02)

# ==========================================
# 4. 、
# ==========================================
shared_mask = merged_df['is_DEL_hot'] & merged_df['is_INS_hot']
shared_hotspots = merged_df[shared_mask].copy()

del_only = (merged_df['is_DEL_hot'] & ~merged_df['is_INS_hot']).sum()
ins_only = (merged_df['is_INS_hot'] & ~merged_df['is_DEL_hot']).sum()
shared_count = shared_mask.sum()

print(f"\n====  ====")
print(f"DEL : {del_only}")
print(f"INS : {ins_only}")
print(f" (Shared): {shared_count}")

#  BED
shared_bed = shared_hotspots[['chrom', 'start', 'end', 'sv_del_ac_sum', 'sv_ins_ac_sum', 'DEL_oe', 'INS_oe']]
shared_bed.to_csv("Core_Shared_Hotspots_alpha05.sex_considered.bed", sep='\t', index=False)
merged_df[merged_df['is_DEL_hot']].to_csv("DEL_hot_alpha05.sex_considered.bed", sep='\t', index=False)
merged_df[merged_df['is_INS_hot']].to_csv("INS_hot_alpha05.sex_considered.bed", sep='\t', index=False)
merged_df.to_csv("All_100kbwindow.sex_considered.csv", sep='\t', index=False)
print("。")

# 
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['svg.fonttype'] = 'none'
plt.figure(figsize=(8, 6))

v = venn2(subsets=(del_only, ins_only, shared_count), 
          set_labels=('DEL Hotspots', 'INS Hotspots'),
          set_colors=('#3498db', '#e74c3c'), 
          alpha=0.7)

for text in v.set_labels:
    text.set_fontsize(14)

for text in v.subset_labels:
    text.set_fontsize(16)
    text.set_weight('bold')

plt.title("Overlap of Structural Variation Hotspots", fontsize=18, pad=20)
plt.savefig("SV_Hotspots_Venn_alpha05.sex_considered.pdf", bbox_inches='tight')
plt.savefig("SV_Hotspots_Venn_alpha05.sex_considered.png", dpi=300, bbox_inches='tight')
print(" SV_Hotspots_Venn_alpha05.sex_considered.pdf  .png")
