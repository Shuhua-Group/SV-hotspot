#!/usr/bin/env python3
"""
=========================================================================================
:  (Negative Binomial Regression)  SV 
=========================================================================================
"""

import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from scipy.stats import nbinom
import matplotlib.pyplot as plt
from matplotlib_venn import venn3 # []:  3 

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
inv_df = pd.read_csv("chm13_masked_inv_100kb_input.txt", sep='\t', header=0, 
                     names=['chrom', 'start', 'end', 'sv_inv_ac_sum', 'gc', 'map', 'repeat_prop'])

merged_df = pd.merge(del_df, ins_df,  on=['chrom', 'start', 'end','gc', 'map', 'repeat_prop'], how='outer')
merged_df = pd.merge(merged_df, inv_df, on=['chrom', 'start', 'end','gc', 'map', 'repeat_prop'], how='outer')

merged_df['sv_inv_ac_sum'] = merged_df['sv_inv_ac_sum'].fillna(0)
merged_df['sv_ins_ac_sum'] = merged_df['sv_ins_ac_sum'].fillna(0)
merged_df['sv_del_ac_sum'] = merged_df['sv_del_ac_sum'].fillna(0)

merged_df['sv_ac_sum'] = merged_df['sv_del_ac_sum'] + merged_df['sv_ins_ac_sum'] + merged_df['sv_inv_ac_sum']

merged_df['gc_sq'] = merged_df['gc'] ** 2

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
# 2.  (Robust Background + )
# ==========================================
# ==========================================
# 2.  (Robust Background + )
# ==========================================
def call_hotspots(df, target_col, prefix, alpha_fixed=0.5, p_cutoff=0.01, oe_cutoff=2.0, min_af=0.02):
    print(f"\n[{prefix}]  Pipeline...")
    cutoff = df[target_col].quantile(0.99)
    train_df = df[df[target_col] <= cutoff].copy()
    expected_col = f'{prefix}_expected'
    p_col = f'{prefix}_p'
    oe_col = f'{prefix}_oe'
    dynamic_min_ac = df['hap_count'] * min_af
    model_failed = False
    try:
        formula = f"{target_col} ~ gc + gc_sq + map + C(chrom_type)"
        model = smf.negativebinomial(formula=formula, data=train_df).fit(maxiter=50, method='newton', disp=False)
        df[expected_col] = model.predict(df)
        n_param = 1 / alpha_fixed
        p_param = n_param / (n_param + df[expected_col])
        df[p_col] = nbinom.sf(df[target_col] - 1, n_param, p_param)
        df[oe_col] = df[target_col] / (df[expected_col] + 1e-9) 
    except Exception as e:
        print(f"    [!] : NB ({type(e).__name__})。")
        print(f"    [!] ： (Empirical Threshold)...")
        model_failed = True
    if not model_failed:
        hotspot_mask = (df[p_col] < p_cutoff) & (df[oe_col] > oe_cutoff) & (df[target_col] >= dynamic_min_ac)
    else:
        non_zero_df = df[df[target_col] > 0]
        if len(non_zero_df) > 10:
            # 【】： 75% ， 20 ()
            q75 = non_zero_df[target_col].quantile(0.75)
            hard_thresh = min(q75, 12) 
        else:
            hard_thresh = 1 
        print(f"    [*] :  SV  {hard_thresh:.1f} 。")
        df[expected_col] = df[target_col].mean()
        df[p_col] = 1.0
        df[oe_col] = 1.0
        
        hotspot_mask = (df[target_col] >= hard_thresh) & (df[target_col] >= dynamic_min_ac)
    df[f'is_{prefix}_hot'] = hotspot_mask
    print(f"[{prefix}] ！ {hotspot_mask.sum()}  (AF>={min_af})")
    return df


# ==========================================
# 3.  DEL, INS  INV 
# ==========================================
merged_df = call_hotspots(merged_df, 'sv_del_ac_sum', 'DEL', alpha_fixed=0.5, min_af=0.02)
merged_df = call_hotspots(merged_df, 'sv_ins_ac_sum', 'INS', alpha_fixed=0.5, min_af=0.02)
#  INV，， min_af  0.01  0
merged_df = call_hotspots(merged_df, 'sv_inv_ac_sum', 'INV', alpha_fixed=0.5, min_af=0)

# ==========================================
# 4. 、 ( Venn3)
# ==========================================
#  Venn3， 7  (1:DEL, 2:INS, 3:INV)
set_100 = (merged_df['is_DEL_hot'] & ~merged_df['is_INS_hot'] & ~merged_df['is_INV_hot']).sum()
set_010 = (~merged_df['is_DEL_hot'] & merged_df['is_INS_hot'] & ~merged_df['is_INV_hot']).sum()
set_110 = (merged_df['is_DEL_hot'] & merged_df['is_INS_hot'] & ~merged_df['is_INV_hot']).sum()
set_001 = (~merged_df['is_DEL_hot'] & ~merged_df['is_INS_hot'] & merged_df['is_INV_hot']).sum()
set_101 = (merged_df['is_DEL_hot'] & ~merged_df['is_INS_hot'] & merged_df['is_INV_hot']).sum()
set_011 = (~merged_df['is_DEL_hot'] & merged_df['is_INS_hot'] & merged_df['is_INV_hot']).sum()
set_111 = (merged_df['is_DEL_hot'] & merged_df['is_INS_hot'] & merged_df['is_INV_hot']).sum()

print(f"\n====  ====")
print(f" DEL: {set_100} |  INS: {set_010} |  INV: {set_001}")
print(f"DEL & INS: {set_110} | DEL & INV: {set_101} | INS & INV: {set_011}")
print(f" (Shared): {set_111}")


#  BED
shared_mask = merged_df['is_DEL_hot'] & merged_df['is_INS_hot'] & merged_df['is_INV_hot']
shared_hotspots = merged_df[shared_mask].copy()

shared_bed = shared_hotspots[['chrom', 'start', 'end', 'sv_del_ac_sum', 'sv_ins_ac_sum', 'sv_inv_ac_sum', 'DEL_oe', 'INS_oe', 'INV_oe']]
shared_bed.to_csv("Core_Shared_Hotspots_alpha05.sex_considered_inv.bed", sep='\t', index=False)
merged_df[merged_df['is_DEL_hot']].to_csv("DEL_hot_alpha05.sex_considered_inv.bed", sep='\t', index=False)
merged_df[merged_df['is_INS_hot']].to_csv("INS_hot_alpha05.sex_considered_inv.bed", sep='\t', index=False)
merged_df[merged_df['is_INV_hot']].to_csv("INV_hot_alpha05.sex_considered_inv.bed", sep='\t', index=False)
merged_df.to_csv("All_100kbwindow.sex_considered_inv.csv", sep='\t', index=False)
print("。")

# : Venn3
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['svg.fonttype'] = 'none'
plt.figure(figsize=(10, 8))

# Subsets ：(100, 010, 110, 001, 101, 011, 111)
v = venn3(subsets=(set_100, set_010, set_110, set_001, set_101, set_011, set_111), 
          set_labels=('DEL Hotspots', 'INS Hotspots', 'INV Hotspots'),
          set_colors=('#3498db', '#e74c3c', '#f1c40f'), 
          alpha=0.7)

for text in v.set_labels:
    if text: text.set_fontsize(14)

for text in v.subset_labels:
    if text:
        text.set_fontsize(14)
        text.set_weight('bold')

plt.title("Overlap of Structural Variation Hotspots (DEL, INS, INV)", fontsize=18, pad=20)
plt.savefig("SV_Hotspots_Venn3_alpha05.sex_considered_inv.pdf", bbox_inches='tight')
plt.savefig("SV_Hotspots_Venn3_alpha05.sex_considered_inv.png", dpi=300, bbox_inches='tight')
print(" SV_Hotspots_Venn3_alpha05.sex_considered_inv.pdf/.png")