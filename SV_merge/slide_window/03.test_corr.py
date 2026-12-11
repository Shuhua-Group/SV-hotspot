#!/usr/bin/env python3

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

# 1. 
del_df = pd.read_csv("chm13_masked_del_100kb_input.txt", sep='\t', header=0, names=['chrom', 'start', 'end', 'sv_del_ac_sum', 'gc', 'map', 'repeat_prop'])
ins_df = pd.read_csv("chm13_masked_ins_100kb_input.txt", sep='\t', header=0, names=['chrom', 'start', 'end', 'sv_ins_ac_sum', 'gc', 'map', 'repeat_prop'])

# 2.  NaN
merged_df = pd.merge(del_df, ins_df, on=['chrom', 'start', 'end','gc', 'map', 'repeat_prop'], how='outer')

# 【】 0， 0 + NaN = NaN
merged_df['sv_del_ac_sum'] = merged_df['sv_del_ac_sum'].fillna(0)
merged_df['sv_ins_ac_sum'] = merged_df['sv_ins_ac_sum'].fillna(0)
merged_df['sv_ac_sum'] = merged_df['sv_del_ac_sum'] + merged_df['sv_ins_ac_sum']

# 3.  ()
def analyze_correlation(df, feature, target='sv_ac_sum', title="", ax=None):
    #  Spearman 
    corr, p_val = spearmanr(df[feature], df[target], nan_policy='omit')
    print(f"[{title}] {feature} vs {target}: Rho = {corr:.4f}, p-val = {p_val:.4e}")
    # 
    if ax is None:
        ax = plt.gca()
    sns.regplot(data=df.sample(n=min(10000, len(df))), x=feature, y=target, 
                scatter_kws={'alpha':0.2, 's':2}, line_kws={'color':'red'}, ax=ax)
    # 【】 symlog  SV  0 
    ax.set_yscale('symlog') 
    ax.set_title(f"{feature.upper()} vs {target.upper()}\n(Rho: {corr:.3f})")

# ==========================================
# 
# ==========================================
sns.set_theme(style="whitegrid")

#  1: Total SV
fig1, axes1 = plt.subplots(1, 3, figsize=(18, 5))
analyze_correlation(merged_df, 'gc', target='sv_ac_sum', title="Total SV - GC", ax=axes1[0])
# [Total SV - GC] gc vs sv_ac_sum: Rho = 0.1804, p-val = 3.6530e-193
analyze_correlation(merged_df, 'map', target='sv_ac_sum', title="Total SV - Map", ax=axes1[1])
# [Total SV - Map] map vs sv_ac_sum: Rho = -0.1026, p-val = 4.9455e-63
analyze_correlation(merged_df, 'repeat_prop', target='sv_ac_sum', title="Total SV - Repeat", ax=axes1[2])
# [Total SV - Repeat] repeat_prop vs sv_ac_sum: Rho = -0.0090, p-val = 1.4322e-01
fig1.tight_layout()
fig1.savefig("genomic_features_correlation_total.png", dpi=300)

#  2: INS
fig2, axes2 = plt.subplots(1, 3, figsize=(18, 5))
analyze_correlation(merged_df, 'gc', target='sv_ins_ac_sum', title="INS - GC", ax=axes2[0])
# [INS - GC] gc vs sv_ins_ac_sum: Rho = 0.1510, p-val = 3.4137e-135
analyze_correlation(merged_df, 'map', target='sv_ins_ac_sum', title="INS - Map", ax=axes2[1])
# [INS - Map] map vs sv_ins_ac_sum: Rho = -0.0662, p-val = 3.5396e-27
analyze_correlation(merged_df, 'repeat_prop', target='sv_ins_ac_sum', title="INS - Repeat", ax=axes2[2])
# [INS - Repeat] repeat_prop vs sv_ins_ac_sum: Rho = -0.0216, p-val = 4.2693e-04
fig2.tight_layout()
fig2.savefig("genomic_features_correlation_ins.png", dpi=300)

#  3: DEL
fig3, axes3 = plt.subplots(1, 3, figsize=(18, 5))
analyze_correlation(merged_df, 'gc', target='sv_del_ac_sum', title="DEL - GC", ax=axes3[0])
# [DEL - GC] gc vs sv_del_ac_sum: Rho = 0.1896, p-val = 2.1347e-213
analyze_correlation(merged_df, 'map', target='sv_del_ac_sum', title="DEL - Map", ax=axes3[1])
# [DEL - Map] map vs sv_del_ac_sum: Rho = -0.1190, p-val = 2.1832e-84
analyze_correlation(merged_df, 'repeat_prop', target='sv_del_ac_sum', title="DEL - Repeat", ax=axes3[2])
# [DEL - Repeat] repeat_prop vs sv_del_ac_sum: Rho = 0.0011, p-val = 8.6396e-01
fig3.tight_layout()
fig3.savefig("genomic_features_correlation_del.png", dpi=300)