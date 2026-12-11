#!/usr/bin/env python3
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu

# ==========================================
# 1.  ()
# ==========================================
DEL_BED = "sv_del.no_telo-cenSat-IDs.Haps.bed"
INS_BED = "sv_ins.no_telo-cenSat-IDs.Haps.bed"
POP_INFO = "126sample_pop.info.txt"

print("1. ...")
df_pop = pd.read_csv(POP_INFO, sep='\t')
pop_map = dict(zip(df_pop['Sample'], df_pop['Pop']))

names = ['chr', 'start', 'end', 'sv_id', 'hap_id']
df_del = pd.read_csv(DEL_BED, sep='\t', header=None, names=names)
df_ins = pd.read_csv(INS_BED, sep='\t', header=None, names=names)
df_all = pd.concat([df_del, df_ins], ignore_index=True)

df_all['sample'] = df_all['hap_id'].str.split('_').str[0]
df_all['pop'] = df_all['sample'].map(pop_map)

# ==========================================
# 2.  (：Per-Haplotype )
# ==========================================
print("2.  P ...")

#  1 & 2：Sample SV  Hap SV 
sample_sv_counts = df_all.groupby('sample')['sv_id'].nunique()
avg_sv_per_sample = int(round(sample_sv_counts.mean()))

hap_sv_counts = df_all.groupby('hap_id')['sv_id'].nunique()
min_hap_sv = int(hap_sv_counts.min())
max_hap_sv = int(hap_sv_counts.max())

#  3-6：
total_haps = df_all['hap_id'].nunique()
# 1.  SV  (AC)
ac_counts = df_all['sv_id'].value_counts()
df_all['ac'] = df_all['sv_id'].map(ac_counts)

# 2.  SV 
def categorize(ac):
    if ac == 1: return 'Singleton'
    elif ac <= total_haps * 0.5: return 'Polymorphic'
    elif ac < total_haps: return 'Major'
    else: return 'Shared'

df_all['sv_class'] = df_all['ac'].apply(categorize)

# 3.  hap_id 
hap_cat_counts = df_all.groupby(['hap_id', 'sv_class']).size().unstack(fill_value=0)
hap_cat_counts['Total'] = hap_cat_counts.sum(axis=1)

# 4. ，
cats = ['Singleton', 'Polymorphic', 'Major', 'Shared']
for cat in cats:
    if cat not in hap_cat_counts:
        hap_cat_counts[cat] = 0
    hap_cat_counts[f'{cat}_pct'] = (hap_cat_counts[cat] / hap_cat_counts['Total']) * 100

avg_pct_singleton = hap_cat_counts['Singleton_pct'].mean()
avg_pct_poly = hap_cat_counts['Polymorphic_pct'].mean()
avg_pct_major = hap_cat_counts['Major_pct'].mean()
avg_pct_shared = hap_cat_counts['Shared_pct'].mean()

#  7：AFR  non-AFR  ()
hap_pop_df = pd.DataFrame({'sv_count': hap_sv_counts}).reset_index()
hap_pop_df['sample'] = hap_pop_df['hap_id'].str.split('_').str[0]
hap_pop_df['pop'] = hap_pop_df['sample'].map(pop_map)

afr_counts = hap_pop_df[hap_pop_df['pop'] == 'AFR']['sv_count']
non_afr_counts = hap_pop_df[hap_pop_df['pop'] != 'AFR']['sv_count']

median_afr = int(afr_counts.median())
median_non_afr = int(non_afr_counts.median())

from scipy.stats import mannwhitneyu
stat, pval = mannwhitneyu(afr_counts, non_afr_counts, alternative='two-sided')

def format_pval(p):
    if p < 2.2e-16: return "p < 2.2 × 10⁻¹⁶"
    else:
        base, exp = f"{p:.1e}".split('e')
        return f"p = {base} × 10^{int(exp)}"

pval_str = format_pval(pval)


print("\n" + "="*80)