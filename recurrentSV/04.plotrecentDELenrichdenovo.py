#!/usr/bin/env python3
"""
=========================================================================================
: De Novo SV  SV Hotspots  ()
=========================================================================================
:
1.  100kb ，。
2.  0/1 ， de novo  (denovo_count)。
3.  Mann-Whitney U  Hotspot  Non-Hotspot 。
4.  Rate Ratio ()，。
=========================================================================================
"""

import pandas as pd
import pybedtools
from scipy.stats import mannwhitneyu
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

# ==========================================
# 0.  ()
# ==========================================
WINDOWS_CSV = "../02.bed/slide_window/All_100kbwindow_with_WHF.sex_considered.csv" 
DENOVO_BED = "KGP602trio_denovo_DEL.bed"                    
OUTPUT_PDF = "KGP602trio_DeNovo_DEL_Frequency_Enrichment.pdf"

print("1.  100kb ...")
df_win = pd.read_csv(WINDOWS_CSV, sep='\t')
df_win['is_DEL_hot'] = df_win['is_DEL_hot'].astype(str).str.upper() == 'TRUE'

print(f"2.  De Novo SV BED : {DENOVO_BED}...")
bed_denovo = pybedtools.BedTool(DENOVO_BED).sort()
print(f"   ->  {len(bed_denovo)}  De Novo 。")

# ==========================================
# 3.  ()
# ==========================================
print("3.  De Novo SVs  100kb ...")
bed_win = pybedtools.BedTool.from_dataframe(df_win[['chrom', 'start', 'end']]).sort()

# c=True  100kb  de novo SV (！)
mapped = bed_win.intersect(bed_denovo, c=True)

df_mapped = pd.read_csv(mapped.fn, sep='\t', header=None, 
                        names=['chrom', 'start', 'end', 'denovo_count'])
df_win['denovo_count'] = df_mapped['denovo_count']

# ==========================================
# 4.  (Rate Ratio & Mann-Whitney U)
# ==========================================
print("4. ...")

# 
hotspot_counts = df_win[df_win['is_DEL_hot'] == True]['denovo_count']
non_hotspot_counts = df_win[df_win['is_DEL_hot'] == False]['denovo_count']

#  (:  de novo)
mean_hotspot = hotspot_counts.mean()
mean_non_hotspot = non_hotspot_counts.mean()

#  (Rate Ratio)
rate_ratio = mean_hotspot / mean_non_hotspot if mean_non_hotspot > 0 else float('inf')

#  Mann-Whitney U  (， 0 )
stat, p_value = mannwhitneyu(hotspot_counts, non_hotspot_counts, alternative='greater')

print("\n" + "="*50)
print(" De Novo  () ")
print("="*50)
print(f"Non-Hotspot    : {len(non_hotspot_counts)}")
print(f"Non-Hotspot  : {non_hotspot_counts.sum()}")
print(f"Non-Hotspot  : {mean_non_hotspot:.5f}  / 100kb")
print("-" * 50)
print(f"Hotspot        : {len(hotspot_counts)}")
print(f"Hotspot      : {hotspot_counts.sum()}")
print(f"Hotspot      : {mean_hotspot:.5f}  / 100kb")
print("-" * 50)
print(f"Rate Ratio () : {rate_ratio:.2f} x")
print(f"Mann-Whitney U P-value : {p_value:.2e}")
print("="*50)

# ==========================================
# 5. ：
# ==========================================
print("\n5. ...")
plt.rcParams['font.family'] = 'sans-serif'
fig, ax = plt.subplots(figsize=(7, 6))

#  Y ， " 1000 "
scale_factor = 1000
scaled_non = mean_non_hotspot * scale_factor
scaled_hot = mean_hotspot * scale_factor

bars = ax.bar(['Non-Hotspot Windows\n(Background)', 'SV Hotspot Windows'], 
              [scaled_non, scaled_hot], 
              color=['#bdc3c7', '#8e44ad'], # 
              edgecolor='black', linewidth=1.2, width=0.6)

for bar in bars:
    yval = bar.get_height()
    ax.text(bar.get_x() + bar.get_width()/2, yval + (max(scaled_non, scaled_hot)*0.02), 
            f'{yval:.1f}', ha='center', va='bottom', fontsize=12, fontweight='bold')

p_text = f"P < 0.0001" if p_value < 0.0001 else f"P = {p_value:.4f}"
stats_text = f"Mann-Whitney U Test\nRate Ratio = {rate_ratio:.1f}x\n{p_text}"

line_y = max(scaled_non, scaled_hot) * 1.15
if line_y == 0: line_y = 1 
ax.plot([0, 0, 1, 1], [line_y, line_y*1.05, line_y*1.05, line_y], lw=1.5, c='black')
ax.text(0.5, line_y * 1.08, stats_text, ha='center', va='bottom', fontsize=11, color='red', fontweight='bold')

ax.set_ylabel('De Novo SV Density\n(Expected Events per 1,000 Windows)', fontsize=12)
ax.set_title('Density of Contemporary De Novo SVs in Ancestral Hotspots', fontsize=14, pad=20)
ax.set_ylim(0, max(scaled_non, scaled_hot) * 1.4)
sns.despine()

plt.tight_layout()
fig.savefig(OUTPUT_PDF, format='pdf', dpi=300)
print(f"   -> : {OUTPUT_PDF}")