#!/usr/bin/env python3
"""
=========================================================================================
: Recurrent SVs  SV Hotspots  (Enrichment Analysis)
=========================================================================================
:
1.  100kb  ( Hotspot )。
2.  5246  High-Confidence Recurrent SVs。
3.  pybedtools  Recurrent SVs  100kb 。
4.  2x2 ， Fisher's Exact Test， (Odds Ratio)  P-value。
5. 。

: 
- All_100kbwindow_with_WHF.sex_considered.csv ()
- Recurrent_SV_Summary.tsv ( 5246 )
=========================================================================================
"""

import pandas as pd
import pybedtools
from scipy.stats import fisher_exact
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

# ==========================================
# 0. 
# ==========================================
WINDOWS_CSV = "../../02.bed/slide_window/All_100kbwindow_with_WHF.sex_considered.csv"
RECURRENT_TSV = "Recurrent_DEL_Results_Final/Recurrent_SV_Summary.tsv"
OUTPUT_PDF = "Recurrent_DEL_Enrichment_Plot.pdf"

print("1.  100kb ...")
df_win = pd.read_csv(WINDOWS_CSV, sep='\t')
# 
df_win['is_DEL_hot'] = df_win['is_DEL_hot'].astype(str).str.upper() == 'TRUE'

print("2.  High-Confidence Recurrent SVs...")
df_sv = pd.read_csv(RECURRENT_TSV, sep='\t')
#  5246 
df_hc = df_sv[df_sv['Status'] == 'High_Confidence_Recurrent'].copy()
print(f"   ->  {len(df_hc)}  Recurrent SVs。")

# ==========================================
# 3.  (PyBedTools)
# ==========================================
print("3.  Recurrent SVs ...")
bed_win = pybedtools.BedTool.from_dataframe(df_win[['chrom', 'start', 'end']]).sort()
bed_sv = pybedtools.BedTool.from_dataframe(df_hc[['Chrom', 'Start', 'End', 'SV_ID']]).sort()

# c=True  window  recurrent SV
mapped = bed_win.intersect(bed_sv, c=True)

# 
df_mapped = pd.read_csv(mapped.fn, sep='\t', header=None, 
                        names=['chrom', 'start', 'end', 'recurrent_count'])
df_win['recurrent_count'] = df_mapped['recurrent_count']
df_win['has_recurrent'] = df_win['recurrent_count'] > 0

# ==========================================
# 4.  2x2  Fisher 
# ==========================================
print("4. ...")
#  4 
hot_has_rec = len(df_win[(df_win['is_DEL_hot'] == True) & (df_win['has_recurrent'] == True)])
hot_no_rec  = len(df_win[(df_win['is_DEL_hot'] == True) & (df_win['has_recurrent'] == False)])
non_has_rec = len(df_win[(df_win['is_DEL_hot'] == False) & (df_win['has_recurrent'] == True)])
non_no_rec  = len(df_win[(df_win['is_DEL_hot'] == False) & (df_win['has_recurrent'] == False)])

contingency_table = [[hot_has_rec, hot_no_rec],
                     [non_has_rec, non_no_rec]]

odds_ratio, p_value = fisher_exact(contingency_table, alternative='greater')

print("\n" + "="*40)
print("  2x2 ")
print("="*40)
print(f"                     |  Recurrent SV |  Recurrent SV |")
print(f"---------------------|-------------------|-------------------|")
print(f" Hotspot       | {hot_has_rec:<17} | {hot_no_rec:<17} |")
print(f" Hotspot       | {non_has_rec:<17} | {non_no_rec:<17} |")
print("-" * 58)
print(f"Odds Ratio () : {odds_ratio:.2f}")
print(f"P-value              : {p_value:.2e}")
print("="*40)

# ==========================================
# 5. 
# ==========================================
print("\n5. ...")
plt.rcParams['font.family'] = 'sans-serif'
fig, ax = plt.subplots(figsize=(7, 6))

# 
prop_hot = hot_has_rec / (hot_has_rec + hot_no_rec) * 100
prop_non = non_has_rec / (non_has_rec + non_no_rec) * 100

bars = ax.bar(['Non-Hotspot Windows\n(Background)', 'SV Hotspot Windows'], 
              [prop_non, prop_hot], 
              color=['#95a5a6', '#e74c3c'], 
              edgecolor='black', linewidth=1.2, width=0.6)

# 
for bar in bars:
    yval = bar.get_height()
    ax.text(bar.get_x() + bar.get_width()/2, yval + 0.5, 
            f'{yval:.1f}%', ha='center', va='bottom', fontsize=12, fontweight='bold')

#  P-value 
p_text = f"P < 0.0001" if p_value < 0.0001 else f"P = {p_value:.4f}"
stats_text = f"Fisher's Exact Test\nOdds Ratio = {odds_ratio:.1f}\n{p_text}"

# 
line_y = max(prop_hot, prop_non) + 5
ax.plot([0, 0, 1, 1], [line_y, line_y+1, line_y+1, line_y], lw=1.5, c='black')
ax.text(0.5, line_y + 2, stats_text, ha='center', va='bottom', fontsize=11, color='red', fontweight='bold')


ax.set_ylabel('Percentage of Windows Containing ≥ 1 Recurrent SV (%)', fontsize=12)
ax.set_title('Enrichment of Recurrent SVs in Mutational Hotspots', fontsize=14, pad=20)
ax.set_ylim(0, max(prop_hot, prop_non) + 15)
sns.despine()

plt.tight_layout()

fig.savefig(OUTPUT_PDF, format='pdf', dpi=300)
print(f"   -> : {OUTPUT_PDF}")