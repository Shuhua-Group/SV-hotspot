#!/usr/bin/env python3
"""
=========================================================================================
:  SV  ( Nature/Cell )
: 
  - sv_del.no_telo-cenSat-IDs.Haps.bed
  - sv_ins.no_telo-cenSat-IDs.Haps.bed
  - 126sample_pop.info.txt
=========================================================================================
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap

# ==========================================
# 0. 
# ==========================================
DEL_BED = "sv_del.no_telo-cenSat-IDs.Haps.bed"
INS_BED = "sv_ins.no_telo-cenSat-IDs.Haps.bed"
POP_INFO = "126sample_pop.info.txt"
OUTPUT_PDF = "Haplotigs_SV_no_telo-cenSat_Distribution.pdf"

# 
COLOR_CLASSES = {
    'Singleton': '#5cb85c',   # 
    'Polymorphic': '#4b65a1', # 
    'Major': '#b33939',       # 
    'Shared': '#543b86'       # 
}

COLOR_POPS = {
    'AFR': '#f08080', # /
    'AMR': '#5cb85c', # 
    'EAS': '#3c6cf4', # 
    'EUR': '#a372e6', # 
    'SAS': '#f4c142'  # 
}

#  ()
STACK_ORDER = ['Shared', 'Major', 'Polymorphic', 'Singleton']

print("1. ...")
df_pop = pd.read_csv(POP_INFO, sep='\t')
#  Sample -> Pop 
pop_map = dict(zip(df_pop['Sample'], df_pop['Pop']))

print("2.  SV Haps ...")
names = ['chr', 'start', 'end', 'sv_id', 'hap_id']
df_del = pd.read_csv(DEL_BED, sep='\t', header=None, names=names)
df_ins = pd.read_csv(INS_BED, sep='\t', header=None, names=names)
df_all = pd.concat([df_del, df_ins], ignore_index=True)

#  hap_id  Sample  (: HG03098_hap2 -> HG03098)
df_all['sample'] = df_all['hap_id'].str.split('_').str[0]
df_all['pop'] = df_all['sample'].map(pop_map)

# ==========================================
# 3. ： AC 
# ==========================================
print("3.  (AC) ...")
total_haps = df_all['hap_id'].nunique()
print(f"   ->  (Total Haplotypes): {total_haps}")

#  SV_ID  hap  ( AC)
ac_counts = df_all['sv_id'].value_counts()

def classify_freq(ac):
    if ac == 1:
        return 'Singleton'
    elif ac <= total_haps * 0.5:
        return 'Polymorphic'
    elif ac < total_haps:
        return 'Major'
    else:
        return 'Shared'

# 
sv_class_map = ac_counts.apply(classify_freq).to_dict()
df_all['sv_class'] = df_all['sv_id'].map(sv_class_map)

# ==========================================
# 4. 
# ==========================================
print("4. ...")
#  hap_id 
hap_summary = df_all.groupby(['hap_id', 'sv_class']).size().unstack(fill_value=0)

#  ( Shared )
for col in STACK_ORDER:
    if col not in hap_summary.columns:
        hap_summary[col] = 0

#  Hap  SV ， ()
hap_summary['Total'] = hap_summary.sum(axis=1)
hap_summary = hap_summary.sort_values('Total')

#  Hap ， Pop
sorted_haps = hap_summary.index.tolist()
#  Pop 
hap_pops = [pop_map.get(hap.split('_')[0], 'Unknown') for hap in sorted_haps]

# ==========================================
# 5. 
# ==========================================
print("5. ...")
plt.rcParams['font.family'] = 'sans-serif'
fig = plt.figure(figsize=(10, 6))

#  GridSpec  ( 20:1)
gs = GridSpec(2, 1, height_ratios=[20, 1], hspace=0.03) # hspace=0.03 
ax_main = fig.add_subplot(gs[0])
ax_band = fig.add_subplot(gs[1])

# 5.1  (Stacked Bar)
x = np.arange(len(sorted_haps))
bottom_val = np.zeros(len(sorted_haps))

for sv_cls in STACK_ORDER:
    values = hap_summary[sv_cls].values
    ax_main.bar(x, values, bottom=bottom_val, color=COLOR_CLASSES[sv_cls], 
                width=1.0, edgecolor='none') # width=1.0  edgecolor 
    bottom_val += values

# 
ax_main.set_xlim(-0.5, len(sorted_haps) - 0.5)
ax_main.set_ylabel('Numbers of SV', fontsize=18, labelpad=10)
ax_main.set_title('Haplotigs', fontsize=22, pad=15)
ax_main.tick_params(axis='y', labelsize=14)
ax_main.tick_params(axis='x', bottom=False, labelbottom=False) #  X 
ax_main.spines['top'].set_visible(False)
ax_main.spines['right'].set_visible(False)
ax_main.spines['bottom'].set_visible(False) # ，

# 5.2  (Color Band)
#  Pop ， imshow 
unique_pops = list(COLOR_POPS.keys())
pop_to_int = {pop: i for i, pop in enumerate(unique_pops)}
int_to_color = [COLOR_POPS[pop] for pop in unique_pops]

#  (1 x N)
band_data = np.array([[pop_to_int.get(p, -1) for p in hap_pops]])
cmap_custom = ListedColormap(int_to_color)

ax_band.imshow(band_data, aspect='auto', cmap=cmap_custom, vmin=0, vmax=len(unique_pops)-1)
ax_band.axis('off') # 

# 5.3  (Legends)
# SV  ()
legend_elements_sv = [mpatches.Patch(color=COLOR_CLASSES[cls], label=cls) for cls in STACK_ORDER[::-1]]
leg1 = ax_main.legend(handles=legend_elements_sv, loc='upper left', bbox_to_anchor=(1.02, 1.05),
                      frameon=False, fontsize=14, handlelength=1.5, handleheight=1.5)

#  ()
legend_elements_pop = [mpatches.Patch(color=COLOR_POPS[pop], label=pop) for pop in unique_pops]
fig.legend(handles=legend_elements_pop, loc='lower center', bbox_to_anchor=(0.5, -0.05),
           ncol=len(unique_pops), frameon=False, fontsize=14, handlelength=1.2, handleheight=1.2,
           handletextpad=0.4, columnspacing=1.5)

plt.tight_layout()
fig.savefig(OUTPUT_PDF, format='pdf', dpi=300, bbox_inches='tight')
print(f"   -> : {OUTPUT_PDF}")