import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

# ==========================================
# 0. 
# ==========================================
DEL_TSV = "Subfamily.del.tsv"
INS_TSV = "Subfamily.ins.tsv"

# 【】： bedtools 、 SV_ID ！
DEL_HOT_SVS = "../02.bed/slide_window/hotspot_sv_del.bed"
INS_HOT_SVS = "../02.bed/slide_window/hotspot_sv_ins.bed"

OUTPUT_PDF = "Top_Subfamilies_300bp_Peak.hotspot.errorbar.pdf"

# OUTPUT_PDF = "Top_Subfamilies_6kb_Peak.hotspot.errorbar.pdf"



MIN_LEN, MAX_LEN = 270, 330

PEAK_NAME = "300bp Peak (~Alu elements)"



# MIN_LEN, MAX_LEN = 5800, 6600

# PEAK_NAME = "6kb Peak"



COLOR_DEL = '#c86d5c' 
COLOR_INS = '#5c8bc2' 

# ==========================================
# 1. 
# ==========================================
print("1. ...")
df_del = pd.read_csv(DEL_TSV, sep='\t')
df_ins = pd.read_csv(INS_TSV, sep='\t')

def filter_hotspot_by_id(df, hotspot_sv_bed):
    """ SV_ID ， 1000 """
    print(f"   ->  {hotspot_sv_bed}  SV_ID...")
    
    # header=None 
    # low_memory=False 
    hotspot_bed_df = pd.read_csv(hotspot_sv_bed, sep='\t', header=None, low_memory=False)
    
    #  ( 3)  SV_ID，
    target_ids = hotspot_bed_df[3].unique()
    
    # isin()  Pandas 
    df_filtered = df[df['SV_ID'].isin(target_ids)].copy()
    
    print(f"   -> :  {len(df)}  ->  {len(df_filtered)} \n")
    return df_filtered


# 
df_del_hot = filter_hotspot_by_id(df_del, DEL_HOT_SVS)
df_ins_hot = filter_hotspot_by_id(df_ins, INS_HOT_SVS)

# ==========================================
# 2. 
# ==========================================
#  df_del_hot  df_ins_hot
#  ""  (、 Top 10、) ！


df_del_peak = df_del_hot[(df_del_hot['Total_Length'] >= MIN_LEN) & (df_del_hot['Total_Length'] <= MAX_LEN)].copy()
df_ins_peak = df_ins_hot[(df_ins_hot['Total_Length'] >= MIN_LEN) & (df_ins_hot['Total_Length'] <= MAX_LEN)].copy()

df_del_peak['SV_Type'] = 'DEL'
df_ins_peak['SV_Type'] = 'INS'
df_all = pd.concat([df_del_peak, df_ins_peak], ignore_index=True)

# 
df_all = df_all[df_all['Main_Subfamily'] != 'Unknown']

# ==========================================
# 2.  Top 10 ，
# ==========================================
#  10 
top_10 = df_all['Main_Subfamily'].value_counts().head(10).index.tolist()

#  Top 10  Other
df_all['Clean_Subfamily'] = df_all['Main_Subfamily'].apply(lambda x: x if x in top_10 else 'Other')

# ： Top 10 ，'Other' 
order_list = [sub for sub in top_10 if sub in df_all['Clean_Subfamily'].values] + ['Other']

# 【】：One-Hot 
#  0  1 ， 100
df_dummies = pd.get_dummies(df_all['Clean_Subfamily']).astype(float) * 100

#  SV_Type 
df_with_dummies = pd.concat([df_all[['SV_Type']], df_dummies], axis=1)

# “”， Seaborn 
plot_data = df_with_dummies.melt(
    id_vars=['SV_Type'], 
    value_vars=order_list,
    var_name='Clean_Subfamily', 
    value_name='Percentage'
)

# ==========================================
# 3.  (95% CI) 
# ==========================================
print("2. ...")
plt.rcParams['font.family'] = 'sans-serif'
fig, ax = plt.subplots(figsize=(12, 7))

# barplot  0  100  95% 
sns.barplot(
    data=plot_data, 
    x='Clean_Subfamily', 
    y='Percentage', 
    hue='SV_Type', 
    order=order_list,
    palette={'DEL': COLOR_DEL, 'INS': COLOR_INS},
    edgecolor='black',
    linewidth=1.2,
    capsize=0.1,        # ： Error bar 
    errcolor='#333333', # （）
    errwidth=1.5,       # 
    ax=ax
)


# 
ax.set_ylabel('Percentage %', fontsize=18, fontweight='bold', labelpad=10)
ax.set_xlabel('Repeat Subfamily', fontsize=18, fontweight='bold', labelpad=10)
ax.set_title(f'Top Repeat Subfamilies within the {PEAK_NAME}', fontsize=20, pad=20, fontweight='bold')
ax.set_ylim(0, 100)

#  X  ()
ax.tick_params(axis='x', rotation=45, labelsize=14)
for tick in ax.get_xticklabels():
    tick.set_horizontalalignment('right')
    tick.set_fontstyle('italic')


ax.tick_params(axis='y', labelsize=14)

legend = ax.legend(title='', loc='upper right', frameon=False, fontsize=16)
for text in legend.get_texts():
    text.set_fontweight('bold')


sns.despine()
plt.tight_layout()
fig.savefig(OUTPUT_PDF, format='pdf', dpi=300)
print(f"[√] : {OUTPUT_PDF}")