import pybedtools
import pandas as pd

# 1. 
#  shell : cat telo.bed cen.bed rdna.bed | bedtools sort -i - > blacklist.bed
blacklist = pybedtools.BedTool("././telo_CenSat.combined.clean.bed")

# 2.  ( 100kb ， 50kb)
bins = pybedtools.BedTool().window_maker(g="chm13.genome", w=100000)
# -v  blacklist 
filtered_bins = bins.subtract(blacklist, A=True) 

# 3.  (AC Sum)
sv_bed = pybedtools.BedTool("../sv_inv.no_telo-cenSat-AC.bed")
counts = filtered_bins.map(sv_bed, c=4, o='sum')

# 4. 
gc = filtered_bins.map(pybedtools.BedTool("chm13_gc_100kb.bed"), c=4, o='mean')
mappability = filtered_bins.map(pybedtools.BedTool("genmap_map.bedgraph"), c=4, o='mean')
repeats = filtered_bins.coverage(pybedtools.BedTool("chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed"))

# 5.  DataFrame
def to_df(bt_obj, col_names):
    return pd.read_csv(bt_obj.fn, sep='\t', header=None, names=col_names)

df_counts = to_df(counts, ['chrom', 'start', 'end', 'sv_ac_sum'])
df_gc = to_df(gc, ['chrom', 'start', 'end', 'gc'])
df_map = to_df(mappability, ['chrom', 'start', 'end', 'map'])
df_rep = to_df(repeats, ['chrom', 'start', 'end', 'A', 'B', 'C', 'repeat_prop'])

final_df = df_counts.copy()
final_df['gc'] = df_gc['gc']
final_df['map'] = df_map['map']
final_df['repeat_prop'] = df_rep['repeat_prop']
final_df = final_df.replace('.', 0).astype({'sv_ac_sum': int, 'gc': float, 'map': float, 'repeat_prop': float})

final_df.to_csv("chm13_masked_inv_100kb_input.txt", sep='\t', index=False)