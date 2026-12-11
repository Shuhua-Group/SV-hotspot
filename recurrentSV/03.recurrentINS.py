"""
=========================================================================================
(SV)(Recurrence) 
=========================================================================================
:
(Phased)，(LD)，
“(Recurrent SV)”，。

 (The Hurdles):
1.  (Frequency QC): (AF) 5% - 60% ，。
2.  (Micro-Evidence):  SV (20kb) SNP (>=1)。
3.  (Major Clade Dominance):  100kb ，() < 0.80。
4.  (Tree Dispersion Score): ， >= 0.15。

 (vFinal):
- ：， SV “”“”(KDE)，
   0.80  0.15 (Outliers)，。
=========================================================================================
"""

import os
import pysam
import numpy as np
import pandas as pd
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed
from collections import Counter

#  matplotlib ，
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial.distance import pdist
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster

# ==========================================
# 0. 
# ==========================================
SV_BED = "unique_INSs.bed"
MAPPING_FILE = "INS_haplotype_mapping.txt"
VCF_20KB = "INS_20kb_targeted.vcf.gz"
VCF_100KB = "INS_100kb_targeted.vcf.gz"
OUT_DIR = "Recurrent_INS_Plots_Final"
SUMMARY_OUT = os.path.join(OUT_DIR, "Recurrent_INS_Summary.tsv")

# 
PURITY_THRESHOLD = 0.85  #  ( 15% /)
DISPERSION_CUTOFF = 0.40 #  ()

THREADS = min(32, multiprocessing.cpu_count()) 
os.makedirs(OUT_DIR, exist_ok=True)

# ==========================================
#  1： SNPs 
# ==========================================
def get_snp_matrix(vcf_file, chrom, start, end):
    try:
        vcf = pysam.VariantFile(vcf_file)
        samples = list(vcf.header.samples)
        all_haps = []
        for s in samples:
            all_haps.extend([f"{s}_hap1", f"{s}_hap2"])
            
        pos_list = []
        matrix = []
        for rec in vcf.fetch(chrom, max(0, start), end):
            if len(rec.alts) > 1 or len(rec.ref) > 1 or len(rec.alts[0]) > 1:
                continue
            hap_genos = []
            for s in samples:
                gt = rec.samples[s]['GT']
                g1 = gt[0] if gt[0] is not None else 0
                g2 = gt[1] if gt[1] is not None else 0
                hap_genos.extend([g1, g2])
            pos_list.append(rec.pos)
            matrix.append(hap_genos)
        vcf.close()
        
        if not matrix:
            return np.array([]), pos_list, all_haps
        return np.array(matrix).T, pos_list, all_haps
    except Exception:
        return np.array([]), [], []

# ==========================================
#  2： ()
# ==========================================
def process_single_sv(task_args):
    chrom, sv_start, sv_end, sv_id, carriers, total_cohort_haps = task_args
    
    result = {
        "SV_ID": sv_id, "Chrom": chrom, "Start": sv_start, "End": sv_end,
        "Left_Indicating_SNPs": 0, "Right_Indicating_SNPs": 0,
        "Carrier_Clades_Count": 0, "Tree_Dispersion_Score": 0.0,
        "Max_Carrier_Prop": 0.0, "Max_NonCarrier_Prop": 0.0,
        "Carrier_Frequency": 0.0, "Total_Carriers": len(carriers), 
        "Status": "Filter_Out"
    }
    
    # --- 1.  20kb  SNP  ---
    win20_start = sv_start - 10000
    win20_end = sv_end + 10000
    mat_20, pos_20, haps_20 = get_snp_matrix(VCF_20KB, chrom, win20_start, win20_end)
    
    if mat_20.size < 10:
        result["Status"] = "Failed: No_SNPs_20kb"
        return result
        
    carrier_idx = [i for i, h in enumerate(haps_20) if h in carriers]
    non_carrier_idx = [i for i, h in enumerate(haps_20) if h not in carriers]
    
    left_indicating, right_indicating = 0, 0
    for col_idx in range(mat_20.shape[1]):
        snp_pos = pos_20[col_idx]
        snp_col = mat_20[:, col_idx]
        af = np.sum(snp_col) / len(snp_col)
        
        if 0.1 <= af <= 0.9:
            if np.sum(snp_col[carrier_idx]) > 0 and np.sum(snp_col[non_carrier_idx]) > 0:
                if snp_pos < sv_start:
                    left_indicating += 1
                elif snp_pos > sv_end:
                    right_indicating += 1
                    
    result["Left_Indicating_SNPs"] = left_indicating
    result["Right_Indicating_SNPs"] = right_indicating
    
    # --- 2.  100kb  ---
    win100_start = sv_start - 50000
    win100_end = sv_end + 50000
    mat_100, pos_100, haps_100 = get_snp_matrix(VCF_100KB, chrom, win100_start, win100_end)
    
    if mat_100.size < 50:
        result["Status"] = "Failed: No_SNPs_100kb"
        return result
        
    dist_matrix = pdist(mat_100, metric='cityblock')
    Z = linkage(dist_matrix, method='centroid')
    
    max_d = np.max(Z[:, 2])
    clusters = fcluster(Z, t=max_d * 0.4, criterion='distance')
    
    carrier_cluster_counts = Counter()
    non_carrier_cluster_counts = Counter()
    
    for idx, h in enumerate(haps_100):
        c_id = clusters[idx]
        if h in carriers:
            carrier_cluster_counts[c_id] += 1
        else:
            non_carrier_cluster_counts[c_id] += 1
            
    total_carriers_in_tree = sum(carrier_cluster_counts.values())
    total_non_carriers_in_tree = sum(non_carrier_cluster_counts.values())
    
    max_carrier_prop = max(carrier_cluster_counts.values()) / total_carriers_in_tree if total_carriers_in_tree > 0 else 0
    max_non_carrier_prop = max(non_carrier_cluster_counts.values()) / total_non_carriers_in_tree if total_non_carriers_in_tree > 0 else 0
    clades_count = len(carrier_cluster_counts)
    
    result["Carrier_Clades_Count"] = clades_count
    result["Tree_Dispersion_Score"] = round(clades_count / float(total_carriers_in_tree), 3) if total_carriers_in_tree > 0 else 0
    result["Max_Carrier_Prop"] = round(max_carrier_prop, 3)
    result["Max_NonCarrier_Prop"] = round(max_non_carrier_prop, 3)
    
    carrier_freq = total_carriers_in_tree / len(haps_100) if len(haps_100) > 0 else 0
    result["Carrier_Frequency"] = round(carrier_freq, 3)
    
    # --- 3.  ---
    if carrier_freq > 0.60:
        result["Status"] = "Failed: High_Frequency_Ancestral"
    elif max_carrier_prop > PURITY_THRESHOLD:
        result["Status"] = f"Failed: Carrier_Monophyletic ({result['Max_Carrier_Prop']})"
    elif max_non_carrier_prop > PURITY_THRESHOLD:
        result["Status"] = f"Failed: NonCarrier_Monophyletic ({result['Max_NonCarrier_Prop']})"
    elif left_indicating < 1 or right_indicating < 1:
        result["Status"] = "Failed: Weak_Micro_Evidence"
    elif result["Tree_Dispersion_Score"] < DISPERSION_CUTOFF:
        result["Status"] = f"Failed: Low_Dispersion ({result['Tree_Dispersion_Score']})"
    else:
        result["Status"] = "High_Confidence_Recurrent"
        
        #  PDF
        fig = plt.figure(figsize=(12, 6))
        dendro = dendrogram(Z, labels=haps_100, leaf_rotation=90, leaf_font_size=5, color_threshold=0)
        ax = plt.gca()
        for lbl in ax.get_xmajorticklabels():
            if lbl.get_text() in carriers:
                lbl.set_color('red')
                lbl.set_fontweight('bold')
                
        title_str = (f"Recurrent SV Candidate: {sv_id}\n"
                     f"L/R SNPs: {left_indicating}/{right_indicating} | "
                     f"Score: {result['Tree_Dispersion_Score']} | "
                     f"Dom(C/NC): {result['Max_Carrier_Prop']}/{result['Max_NonCarrier_Prop']}")
        plt.title(title_str, fontsize=11)
        plt.tight_layout()
        fig.savefig(os.path.join(OUT_DIR, f"{sv_id}_PhyloTree.pdf"), format='pdf', dpi=300)
        plt.close(fig)
        
    return result

# ==========================================
#  3：
# ==========================================
def plot_empirical_distributions(df, out_dir):
    print("\n5.  ()...")
    #  SNP  0 
    valid_df = df[df["Max_Carrier_Prop"] > 0].copy()
    if len(valid_df) < 10:
        print("   [] ，。")
        return
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    # ---  1: Major Clade Dominance ---
    valid_df['Max_Carrier_Prop'].plot.kde(ax=axes[0], color='steelblue', linewidth=2)
    axes[0].axvline(x=PURITY_THRESHOLD, color='red', linestyle='--', linewidth=2, 
                    label=f'Cutoff = {PURITY_THRESHOLD}')
    axes[0].set_title('Empirical Distribution of Major Clade Dominance', fontsize=12)
    axes[0].set_xlabel('Proportion of Carriers in Largest Clade', fontsize=10)
    axes[0].set_ylabel('Density', fontsize=10)
    axes[0].set_xlim(0, 1.1)
    #  ()
    axes[0].axvspan(0, PURITY_THRESHOLD, color='green', alpha=0.1, label='Retained (Polyphyletic)')
    axes[0].legend(loc='upper left')
    # ---  2: Tree Dispersion Score ---
    valid_df['Tree_Dispersion_Score'].plot.kde(ax=axes[1], color='darkorange', linewidth=2)
    axes[1].axvline(x=DISPERSION_CUTOFF, color='red', linestyle='--', linewidth=2, 
                    label=f'Cutoff = {DISPERSION_CUTOFF}')
    axes[1].set_title('Empirical Distribution of Tree Dispersion Score', fontsize=12)
    axes[1].set_xlabel('Dispersion Score (Independent Clades / Total Carriers)', fontsize=10)
    axes[1].set_ylabel('Density', fontsize=10)
    axes[1].set_xlim(0, valid_df['Tree_Dispersion_Score'].max() + 0.1)
    #  ()
    max_x = axes[1].get_xlim()[1]
    axes[1].axvspan(DISPERSION_CUTOFF, max_x, color='green', alpha=0.1, label='Retained (Highly Dispersed)')
    axes[1].legend(loc='upper right')
    plt.tight_layout()
    pdf_path = os.path.join(out_dir, "Empirical_Threshold_Distributions.pdf")
    fig.savefig(pdf_path, format='pdf', dpi=300)
    plt.close(fig)
    print(f"   -> : {pdf_path}")
    
# ==========================================
# 
# ==========================================
if __name__ == '__main__':
    print("="*60)
    print("  SV  ()")
    print("="*60)
    # 
    N_MALES = 65    
    N_FEMALES = 61  
    print("1. ...")
    sv_carriers = {}
    with open(MAPPING_FILE) as f:
        for line in f:
            sv_id, hap = line.strip().split()
            sv_carriers.setdefault(sv_id, set()).add(hap)
    def get_chrom_hap_count(chrom):
        chrom_str = str(chrom)
        if 'X' in chrom_str:
            return N_FEMALES * 2 + N_MALES
        elif 'Y' in chrom_str:
            return N_MALES
        else:
            return (N_FEMALES + N_MALES) * 2
    print("2.  BED， (5%-60%)...")
    tasks = []
    with open(SV_BED) as f:
        for line in f:
            chrom, s_str, e_str, sv_id = line.strip().split()
            carriers = sv_carriers.get(sv_id, set())
            
            # ，
            total_haps = get_chrom_hap_count(chrom)
            min_carriers = int(total_haps * 0.05) 
            max_carriers = int(total_haps * 0.60) 
            
            # ：
            if min_carriers <= len(carriers) <= max_carriers:
                tasks.append((chrom, int(s_str), int(e_str), sv_id, carriers, total_haps))
    print(f"   -> ， {len(tasks)} 。")
    print(f"3.  {THREADS} ...")
    # ...(、)
    all_results = []
    completed = 0
    with ProcessPoolExecutor(max_workers=THREADS) as executor:
        futures = {executor.submit(process_single_sv, t): t for t in tasks}
        for future in as_completed(futures):
            all_results.append(future.result())
            completed += 1
            if completed % 100 == 0 or completed == len(tasks):
                print(f"   -> : {completed} / {len(tasks)} ({completed/len(tasks)*100:.1f}%) ...")
    print("\n4. ...")
    df = pd.DataFrame(all_results)
    df.sort_values(by=["Status", "Tree_Dispersion_Score"], ascending=[True, False], inplace=True)
    df.to_csv(SUMMARY_OUT, sep="\t", index=False)
    # ！
    plot_empirical_distributions(df, OUT_DIR)
    hc_count = len(df[df["Status"] == "High_Confidence_Recurrent"])
    print("="*60)
    print(f" ！")
    print(f" -  Recurrent SV : {hc_count}")
    print(f" - : {OUT_DIR}/")
    print(f" - (KDE): {OUT_DIR}/Empirical_Threshold_Distributions.pdf")
    print("="*60)