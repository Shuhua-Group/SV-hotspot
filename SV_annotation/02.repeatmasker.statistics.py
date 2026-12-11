#!/usr/bin/env python3
import os
import pandas as pd
from multiprocessing import Pool, cpu_count

# ==========================================
# 0. 
# ==========================================
DEL_FAI = "sv_del.AC.AF.no_telo-cenSat.fa.fai"
INS_FAI = "sv_ins.AC.AF.no_telo-cenSat.fa.fai"
REPEAT_DIR = "repeatmasker"
THREADS = min(8, cpu_count())

# ==========================================
# 1.  .tbl 
# ==========================================
def parse_single_tbl(args):
    sv_id, is_ins = args
    
    suffix_tbl = ".alt.fa.tbl" if is_ins else ".fa.tbl"
    tbl_path = os.path.join(REPEAT_DIR, sv_id, f"{sv_id}{suffix_tbl}")
    
    result = {
        'SV_ID': sv_id,
        'SV_Type': 'INS' if is_ins else 'DEL',
        'Total_Length': 0.0,
        'ALU_pct': 0.0,
        'LINE1_pct': 0.0,
        'Parsed_Success': False
    }
    
    if os.path.exists(tbl_path):
        with open(tbl_path, 'r') as f:
            for line in f:
                clean_line = line.strip()
                
                #  (: "total length:         72 bp")
                if clean_line.startswith("total length:"):
                    parts = clean_line.split()
                    if len(parts) >= 3:
                        try:
                            result['Total_Length'] = float(parts[2])
                        except ValueError:
                            pass
                
                #  ALUs 
                elif clean_line.startswith("ALUs"):
                    parts = clean_line.split()
                    if len(parts) >= 5:
                        result['ALU_pct'] = float(parts[4])
                        
                #  LINE1 
                elif clean_line.startswith("LINE1"):
                    parts = clean_line.split()
                    if len(parts) >= 5:
                        result['LINE1_pct'] = float(parts[4])
                        
        result['Parsed_Success'] = True
        
    return result

# ==========================================
# 2.  ID 
# ==========================================
def get_sv_ids(fai_path):
    if not os.path.exists(fai_path):
        return []
    with open(fai_path, 'r') as f:
        return [line.strip().split('\t')[0] for line in f if line.strip()]

# ==========================================
# 3. 
# ==========================================
def print_stats(df, length_name, metric_col):
    print(f"\n[ 🎯 {length_name}  ]")
    if df.empty:
        print("  -> :  SV。")
        return
    #  DEL  INS 
    for sv_type in ['DEL', 'INS']:
        sub_df = df[df['SV_Type'] == sv_type]
        if not sub_df.empty:
            avg_val = sub_df[metric_col].mean()
            print(f"  [{sv_type}  (n={len(sub_df)})]  {metric_col.replace('_pct', '')} : {avg_val:.2f}%")
        else:
            print(f"  [{sv_type}  (n=0)] : N/A")
            
    # 
    avg_total = df[metric_col].mean()
    print(f"  [ (Total n={len(df)})]  {metric_col.replace('_pct', '')} : {avg_total:.2f}%")

# ==========================================
# 4. 
# ==========================================
def main():
    print("1.  SV ...")
    del_ids = get_sv_ids(DEL_FAI)
    ins_ids = get_sv_ids(INS_FAI)
    
    task_args = [(sv_id, False) for sv_id in del_ids] + [(sv_id, True) for sv_id in ins_ids]
    
    if not task_args:
        print(" SV ID， .fai ！")
        return
    print(f"2.  {THREADS}  .tbl  ( {len(task_args)}  SV)...")
    with Pool(THREADS) as pool:
        parsed_results = pool.map(parse_single_tbl, task_args)
        
    df = pd.DataFrame(parsed_results)
    df_valid = df[df['Parsed_Success'] == True]
    
    print("\n" + "="*60)
    print("📊 ")
    print("="*60)
    
    # ---  1: 270-330bp  ALU  ---
    df_alu_peak = df_valid[(df_valid['Total_Length'] >= 270) & (df_valid['Total_Length'] <= 330)]
    print_stats(df_alu_peak, "270 - 330 bp (Alu Peak)", "ALU_pct")
    
    # ---  2: 5800-6600bp  LINE1  ---
    df_line1_peak = df_valid[(df_valid['Total_Length'] >= 5800) & (df_valid['Total_Length'] <= 6600)]
    print_stats(df_line1_peak, "5800 - 6600 bp (LINE1 Peak)", "LINE1_pct")
    
    print("="*60)
    # ， Peak ，
    df_peaks = pd.concat([df_alu_peak, df_line1_peak]).drop_duplicates(subset=['SV_ID'])
    output_file = "Target_Peaks_Proportions.tsv"
    df_peaks[['SV_ID', 'SV_Type', 'Total_Length', 'ALU_pct', 'LINE1_pct']].to_csv(output_file, sep='\t', index=False)
    print(f"\n[√]  SV : {output_file}")

if __name__ == "__main__":
    main()