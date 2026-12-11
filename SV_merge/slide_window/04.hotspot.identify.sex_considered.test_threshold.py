#!/usr/bin/env python3
"""
=========================================================================================
 SV 
=========================================================================================
"""

import argparse
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
from scipy.stats import nbinom
import warnings

#  pandas  SettingWithCopyWarning
warnings.filterwarnings('ignore')

def main():
    # ==========================================
    # 0. 
    # ==========================================
    parser = argparse.ArgumentParser(description="Call SV Hotspots for a single variant type.")
    parser.add_argument("-i", "--input", required=True, 
                        help="Input file with covariates (e.g., chm13_masked_del_100kb_input.txt)")
    parser.add_argument("-o", "--output", required=True, 
                        help="Output Hotspot BED file (e.g., DEL_hotspots.bed)")
    parser.add_argument("--males", type=int, default=65, 
                        help="Number of males in the cohort (default: 65)")
    parser.add_argument("--females", type=int, default=61, 
                        help="Number of females in the cohort (default: 61)")
    parser.add_argument("--min_af", type=float, default=0.02, 
                        help="Minimum Allele Frequency cutoff (default: 0.02. Use 0 for INV)")
    
    args = parser.parse_args()

    # ==========================================
    # 1. 
    # ==========================================
    print(f"\n[*] : {args.input}")
    df = pd.read_csv(args.input, sep='\t')
    
    # ， GC  ()
    df['sv_ac_sum'] = df['sv_ac_sum'].fillna(0)
    df['gc_sq'] = df['gc'] ** 2

    # 
    def assign_chrom_attributes(row):
        chrom = str(row['chrom'])
        if 'X' in chrom:
            return pd.Series(['chrX', args.females * 2 + args.males])
        elif 'Y' in chrom:
            return pd.Series(['chrY', args.males])
        else:
            return pd.Series(['Auto', (args.females + args.males) * 2])

    print(f"[*]  (M: {args.males}, F: {args.females})...")
    df[['chrom_type', 'hap_count']] = df.apply(assign_chrom_attributes, axis=1)

    # ==========================================
    # 2. 
    # ==========================================
    print(f"[*]  (Min AF = {args.min_af})...")
    
    target_col = 'sv_ac_sum'
    #  Top 1% 
    cutoff = df[target_col].quantile(0.99)
    train_df = df[df[target_col] <= cutoff].copy()
    
    dynamic_min_ac = df['hap_count'] * args.min_af
    model_failed = False
    
    try:
        # 
        formula = f"{target_col} ~ gc + gc_sq + map + C(chrom_type)"
        model = smf.negativebinomial(formula=formula, data=train_df).fit(maxiter=50, method='newton', disp=False)
        
        # 
        df['expected'] = model.predict(df)
        
        #  P-value
        alpha_fixed = 0.5
        n_param = 1 / alpha_fixed
        p_param = n_param / (n_param + df['expected'])
        df['p_value'] = nbinom.sf(df[target_col] - 1, n_param, p_param)
        
        #  O/E Ratio
        df['oe_ratio'] = df[target_col] / (df['expected'] + 1e-9) 
        
    except Exception as e:
        print(f"    [!] :  ({type(e).__name__})，...")
        model_failed = True

    # ==========================================
    # 3. 
    # ==========================================
    if not model_failed:
        # ：p < 0.01  O/E > 2 
        hotspot_mask = (df['p_value'] < 0.01) & (df['oe_ratio'] > 2.0) & (df[target_col] >= dynamic_min_ac)
    else:
        # ： ( INV)
        non_zero_df = df[df[target_col] > 0]
        if len(non_zero_df) > 10:
            hard_thresh = min(non_zero_df[target_col].quantile(0.75), 12) 
        else:
            hard_thresh = 1 
        
        print(f"    [*] :  {hard_thresh:.1f} 。")
        df['expected'] = df[target_col].mean()
        df['p_value'] = 1.0
        df['oe_ratio'] = df[target_col] / (df['expected'] + 1e-9)
        hotspot_mask = (df[target_col] >= hard_thresh) & (df[target_col] >= dynamic_min_ac)

    # 
    df['is_hot'] = hotspot_mask
    hotspots_df = df[df['is_hot']].copy()
    
    #  ( BED )
    output_columns = ['chrom', 'start', 'end', 'sv_ac_sum', 'expected', 'oe_ratio', 'p_value']
    hotspots_bed = hotspots_df[output_columns]
    
    hotspots_bed.to_csv(args.output, sep='\t', index=False, header=False)
    
    print(f"[√] ！ {len(hotspots_bed)} 。")
    print(f"[√] : {args.output}\n")

if __name__ == "__main__":
    main()