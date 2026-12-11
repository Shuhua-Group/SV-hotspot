import os
import collections
import gzip
import argparse

def merge_gt_hap_aware(gt_list):
    """ (: 1 > 0 > .)"""
    left_vals = []
    right_vals = []
    for gt in gt_list:
        # 
        sep = "|" if "|" in gt else ("/" if "/" in gt else None)
        if not sep or "./." in gt:
            continue
        parts = gt.split(sep)
        left_vals.append(parts[0])
        right_vals.append(parts[1])
    
    def get_best(vals):
        if "1" in vals: return "1"
        if "0" in vals: return "0"
        return "."
    
    if not left_vals: return "./."
    #  | （ phasing ）
    return f"{get_best(left_vals)}|{get_best(right_vals)}"

def process_vcf_and_deduplicate(vcf_path, out_dir):
    report_file = os.path.join(out_dir, "duplicated_variants_report.txt")
    temp_vcf = os.path.join(out_dir, "temp_merged.vcf")
    cleaned_vcf = os.path.join(out_dir, os.path.basename(vcf_path).replace(".vcf.gz", "_mergedup.vcf.gz"))
    
    # 1.  Header  
    header = []
    samples = []
    with os.popen(f"bcftools view -h {vcf_path}") as f:
        header = f.readlines()
        # ，
        if header:
            samples = header[-1].strip().split('\t')[9:]
    
    num_samples = len(samples)
    print(f"Detected {num_samples} samples.")

    chrom_list = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]

    with open(temp_vcf, "w") as out_vcf:
        out_vcf.writelines(header)
        
        for chrom in chrom_list:
            print(f"Processing {chrom}...")
            key_to_rows = collections.defaultdict(list)
            
            #  query 
            cmd = f"bcftools query -r {chrom} -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t%INFO\\t%FORMAT[\\t%GT]\\n' {vcf_path}"
            
            with os.popen(cmd) as f:
                for line in f:
                    cols = line.strip().split('\t')
                    if len(cols) < 9: continue
                    
                    #  SVLEN
                    try:
                        svlen_part = [x for x in cols[7].split(';') if x.startswith('SVLEN=')]
                        svlen = abs(int(float(svlen_part[0].split('=')[1]))) if svlen_part else "NA"
                    except:
                        svlen = "NA"
                    
                    #  Key
                    key = f"{cols[0]}_{cols[1]}_{cols[3]}_{cols[4]}_{svlen}"
                    key_to_rows[key].append(cols)

            # 2. 
            for key, rows in key_to_rows.items():
                if len(rows) > 1:
                    #  ID
                    final_id = rows[0][2].split('.')[0] 
                    
                    #  GT
                    merged_gts = []
                    for i in range(num_samples):
                        #  9 
                        idx = 9 + i
                        sample_gt = merge_gt_hap_aware([r[idx] for r in rows])
                        merged_gts.append(sample_gt)
                    
                    res_line = rows[0][:2] + [final_id] + rows[0][3:9] + merged_gts
                    out_vcf.write("\t".join(res_line) + "\n")
                else:
                    # ，
                    out_vcf.write("\t".join(rows[0]) + "\n")

    # 3. 
    os.system(f"bgzip -f {temp_vcf}")
    os.system(f"mv {temp_vcf}.gz {cleaned_vcf}")
    os.system(f"tabix -p vcf {cleaned_vcf}")
    print(f"Success! Cleaned VCF: {cleaned_vcf}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge and deduplicate VCFs.")
    parser.add_argument("--vcf_path", type=str, required=True, help="Path to the VCF file.")
    args = parser.parse_args()
    outdir = os.path.dirname(args.vcf_path) or "."
    process_vcf_and_deduplicate(args.vcf_path, outdir)