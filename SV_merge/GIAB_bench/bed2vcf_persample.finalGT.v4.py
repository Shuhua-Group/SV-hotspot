"""
v1，recall，v2
v2，Recall，Precision
v3
v4：

：
1） SVIM
2） GT ：SVIM ， SVIMPAVGT
3） SVIM，SVIM，PAV

"""

import pandas as pd
import gzip
import csv
import sys
import os
from multiprocessing import Pool

#  CSV 
csv.field_size_limit(10000000)

def get_seq_dict(vcf_path, chrom):
    """
     REF/ALT 
    """
    seq_dict = {}
    if not os.path.exists(vcf_path):
        return seq_dict
    print(f"Indexing sequences for {chrom} from {os.path.basename(vcf_path)}...")
    #  bcftools query 
    cmd = f"bcftools query -r {chrom} -f '%ID\\t%POS\\t%SVTYPE\\t%SVLEN\\t%REF\\t%ALT\\t[%GT]\\n' {vcf_path}"
    with os.popen(cmd) as f:
        for line in f:
            cols = line.strip().split('\t')
            if len(cols) < 7: continue
            vid, pos, svtype, svlen, ref, alt, gt_str = cols
            # NotFound
            try:
                svlen = abs(int(svlen))
            except:
                svlen = "NotFound"
            #  ID  -- 
            seq_dict[vid] = (ref, alt, gt_str)
            seq_dict[f"{pos}_{svtype}_{svlen}"] = (ref, alt, gt_str)
    return seq_dict


def process_chromosome(args):
    """
    ： VCF， INFO  GT
    """
    chrom, input_bed, sample_id, pav_vcf, svim_h1, svim_h2, pbsv_vcf, sniffles_vcf, output_dir = args
    # 
    pav_seqs = get_seq_dict(pav_vcf, chrom)
    h1_seqs = get_seq_dict(svim_h1, chrom)
    h2_seqs = get_seq_dict(svim_h2, chrom)
    pbsv_seqs = get_seq_dict(pbsv_vcf, chrom)
    sniffles_seqs = get_seq_dict(sniffles_vcf, chrom)
    tmp_out = os.path.join(output_dir, f"tmp_{chrom}_{sample_id}.vcf")
    with gzip.open(input_bed, 'rt') as f, open(tmp_out, 'w') as outf:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            if row['#CHROM'] != chrom: continue
            callerset = set(row['CALLERSET_LIST'].split(','))
            caller_to_id = dict(zip(row['CALLERSET_LIST'].split(','), row['CALLERSET_VARIANTS'].split(',')))
            # 
            has_pav = f'PAV_{sample_id}' in callerset
            has_svim1 = f'SVIMASM1_{sample_id}' in callerset
            has_svim2 = f'SVIMASM2_{sample_id}' in callerset
            has_pbsv = 'PBSVHIFI' in callerset
            has_sniffles = 'Sniffles' in callerset
            # 
            if not (has_svim1 or has_svim2):
                # SVIM，
                support_count = sum([has_pav, has_pbsv, has_sniffles])
                if support_count < 2:
                    continue
            # --- GT  ---
            # PAVSVIMASM，GT，PBSVSnifflesGT
            # SVIM  GT 
            svim_gt_val = "./."
            if has_svim1 and has_svim2: svim_gt_val = "1|1"
            elif has_svim1: svim_gt_val = "1|0"
            elif has_svim2: svim_gt_val = "0|1"
            # PAV  GT 
            pav_gt_val = row['GT'] if has_pav else "./."
            # ，PBSVSnifflesVCF
            # SVIM/PAV，PBSVSniffles
            # 
            # SnifflesPBSV，GTSniffles
            # SnifflesDELREFALT，
            # pbsv_gt_val = "./."
            # if has_pbsv: pbsv_gt_val = row['GT']
            # sniffles_gt_val = "./."   
            # if has_sniffles: sniffles_gt_val = row['GT']
            # ---  ---
            ref, alt,final_gt = "N", ".", "./."
            sniffles_gt_val = "./."
            pbsv_gt_val = "./."
            if has_pbsv:
                curr_id=caller_to_id['PBSVHIFI']
                # curr_chr=curr_id.split('-')[0]
                curr_pos=curr_id.split('-')[1]
                curr_svtype=curr_id.split('-')[2]
                curr_svlen=abs(int(curr_id.split('-')[3].split('.')[0]))
                res = pbsv_seqs.get(f"{curr_pos}_{curr_svtype}_{curr_svlen}")
                if not res: # 1bp 
                    for offset in [-1, 1]:
                        res = pbsv_seqs.get(f"{int(curr_pos) + offset}_{curr_svtype}_{curr_svlen}")
                        if res: break
                if res:
                    print(f"Found PBSV match for {chrom}:{curr_pos} with SVTYPE={curr_svtype} and SVLEN={curr_svlen}")
                    ref, alt, gt_str = res
                    print(f"PBSV GT for {chrom}:{curr_pos} is {gt_str}")
                    pbsv_gt_val = gt_str
            if has_sniffles:
                # Sniffles，Sniffles
                curr_id=caller_to_id['Sniffles']
                # curr_chr=curr_id.split('-')[0]
                curr_pos=curr_id.split('-')[1]
                curr_svtype=curr_id.split('-')[2]
                curr_svlen=abs(int(curr_id.split('-')[3].split('.')[0])) 
                res = sniffles_seqs.get(f"{curr_pos}_{curr_svtype}_{curr_svlen}")
                if not res: # 1bp 
                    for offset in [-1, 1]:
                        res = sniffles_seqs.get(f"{int(curr_pos) + offset}_{curr_svtype}_{curr_svlen}")
                        if res: break
                if res:
                    ref, alt, gt_str = res
                    sniffles_gt_val = gt_str
            if has_pav:
                ref, alt, gt_str = pav_seqs.get(caller_to_id[f'PAV_{sample_id}'])
            if has_svim1 or has_svim2:
                target_dict = h1_seqs if has_svim1 else h2_seqs
                curr_id=caller_to_id[f'SVIMASM1_{sample_id}'] if has_svim1 else caller_to_id[f'SVIMASM2_{sample_id}']
                # curr_chr=curr_id.split('-')[0]
                curr_pos=curr_id.split('-')[1]
                curr_svtype=curr_id.split('-')[2]
                curr_svlen=abs(int(curr_id.split('-')[3].split('.')[0]))
                search_key = f"{curr_pos}_{curr_svtype}_{curr_svlen}"
                res = target_dict.get(search_key)
                if not res: # 1bp 
                    for offset in [-1, 1]:
                        res = target_dict.get(f"{int(curr_pos) + offset}_{curr_svtype}_{curr_svlen}",("N", ".", "./."))
                        if res: break
                if res:
                    ref, alt, gt_str = res
            # --- INFO  ---
            #  INFO  GT
            if has_svim1 or has_svim2:
                final_gt = svim_gt_val
            elif has_pav:
                final_gt = pav_gt_val
            elif has_sniffles:
                final_gt = sniffles_gt_val
            elif has_pbsv:
                final_gt = pbsv_gt_val
            #  GT （PAV）
            info = f"SVTYPE={row['SVTYPE']};SVLEN={row['SVLEN']};END={row['END']};PAVGT={pav_gt_val};SVIMGT={svim_gt_val};SnifflesGT={sniffles_gt_val};PBSVGT={pbsv_gt_val}"
            outf.write(f"{chrom}\t{row['POS']}\t{row['ID']}\t{ref}\t{alt}\t.\tPASS\t{info}\tGT\t{final_gt}\n")
    return tmp_out

def main():
    if len(sys.argv) < 4:
        print("Usage: python script.py <input_bed> <sample_id> <output_vcf>")
        sys.exit(1)
    input_bed, sample_id, output_vcf = sys.argv[1:4]
    pav_vcf = f"${DATA_DIR}/PATH"
    svim_h1 = f"${DATA_DIR}/PATH"
    svim_h2 = f"${DATA_DIR}/PATH"
    pbsv_vcf = f"${DATA_DIR}/PATH"
    sniffles_vcf = f"${DATA_DIR}/PATH"
    chroms = list("chr" + str(i) for i in range(1, 23)) + ['chrX', 'chrY']
    output_dir = "tmp_splits"
    os.makedirs(output_dir, exist_ok=True)
    tasks = [(c, input_bed, sample_id, pav_vcf, svim_h1, svim_h2, pbsv_vcf, sniffles_vcf,output_dir) for c in chroms]
    with Pool(processes=24) as pool:
        vcf_parts = pool.map(process_chromosome, tasks)
    with open(output_vcf, 'wt') as f:
        f.write('##fileformat=VCFv4.2\n')
        f.write('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of SV">\n')
        f.write('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of SV">\n')
        f.write('##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n')
        #  INFO Header 
        f.write('##INFO=<ID=PAVGT,Number=1,Type=String,Description="Genotype from PAV">\n')
        f.write('##INFO=<ID=SVIMGT,Number=1,Type=String,Description="Genotype from SVIM-asm">\n')
        f.write('##INFO=<ID=SnifflesGT,Number=1,Type=String,Description="Genotype from Sniffles2">\n')
        f.write('##INFO=<ID=PBSVGT,Number=1,Type=String,Description="Genotype from PBSV">\n')
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n")
        for part in vcf_parts:
            if os.path.exists(part):
                with open(part, 'r') as p:
                    f.write(p.read())
                os.remove(part)
    if os.path.exists(output_dir) and not os.listdir(output_dir):
        os.rmdir(output_dir)
    print(f"Success. VCF generated at: {output_vcf}")

if __name__ == "__main__":
    main()