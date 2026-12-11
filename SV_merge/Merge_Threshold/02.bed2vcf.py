"""
126bedvcf
"""

import pandas as pd
import gzip
import csv
import sys
import os
from multiprocessing import Pool


csv.field_size_limit(sys.maxsize)

# vcfGT
def get_seq_dict(vcf_path, chrom):
    """
     REF/ALT 
    """
    seq_dict = {}
    if not os.path.exists(vcf_path):
        return seq_dict
    print(f"Indexing sequences for {chrom} from {os.path.basename(vcf_path)}...")
    #  bcftools query 
    cmd = f"bcftools query -r {chrom} -f '%ID\\t%POS\\t%SVTYPE\\t%SVLEN\\t[%GT]\\n' {vcf_path}"
    with os.popen(cmd) as f:
        for line in f:
            cols = line.strip().split('\t')
            if len(cols) < 5: continue
            vid, pos, svtype, svlen, gt_str = cols
            # NotFound
            try:
                svlen = abs(int(svlen))
            except:
                svlen = "NotFound"
            #  ID  -- 
            # seq_dict[vid] = (gt_str)
            seq_dict[f"{pos}_{svtype}_{svlen}"] = (gt_str)
    return seq_dict


def process_chromosome(args):
    """
    ： VCF， INFO  GT
    """
    chrom, input_bed, sample_list, svtype, output_dir = args
    # 
    all_seqs = {}
    for sample in sample_list:
        vcfpath = f"${DATA_DIR}/PATH"
        seq_dict = get_seq_dict(vcfpath, chrom)
        all_seqs[sample] = seq_dict
    with gzip.open(input_bed, 'rt') as f, open(f"{output_dir}/{chrom}.bed2vcf.vcf", 'w') as outf:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            if row['#CHROM'] != chrom: continue
            sampleset = set(row['MERGE_SAMPLES'].split(','))
            sample_to_id = dict(zip(row['MERGE_SAMPLES'].split(','), row['MERGE_VARIANTS'].split(',')))
            all_gt = {}
            for sample in sample_list:
                if sample in sampleset:
                    variant_id = sample_to_id[sample]
                    pos=variant_id.split('-')[1]
                    svtype=variant_id.split('-')[2]
                    svlen=variant_id.split('-')[3].split(".")[0]
                    try:
                        svlen=abs(int(svlen))
                    except:
                        svlen="NotFound"
                    query_key=f"{pos}_{svtype}_{svlen}"
                    seq_dict = all_seqs[sample]
                    gt = seq_dict.get(query_key, "./.")
                    # pos1bp
                    if gt == "./.":
                        gt = seq_dict.get(f"{int(pos)-1}_{svtype}_{svlen}", "./.")
                        if gt == "./.":
                            gt = seq_dict.get(f"{int(pos)+1}_{svtype}_{svlen}", "./.")
                    if gt == "./.":
                        print(f"Warning: {query_key} has no GT for in {vcfpath}")
                    all_gt[sample] = gt
                else:
                    all_gt[sample] = "./."
            chr=row['#CHROM']
            pos=row['POS']
            id=row['ID']
            ref=row['VCF_REF']
            alt=row['VCF_ALT']
            qual=row['QUAL']
            filter=row['FILTER']
            svtype=row['SVTYPE']
            svlen=row['SVLEN']
            end=row['END']
            info = f"SVTYPE={svtype};SVLEN={svlen};END={end}"
            #  join 
            gts_string = '\t'.join(all_gt.values())
            #  f-string 
            outstring = f"{chr}\t{pos}\t{id}\t{ref}\t{alt}\t{qual}\t{filter}\t{info}\tGT\t{gts_string}\n"
            outf.write(outstring)
        return f"{output_dir}/{chrom}.bed2vcf.vcf"
            

def main():
    if len(sys.argv) < 5:
        print("Usage: python script.py <input_bed> <samplelist> <svtype> <output_vcf>")
        sys.exit(1)
    input_bed, samplelist, svtype, output_vcf = sys.argv[1:5]
    sample_list = []
    with open(samplelist, 'r') as f:
        for line in f:
            sample_list.append(line.strip())
    samplestring='\t'.join(sample_list)
    chroms = list("chr" + str(i) for i in range(1, 23)) + ['chrX', 'chrY']
    output_dir = os.path.dirname(output_vcf)
    os.makedirs(output_dir, exist_ok=True)
    tasks = [(c, input_bed, sample_list, svtype,output_dir) for c in chroms]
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
        f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samplestring}\n")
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