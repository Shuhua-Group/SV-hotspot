#!/bin/bash


# DEL


echo "1. ， DEL ..."
awk '{print $1"\t"$2"\t"$3}' sv_del.no_telo-cenSat-Haps.bed | \
sort -k1,1 -k2,2n | uniq | \
awk '{
    sv_id = "DEL_"$1"_"$2"_"$3
    print $1"\t"$2"\t"$3"\t"sv_id
}' > unique_DELs.bed

echo "2. ， 20kb ()  100kb ()  BED..."
# 20kb  ( 10kb， start < 0)
awk '{
    start = $2 - 10000; if(start < 0) start = 0
    end = $3 + 10000
    print $1"\t"start"\t"end"\t"$4
}' unique_DELs.bed > DEL_20kb_windows.bed

# 100kb  ( 50kb，)
awk '{
    start = $2 - 50000; if(start < 0) start = 0
    end = $3 + 50000
    print $1"\t"start"\t"end"\t"$4
}' unique_DELs.bed > DEL_100kb_windows.bed

echo "3.  ()..."
awk '{
    sv_id = "DEL_"$1"_"$2"_"$3
    print sv_id"\t"$4
}' sv_del.no_telo-cenSat-Haps.bed > DEL_haplotype_mapping.txt

echo "！。"



#  126Sample_pure_snps.vcf.gz  .tbi 
echo " 20kb  SNP ..."
bcftools view -R DEL_20kb_windows.bed 126Sample_pure_snps.vcf.gz -O z -o DEL_20kb_targeted.vcf.gz
tabix -p vcf DEL_20kb_targeted.vcf.gz

echo " 100kb  SNP ..."
bcftools view -R DEL_100kb_windows.bed 126Sample_pure_snps.vcf.gz -O z -o DEL_100kb_targeted.vcf.gz
tabix -p vcf DEL_100kb_targeted.vcf.gz


# INS


echo "1. ， INS ..."
awk '{print $1"\t"$2"\t"$3"\t"$4}' sv_ins.no_telo-cenSat-IDs.Haps.bed | \
sort -k1,1 -k2,2n | uniq | \
awk '{
    print $1"\t"$2"\t"$3"\t"$4
}' > unique_INSs.bed

echo "2. ， 20kb ()  100kb ()  BED..."
# 20kb  ( 10kb， start < 0)
awk '{
    start = $2 - 10000; if(start < 0) start = 0
    end = $3 + 10000
    print $1"\t"start"\t"end"\t"$4
}' unique_INSs.bed > INS_20kb_windows.bed

# 100kb  ( 50kb，)
awk '{
    start = $2 - 50000; if(start < 0) start = 0
    end = $3 + 50000
    print $1"\t"start"\t"end"\t"$4
}' unique_INSs.bed > INS_100kb_windows.bed

echo "3.  ()..."
awk '{
    print $4"\t"$5
}' sv_ins.no_telo-cenSat-IDs.Haps.bed > INS_haplotype_mapping.txt

echo "！。"



#  126Sample_pure_snps.vcf.gz  .tbi 
echo " 20kb  SNP ..."
bcftools view -R INS_20kb_windows.bed 126Sample_pure_snps.vcf.gz -O z -o INS_20kb_targeted.vcf.gz
tabix -p vcf INS_20kb_targeted.vcf.gz

echo " 100kb  SNP ..."
bcftools view -R INS_100kb_windows.bed 126Sample_pure_snps.vcf.gz -O z -o INS_100kb_targeted.vcf.gz
tabix -p vcf INS_100kb_targeted.vcf.gz
