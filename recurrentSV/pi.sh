#!/bin/bash

wd="${DATA_DIR}/PATH"
cd $wd


# 1.  vcftools  100kb  pi 
vcftools --gzvcf ${DATA_DIR}/PATH \
         --window-pi 100000 \
         --out 126Sample_pure_snps_Dipcall_pi_100kb


# vcftools --gzvcf ${DATA_DIR}/PATH \
#          --window-pi 1000000 \
#          --out 126Sample_pure_snps_Dipcall_pi_1mb

# 2.  vcftools  BED  R 
#  1-based  0-based  BED， N_VARIANTS 
awk -v OFS="\t" 'NR>1 {print $1, $2-1, $3, $5}' 126Sample_pure_snps_Dipcall_pi_100kb.windowed.pi | sed 's/^chr//'> 126Sample_pure_snps_Dipcall_pi_100kb.bed

echo " pi ！"


# 1.  Recurrent DEL
#  -F"\t" ， Recurrent
awk -F"\t" -v OFS="\t" 'NR>1 && $13 ~ /High_Confidence_Recurrent/ {print $2, $3, $4, $1}' Recurrent_DEL_Results_Final/Recurrent_SV_Summary.tsv \
> recurrent_del.bed
sed -i "s/^chr//g" recurrent_del.bed

# 2.  Recurrent INS
awk -F"\t" -v OFS="\t" 'NR>1 && $13 ~ /High_Confidence_Recurrent/ {print $2, $3, $4, $1}' Recurrent_INS_Plots_Final/Recurrent_INS_Summary.tsv \
> recurrent_ins.bed
sed -i "s/^chr//g" recurrent_ins.bed

echo "Recurrent SV ！"

# 2.  DEL  1Mb  ( overlaid)
#  bedtools makewindows  CHM13  1Mb ， DEL 
# 1.  Pi  ( label，: chr, start, end, Value)
#  vcftools  126Sample_pure_snps.windowed.pi
awk -v OFS="\t" 'BEGIN{print "Chr\tStart\tEnd\tValue"} NR>1 {print $1, $2-1, $3, $5}' 126Sample_pure_snps_Dipcall_pi_100kb.windowed.pi | sed 's/^chr//' > pi_merge.bed

# 2.  DEL  1Mb  ( overlaid)
#  bedtools makewindows  CHM13  1Mb ， DEL 
bedtools makewindows -g CHM13v2.chrom.sizes.txt2 -w 1000000 > chm13_1mb.bed


bedtools coverage -a chm13_1mb.bed -b recurrent_del.bed -counts | \
awk -v OFS="\t" 'BEGIN{print "Chr\tStart\tEnd\tValue"} {print $1, $2, $3, $4}' | sed 's/^chr//' > del_overlaid.bed

# 3.  INS  1Mb  ( overlaid)
bedtools coverage -a chm13_1mb.bed -b recurrent_ins.bed -counts | \
awk -v OFS="\t" 'BEGIN{print "Chr\tStart\tEnd\tValue"} {print $1, $2, $3, $4}' | sed 's/^chr//' > ins_overlaid.bed


# ：Chr, Start, End, Pi, DEL_Count
bedtools coverage -a 126Sample_pure_snps_Dipcall_pi_100kb.bed -b recurrent_del.bed -counts > Pi_vs_DEL_100kb.tsv

# ：Chr, Start, End, Pi, INS_Count
bedtools coverage -a 126Sample_pure_snps_Dipcall_pi_100kb.bed -b recurrent_ins.bed -counts > Pi_vs_INS_100kb.tsv
