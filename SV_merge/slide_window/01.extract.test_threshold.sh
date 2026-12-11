#!/bin/bash

wd="${DATA_DIR}/PATH"

mkdir -p $wd
cd $wd

beddir="${DATA_DIR}/PATH"

# ，
telo="${DATA_DIR}/PATH"
cenSat="${DATA_DIR}/PATH"

for svtype in del ;do
for threshold1 in 0.5 0.7 0.9;do
for threshold2 in 0.5 0.7 0.9;do
for threshold3 in 0.5 0.7 0.9;do
mkdir -p $wd/${svtype}
vcf="${beddir}/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8/results/variant/sampleset/svimasm/CPC_HPRC_KGP/all/all/bed/sv_${svtype}_mergedup.vcf.gz"
outvcf=$wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.AC.AF.vcf.gz
# bcftools +fill-tags -Oz -o $outvcf -- $vcf -t AC,AN,AF
# tabix -p vcf $outvcf
# bcftools query -f '%CHROM\t%POS\t%END\t%AC\n' \
# $outvcf > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.AC.bed

# Exculde the telomeres
# bcftools filter -T ^$telo -o $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo.vcf.gz -Oz $outvcf
# bcftools filter -T $telo -o $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.telo.vcf.gz -Oz $outvcf
# # Exclude the centromeres
# bcftools filter -T ^$cenSat -o $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz -Oz $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo.vcf.gz
# bcftools filter -T $cenSat -o $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.cenSat.vcf.gz -Oz $outvcf
# tabix -p vcf $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.telo.vcf.gz
# tabix -p vcf $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.cenSat.vcf.gz
# tabix -p vcf $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz
# # AC
# bcftools query -f '%CHROM\t%POS\t%END\t%AC\n' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.telo.vcf.gz > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.telo-AC.bed
# bcftools query -f '%CHROM\t%POS\t%END\t%AC\n' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.cenSat.vcf.gz > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.cenSat-AC.bed
# bcftools query -f '%CHROM\t%POS\t%END\t%AC\n' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat-AC.bed
# bcftools query -f '[%CHROM\t%POS\t%END\t%SAMPLE\t%GT\n]' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz | \
# awk -F'\t' '$5!="0/0" && $5!="0|0" && $5!="./." && $5!=".|." {print $1"\t"$2"\t"$3"\t"$4}' \
# > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat-Samples.bed

# bcftools query -f '[%CHROM\t%POS\t%END\t%ID\t%SAMPLE\t%GT\n]' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz | \
# awk -F'\t' '{
#     #  /  |  GT
#     split($6, gt, /[\/|]/);
    
#     #  Allele (hap1)
#     if (gt[1] != "" && gt[1] != "." && gt[1] != "0") { 
#         print $1"\t"$2"\t"$3"\t"$4"\t"$5"_hap1" 
#     }
    
#     #  Allele (hap2)
#     if (gt[2] != "" && gt[2] != "." && gt[2] != "0") { 
#         print $1"\t"$2"\t"$3"\t"$4"\t"$5"_hap2" 
#     }
# }' > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat-IDs.Haps.bed
cd $wd/slide_window
# python 02.mask_teloCenSat.test_threshold.py -i $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat-AC.bed -o ${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat-AC_100kb_input.txt
python 04.hotspot.identify.sex_considered.test_threshold.py \
-i ${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat-AC_100kb_input.txt \
-o ${svtype}/${threshold1}_${threshold2}_${threshold3}_0.8.sv_${svtype}_mergedup.no_telo-cenSat-AC_100kb_output.txt

done &
done
done
done



for svtype in ins ;do
for threshold1 in 0.5 0.7 0.9;do
for threshold2 in 0.5 0.7 0.9;do
for threshold3 in 0.5 0.7 0.9;do
for threshold4 in 0.5 0.7 0.9;do
mkdir -p $wd/${svtype}
vcf="${beddir}/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}/results/variant/sampleset/svimasm/CPC_HPRC_KGP/all/all/bed/sv_${svtype}_mergedup.vcf.gz"
outvcf=$wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.AC.AF.vcf.gz
# bcftools +fill-tags -Oz -o $outvcf -- $vcf -t AC,AN,AF
# tabix -p vcf $outvcf
# bcftools query -f '%CHROM\t%POS\t%END\t%AC\n' \
# $outvcf > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.AC.bed

# # Exculde the telomeres
# bcftools filter -T ^$telo -o $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo.vcf.gz -Oz $outvcf
# bcftools filter -T $telo -o $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.telo.vcf.gz -Oz $outvcf
# # Exclude the centromeres
# bcftools filter -T ^$cenSat -o $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz -Oz $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo.vcf.gz
# bcftools filter -T $cenSat -o $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.cenSat.vcf.gz -Oz $outvcf
# tabix -p vcf $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.telo.vcf.gz
# tabix -p vcf $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.cenSat.vcf.gz
# tabix -p vcf $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz
# # AC
# bcftools query -f '%CHROM\t%POS\t%END\t%AC\n' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.telo.vcf.gz > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.telo-AC.bed
# bcftools query -f '%CHROM\t%POS\t%END\t%AC\n' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.cenSat.vcf.gz > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.cenSat-AC.bed
# bcftools query -f '%CHROM\t%POS\t%END\t%AC\n' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat-AC.bed
# bcftools query -f '[%CHROM\t%POS\t%END\t%SAMPLE\t%GT\n]' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz | \
# awk -F'\t' '$5!="0/0" && $5!="0|0" && $5!="./." && $5!=".|." {print $1"\t"$2"\t"$3"\t"$4}' \
# > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat-Samples.bed
# bcftools query -f '[%CHROM\t%POS\t%END\t%ID\t%SAMPLE\t%GT\n]' \
# $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat.vcf.gz | \
# awk -F'\t' '{
#     #  /  |  GT
#     split($6, gt, /[\/|]/);
    
#     #  Allele (hap1)
#     if (gt[1] != "" && gt[1] != "." && gt[1] != "0") { 
#         print $1"\t"$2"\t"$3"\t"$4"\t"$5"_hap1" 
#     }
    
#     #  Allele (hap2)
#     if (gt[2] != "" && gt[2] != "." && gt[2] != "0") { 
#         print $1"\t"$2"\t"$3"\t"$4"\t"$5"_hap2" 
#     }
# }' > $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat-IDs.Haps.bed
cd $wd/slide_window
# python 02.mask_teloCenSat.test_threshold.py -i $wd/${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat-AC.bed -o ${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat-AC_100kb_input.txt
python 04.hotspot.identify.sex_considered.test_threshold.py \
-i ${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat-AC_100kb_input.txt \
-o ${svtype}/${threshold1}_${threshold2}_${threshold3}_${threshold4}.sv_${svtype}_mergedup.no_telo-cenSat-AC_100kb_output.txt
done &
done
done
done
done





