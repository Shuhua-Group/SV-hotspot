#!/bin/bash

wd="${DATA_DIR}/PATH"
cd $wd
KGP_3202="${DATA_DIR}/PATH"

#  KGP DEL
bcftools filter -i "SVTYPE='DEL'" $KGP_3202 -o 1KGP_3202.Illumina_ensemble_callset.freeze_V1.DEL.vcf.gz
#  KGP INS
bcftools filter -i "SVTYPE='INS'" $KGP_3202 -o 1KGP_3202.Illumina_ensemble_callset.freeze_V1.INS.vcf.gz

# denovo SV
ID_trans="${DATA_DIR}/PATH"
trio_info="603trio.pop.list"

while read -r old_id new_id
do
echo " $old_id -> $new_id"
sed -i "s/$old_id/$new_id/g" $trio_info
done < $ID_trans


# vcf，denovo SV
delvcf="1KGP_3202.Illumina_ensemble_callset.freeze_V1.DEL.vcf.gz"
insvcf="1KGP_3202.Illumina_ensemble_callset.freeze_V1.INS.vcf.gz"

mkdir -p by_trio

for i in `cut -f4 $trio_info|sort|uniq`; do
poptrio=${i}.trio.list
while IFS=$'\t' read -r child pat mat pop; do
# echo -e "$child" > ${pop}_temp.list
# echo -e "$pat" >> ${pop}_temp.list
# echo -e "$mat" >> ${pop}_temp.list
# bcftools view -S ${pop}_temp.list $delvcf -O z -o by_trio/${child}_trio.del.vcf.gz
# bcftools view -S ${pop}_temp.list $insvcf -O z -o by_trio/${child}_trio.ins.vcf.gz

# ==========================================
#  De Novo  (VAF & DP )
# ==========================================
# : [0]=Child, [1]=Pat, [2]=Mat
# 
# :
# 1. : GT[0]="alt" && GT[1]="RR" && GT[2]="RR" && INFO/AC<=2
# 2. : FMT/DP[0]>=15 && FMT/DP[1]>=15 && FMT/DP[2]>=15 ()
# 3.  VAF  (): FMT/AO[1] < 0.1*FMT/DP[1] && FMT/AO[2] < 0.1*FMT/DP[2]
# 4.  VAF  (): FMT/AO[0] > 0.3*FMT/DP[0]
# bcftools view -i 'GT[0]="alt" && GT[1]="RR" && GT[2]="RR" && INFO/AF<=0.05 && FMT/DP[0]>=15 && FMT/DP[1]>=15 && FMT/DP[2]>=15 && (FMT/AO[1:0] < 0.3*FMT/DP[1]) && (FMT/AO[2:0] < 0.3*FMT/DP[2]) && (FMT/AO[0:0] > 0.3*FMT/DP[0])' by_trio/${child}_trio.del.vcf.gz -O z -o by_trio/${child}_denovo_high_conf_VAF.del.vcf.gz
# bcftools view -i 'GT[0]="alt" && GT[1]="RR" && GT[2]="RR" && INFO/AF<=0.05 && FMT/DP[0]>=15 && FMT/DP[1]>=15 && FMT/DP[2]>=15 && (FMT/AO[1:0] < 0.3*FMT/DP[1]) && (FMT/AO[2:0] < 0.3*FMT/DP[2]) && (FMT/AO[0:0] > 0.3*FMT/DP[0])' by_trio/${child}_trio.ins.vcf.gz -O z -o by_trio/${child}_denovo_high_conf_VAF.ins.vcf.gz
# bcftools view -i 'GT[0]="alt" && GT[1]="RR" && GT[2]="RR" && INFO/AF<=0.05' by_trio/${child}_trio.del.vcf.gz -O z -o by_trio/${child}_denovo_high_conf_VAF.del.vcf.gz
# bcftools view -i 'GT[0]="alt" && GT[1]="RR" && GT[2]="RR" && INFO/AF<=0.05' by_trio/${child}_trio.ins.vcf.gz -O z -o by_trio/${child}_denovo_high_conf_VAF.ins.vcf.gz

# # 3. 
# tabix -p vcf by_trio/${child}_denovo_high_conf_VAF.del.vcf.gz
# tabix -p vcf by_trio/${child}_denovo_high_conf_VAF.ins.vcf.gz

# 4. 
# bcftools query -f '%CHROM\t%POS\t%END\n' by_trio/${child}_denovo_high_conf_VAF.del.vcf.gz > by_trio/${child}_denovo_high_conf_VAF.del.bed
bcftools query -f '%CHROM\t%POS\t%END\n' by_trio/${child}_denovo_high_conf_VAF.ins.vcf.gz > by_trio/${child}_denovo_high_conf_VAF.ins.bed
awk '{print $1"\t"$2"\t"($2 + 1)"\t"$4}' by_trio/${child}_denovo_high_conf_VAF.ins.bed > by_trio/${child}_denovo_high_conf_VAF.ins.re.bed

done < $poptrio &
done

#  DEL
cat by_trio/*_denovo_high_conf_VAF.del.bed | sort -k1,1 -k2,2n > KGP602trio_denovo_DEL.bed

#  INS
cat by_trio/*_denovo_high_conf_VAF.ins.re.bed | sort -k1,1 -k2,2n > KGP602trio_denovo_INS.bed
