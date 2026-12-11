#!/bin/bash
DIPCALL_DIR="${DATA_DIR}/PATH"
REF_FA="chm13v2.0.fa"
bamdir="${DATA_DIR}/PATH"
fadir="${DATA_DIR}/PATH"
femalelist="${DATA_DIR}/PATH"
malelist="${DATA_DIR}/PATH"
chm13PAR="${DATA_DIR}/PATH"


wd="${DATA_DIR}/PATH"

cd $wd

# for female
for i in $(cat $femalelist)
do
fa1="$fadir/${i}_1.fa"
fa2="$fadir/${i}_2.fa"
outdir="$wd/$i"
mkdir -p $outdir
$DIPCALL_DIR/run-dipcall $i $REF_FA \
$fa1 $fa2 > $outdir/$i.mak

make -j2 -f $outdir/$i.mak
done  

# or for male
for i in $(cat $malelist)
do
fa1="$fadir/${i}_1.fa"
fa2="$fadir/${i}_2.fa"
outdir="$wd/$i"
mkdir -p $outdir
$DIPCALL_DIR/run-dipcall -x $chm13PAR $i \
$REF_FA \
$fa1 $fa2 > $outdir/$i.mak
make -j2 -f $outdir/$i.mak
done  



#  VCF
mkdir -p reheadered_vcfs

#  dip.vcf.gz 
for vcf in `ls */*dip.vcf.gz`; do
    #  ( RY07.dip.vcf.gz  RY07)
    sample_name=$(basename $vcf | cut -d'.' -f1)
    echo "Processing $sample_name ..."
    # 
    echo $sample_name > temp_name.txt
    #  VCF 
    bcftools reheader -s temp_name.txt -o reheadered_vcfs/${sample_name}.reheader.vcf.gz $vcf
    #  ()
    tabix -p vcf reheadered_vcfs/${sample_name}.reheader.vcf.gz
done

# 
rm temp_name.txt


cd reheadered_vcfs

# 1. ，
ls *.reheader.vcf.gz > vcf_list.txt

echo "..."

# 2.  24  (CHM13/GRCh38  chr1  chr22, chrX, chrY)
CHRS=$(seq 1 22 | sed 's/^/chr/')
CHRS="$CHRS chrX chrY"

# 3.  (&)
for chr in $CHRS; do
    echo "Submitting merge job for $chr ..."
    #  -r ，-l 
    bcftools merge -l vcf_list.txt -r $chr -O z -o tmp_merged_${chr}.vcf.gz &
done

# 4. wait ！， & 
echo " 24 ，..."
wait
echo "！"

# 5.  ( chr1, chr2... ， concat )
concat_list=""
for chr in $CHRS; do
    #  VCF ，
    tabix -p vcf tmp_merged_${chr}.vcf.gz
    concat_list="$concat_list tmp_merged_${chr}.vcf.gz"
done

# 6.  VCF 
echo " VCF..."
bcftools concat $concat_list -O z -o 126Sample_all_raw.vcf.gz

# 
tabix -p vcf 126Sample_all_raw.vcf.gz

# 7. () 
# rm tmp_merged_chr*.vcf.gz* vcf_list.txt

echo "！126Sample_all_raw.vcf.gz ！"


# 2. ： (-m2 -M2)、 SNP (-v snps)
# ： -g ^miss，，
# ，， SV 。
echo "Filtering pure bi-allelic SNPs..."
bcftools view -m2 -M2 -v snps 126Sample_all_raw.vcf.gz -O z -o 126Sample_pure_snps.vcf.gz

# 3.  VCF 
tabix -p vcf 126Sample_pure_snps.vcf.gz

echo " SNP ！：126Sample_pure_snps.vcf.gz"
