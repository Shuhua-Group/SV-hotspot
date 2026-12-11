#!/bin/bash

wd=${DATA_DIR}/PATH

cd $wd

bcftools query -f '>%ID\n%REF\n' ../02.bed/sv_del.AC.AF.vcf.gz.no_telo-cenSat.vcf.gz > ./sv_del.AC.AF.no_telo-cenSat.fa
bcftools query -f '>%ID\n%ALT\n' ../02.bed/sv_ins.AC.AF.vcf.gz.no_telo-cenSat.vcf.gz > ./sv_ins.AC.AF.no_telo-cenSat.fa
samtools faidx sv_del.AC.AF.no_telo-cenSat.fa
samtools faidx sv_ins.AC.AF.no_telo-cenSat.fa


cut -f1 sv_del.AC.AF.no_telo-cenSat.fa.fai | xargs -I {} -P 24 bash -c '
    id="{}"
    mkdir -p repeatmasker/"$id"
    samtools faidx sv_del.AC.AF.no_telo-cenSat.fa "$id" > repeatmasker/"$id"/"$id".fa
'


cut -f1 sv_ins.AC.AF.no_telo-cenSat.fa.fai | xargs -I {} -P 24 bash -c '
    id="{}"
    mkdir -p repeatmasker/"$id"
    samtools faidx sv_ins.AC.AF.no_telo-cenSat.fa "$id" > repeatmasker/"$id"/"$id".alt.fa
'

#  RepeatMasker


cut -f1 sv_del.AC.AF.no_telo-cenSat.fa.fai|tail -30000|head -10000 | xargs -I {} -P 24 bash -c '
    id="{}"
    RepeatMasker \
        -e rmblast -species "human" -pa 1 -poly -a -dir \
        repeatmasker/"$id"/ \
        repeatmasker/"$id"/"$id".fa
'


cut -f1 sv_ins.AC.AF.no_telo-cenSat.fa.fai |tail -30000|head -10000 | xargs -I {} -P 24 bash -c '
    id="{}"
    RepeatMasker \
        -e rmblast -species "human" -pa 1 -poly -a -dir \
        repeatmasker/"$id"/ \
        repeatmasker/"$id"/"$id".alt.fa
'

#  RepeatMasker 

# =========================================================================================
# 1.  DEL  RepeatMasker 
# =========================================================================================
echo -e "SV_ID\tTotal_Length\tG_C_Content\tSINE_prop\tLINE_prop\tLTR_prop\tDNA_prop\tSimple_repeat_prop\tLow_complexity_prop" > Sum.repeatmasker.del.tbl

cat sv_del.AC.AF.no_telo-cenSat.fa.fai |tail -20000| while read -r line; do
    id=$(echo "$line" | cut -f1)
    tbl_file="repeatmasker/${id}/${id}.fa.tbl"
    
    if [ -f "$tbl_file" ]; then
        #  awk  RepeatMasker 
        metrics=$(awk '
            /total length:/ {tot=$3}
            /GC content:/ {gc=$3}
            /SINEs/ {sine=$3}
            /LINEs/ {line=$3}
            /LTR elements/ {ltr=$3}
            /DNA transposons/ {dna=$3}
            /Simple repeats/ {simple=$3}
            /Low complexity/ {low=$3}
            END {
                # ：
                print tot"\t"gc"\t"(sine?sine:0)"\t"(line?line:0)"\t"(ltr?ltr:0)"\t"(dna?dna:0)"\t"(simple?simple:0)"\t"(low?low:0)
            }
        ' "$tbl_file")
        
        echo -e "${id}\t${metrics}" >> Sum.repeatmasker.del.tbl
    fi
done

print "DEL : Sum.repeatmasker.del.tbl"


# =========================================================================================
# 2.  INS  RepeatMasker  ( .alt )
# =========================================================================================
echo -e "SV_ID\tTotal_Length\tG_C_Content\tSINE_prop\tLINE_prop\tLTR_prop\tDNA_prop\tSimple_repeat_prop\tLow_complexity_prop" > Sum.repeatmasker.ins.tbl

cat sv_ins.AC.AF.no_telo-cenSat.fa.fai | while read -r line; do
    id=$(echo "$line" | cut -f1)
    tbl_file="repeatmasker/${id}/${id}.alt.fa.tbl" #  .alt.fa.tbl 
    
    if [ -f "$tbl_file" ]; then
        metrics=$(awk '
            /total length:/ {tot=$3}
            /GC content:/ {gc=$3}
            /SINEs/ {sine=$3}
            /LINEs/ {line=$3}
            /LTR elements/ {ltr=$3}
            /DNA transposons/ {dna=$3}
            /Simple repeats/ {simple=$3}
            /Low complexity/ {low=$3}
            END {
                print tot"\t"gc"\t"(sine?sine:0)"\t"(line?line:0)"\t"(ltr?ltr:0)"\t"(dna?dna:0)"\t"(simple?simple:0)"\t"(low?low:0)
            }
        ' "$tbl_file")
        
        echo -e "${id}\t${metrics}" >> Sum.repeatmasker.ins.tbl
    fi
done

print "INS : Sum.repeatmasker.ins.tbl"

