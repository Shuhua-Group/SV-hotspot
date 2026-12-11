#!/bin/bash


wd="${DATA_DIR}/PATH"
samplelist="${DATA_DIR}/PATH"


for svtype in ins; do
    echo $svtype
    cd $wd/$svtype
    for bed in `ls */results/variant/sampleset/svimasm/CPC_HPRC_KGP/all/all/bed/sv_${svtype}.bed.gz|grep -v 6|grep -v 8`;do
        outvcf=${bed%.bed.gz}.vcf
        if [ ! -f ${outvcf}.gz ]; then
        python bed2vcf.py $bed $samplelist $svtype $outvcf
        bgzip ${outvcf}
        tabix -f ${outvcf}.gz
        python rmdup.py --vcf_path ${outvcf}.gz
        fi
    done
done

# vcfvariant
for t1 in 0.5 0.7 0.9;do
for t2 in 0.5 0.7 0.9;do
for t3 in 0.5 0.7 0.9;do
for t4 in 0.5 0.7 0.9;do
num=$(bcftools index -n ${t1}_${t2}_${t3}_${t4}/results/variant/sampleset/svimasm/CPC_HPRC_KGP/all/all/bed/sv_ins_mergedup.vcf.gz)
echo -e "${t1}_${t2}_${t3}_${t4}\t${num}"
done
done
done
done
