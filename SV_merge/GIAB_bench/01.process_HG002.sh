#!/bin/bash

# HG002DEL/INS

bcftools view -e 'ALT="*"' -Oz -o CHM13v2.0_HG2-T2TQ100-V1.1_stvar_noAltAst.vcf.gz CHM13v2.0_HG2-T2TQ100-V1.1_stvar.vcf.gz

bcftools filter -i 'ILEN > 0' -Oz -o CHM13v2.0_HG2-T2TQ100-V1.1_stvar_noAltAst.ins.vcf.gz CHM13v2.0_HG2-T2TQ100-V1.1_stvar_noAltAst.vcf.gz
bcftools filter -i 'ILEN < 0' -Oz -o CHM13v2.0_HG2-T2TQ100-V1.1_stvar_noAltAst.del.vcf.gz CHM13v2.0_HG2-T2TQ100-V1.1_stvar_noAltAst.vcf.gz

conda activate truvari5_env
# ../persample_4caller/${type}_vcf/HG002_${type}.all_caller.PASS.vcf.gz


for type in del;do
truvari bench \
    -b CHM13v2.0_HG2-T2TQ100-V1.1_stvar_noAltAst.${type}.vcf.gz \
    -c ../persample_4caller/HG002_del.test.v6.vcf.gz \
    -o HG002_${type}_benchmark.PASS \
    --pick ac \
    -r 2000 \
    -C 5000 \
    -f ${DATA_DIR}/PATH \
    --includebed CHM13v2.0_HG2-T2TQ100-V1.1_stvar.benchmark.bed
done
    --passonly \

## Then run truvari refine
truvari refine \
    --recount \
    --use-region-coords \
    --use-original-vcfs \
    --align mafft \
    --reference <reference fasta> \
    <candidate.refine.bed> \
    <output dir>