#!/bin/bash

wd="${DATA_DIR}/PATH"
cd $wd
samplelist=${DATA_DIR}/PATH
vcfdir="${DATA_DIR}/PATH"


# 
# 50% 60% 70% 80% 90% 100%



for svtype in del ins;do

for threshold1 in 0.5 0.6 0.7 0.8 0.9;do
for threshold2 in 0.5 0.6 0.7 0.8 0.9;do
for threshold3 in 0.5 0.6 0.7 0.8 0.9;do
for match in 0.5 0.6 0.7 0.8 0.9;do
currdir=$wd/$svtype/${threshold1}_${threshold2}_${threshold3}_${match}
mkdir -p $currdir/config
# samples.tsv
echo -e "NAME\tSAMPLE\tTYPE\tDATA\tVERSION\tPARAMS\tCOMMENT" > $currdir/config/samples.tsv
for sample in `cat $samplelist`
do
echo -e "svimasm\t${sample}\tsvimasm\t${DATA_DIR}/PATH" >> $currdir/config/samples.tsv
done



config_prefix="{
    \"reference\": \"/share/labdata/POG/refrence/T2T_CHM13.V2.0_GCA_009914755.4_20220403/chm13v2.0.fa\",
    \"ucsc_ref_name\": \"hs1\",
    \"reference_fai\": \"/share/labdata/POG/refrence/T2T_CHM13.V2.0_GCA_009914755.4_20220403/chm13v2.0.fa.fai\",
    \"samplelist\": {
      \"CPC_HPRC_KGP\": [
        \"HIFI032007D\", \"HIFI032018D\",
        \"HIFI032069D\", \"HIFI032097D\",
        \"HIFI032103D\", \"HIFI032161D\",
        \"HIFI032164D\", \"HIFI032167D\",
        \"HIFI032182D\", \"HIFI032289D\", \"HIFI032292D\",
        \"HIFI032302D\", \"HIFI032306D\", \"HIFI032335D\",
        \"HIFI032349D\", \"HIFI032373D\", \"HIFI032420D\",
        \"HIFI032422D\", \"HIFI032429D\", \"HIFI032440D\",
        \"HIFI032450D\", \"HIFI032453D\", \"HIFI032454D\",
        \"HIFI032462D\", \"HIFI032473D\", \"HIFI032487D\",
        \"HIFI032501D\", \"HIFI032510D\", \"HIFI032513D\",
        \"HIFI032529D\", \"HIFI032566D\", \"HIFI032567D\",
        \"HIFI032585D\", \"HIFI032586D\", \"HIFI032591D\",
        \"HIFI032604D\", \"HIFI032607D\", \"HIFI032662D\",
        \"HIFI032668D\", \"HIFI032682D\", \"HIFI032685D\",
        \"HIFI032692D\", \"HIFI032693D\", \"HIFI032698D\",
        \"HIFI032706D\", \"HIFI032711D\", \"HIFI032731D\",
        \"RY01\", \"RY02\", \"RY03\",
        \"RY04\", \"RY05\", \"RY06\",
        \"RY07\", \"RY08\", \"RY09\",
        \"RY10\", \"RY11\",
        \"HG002\", \"HG00438\", \"HG005\",
        \"HG00621\", \"HG00673\", \"HG00733\",
        \"HG00735\", \"HG00741\", \"HG01071\",
        \"HG01106\", \"HG01109\", \"HG01123\",
        \"HG01175\", \"HG01243\", \"HG01258\",
        \"HG01358\", \"HG01361\", \"HG01891\",
        \"HG01928\", \"HG01952\", \"HG01978\",
        \"HG02055\", \"HG02080\", \"HG02109\",
        \"HG02145\", \"HG02148\", \"HG02257\",  
        \"HG02486\", \"HG02559\", \"HG02572\",
        \"HG02622\", \"HG02630\", \"HG02717\",
        \"HG02723\", \"HG02818\", \"HG02886\",
        \"HG03098\", \"HG03453\", \"HG03486\",
        \"HG03492\", \"HG03516\", \"HG03540\",
        \"HG03579\", \"NA18906\", \"NA19240\",
        \"NA20129\", \"NA21309\",
        \"GM19129\", \"HG00268\", \"HG00514\",
        \"HG00731\", \"HG00732\", \"HG01457\",
        \"HG02106\", \"HG02282\", \"HG02666\",
        \"HG02769\", \"HG02953\", \"HG03248\",
        \"HG03452\", \"HG03520\", \"HG03807\",
        \"HG04217\", \"NA19238\", \"NA19239\",
        \"NA19317\", \"NA19347\", \"NA19384\"
      ]
  },
    \"sampleset\": {
      \"svimasm\": {
          \"sourcetype\": \"caller\",
          \"sourcename\": \"svimasm\",
          \"merge\": {"
echo -e "$config_prefix" > $currdir/config/config.json

threshold="nr::exact:ro(${threshold1}):szro(${threshold2},200):szro(${threshold3},unlimited,3)"

echo -e "          \"sv:inv,del\": \"${threshold}\"," >> $currdir/config/config.json
echo -e "          \"sv:ins\": \"${threshold}:match(${match})\"" >> $currdir/config/config.json

config_suffix="         },
          \"name\": \"svim-asm\",
          \"description\": \"Per sample, only variants supported by SVIM-asm or supported by PAV, pbsv and sniffles2 are retained. Test threshold: ${threshold}:match(${match}\"
      }
    }
}
"
echo -e "$config_suffix" >> $currdir/config/config.json

cp $wd/runlocal.sh $currdir/config/runlocal.sh
ln -s ${DATA_DIR}/PATH $currdir/runlocal

script="#!/bin/bash

source ${DATA_DIR}/PATH snakemake_env2
cd $currdir/
./runlocal 16 results/variant/sampleset/svimasm/CPC_HPRC_KGP/all/all/bed/sv_${svtype}.bed.gz
"

echo -e "$script" > $currdir/g.sh



done
done
done
done
done