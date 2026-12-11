#  DipCall ，
DIPCALL_DIR="${DATA_DIR}/PATH"
REF_FA="chm13v2.0.fa"
bamdir="${DATA_DIR}/PATH"
wd="${DATA_DIR}/PATH"

cd $wd

sample="RY07"
bam1="$bamdir/$sample/$sample.hap1.CHM13v2.minimap2.bam"
bam2="$bamdir/$sample/$sample.hap2.CHM13v2.minimap2.bam"
outdir="$wd/$sample"

mkdir -p $outdir


# ==========================================
#  1： Hap1  BAM  PAF 
# ==========================================
# ：samtools view  SAM  -> sam2paf  cs  PAF -> sort 
samtools view -h $bam1 | \
  $DIPCALL_DIR/k8 $DIPCALL_DIR/paftools.js sam2paf - | \
  sort -k6,6 -k8,8n > $outdir/$sample.hap1.srt.paf

# ==========================================
#  2： Hap2  BAM  PAF 
# ==========================================
samtools view -h $bam2 | \
  $DIPCALL_DIR/k8 $DIPCALL_DIR/paftools.js sam2paf - | \
  sort -k6,6 -k8,8n > $outdir/$sample.hap2.srt.paf

# ==========================================
#  3： Call ！ Phased VCF
# ==========================================
# -f ， REF 
$DIPCALL_DIR/k8 $DIPCALL_DIR/paftools.js call \
  -f $REF_FA \
  $outdir/$sample.hap1.srt.paf $outdir/$sample.hap2.srt.paf > $outdir/$sample.phased.vcf

print "Done!  $sample.phased.vcf ！"


# for female
$DIPCALL_DIR/run-dipcall prefix hs38.fa pat.fa.gz mat.fa.gz > prefix.mak
# or for male, requiring PAR regions in BED
$DIPCALL_DIR/run-dipcall -x dipcall.kit/hs38.PAR.bed prefix hs38.fa pat.fa.gz mat.fa.gz > prefix.mak
make -j2 -f prefix.mak

