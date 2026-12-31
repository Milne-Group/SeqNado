#!/usr/bin/env bash
# Runs inside the built seqnado-core image (not copied into it):
#   apptainer exec <image> bash smoke.sh
set -euo pipefail

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export HOME="$work" MPLCONFIGDIR="$work/mpl"
cd "$work"

fail() { echo "smoke test failed: $*" >&2; exit 1; }

echo "== executables used by the rules"
for tool in STAR bamCoverage bcftools bedGraphToBigWig bedToBigBed bedtools bgzip \
    bigBedToBed bowtie2 bowtie2-build computeMatrix cooler curl cutadapt \
    fastq_screen fastqc featureCounts fetchChromSizes findMotifsGenome.pl \
    findPeaks flash2 makeBigWig.pl makeTagDirectory MethylDackel minimap2 multiqc \
    perl picard pigz plotEnrichment plotHeatmap plotProfile pos2bed.pl python \
    qualimap Rscript salmon samtools SEACR_1.3.sh tabix trim_galore wget; do
    command -v "$tool" >/dev/null || fail "$tool is not on PATH"
done

echo "== versions"
STAR --version
samtools --version | head -n 1
bcftools --version | head -n 1
bowtie2 --version | head -n 1
bedtools --version
salmon --version
MethylDackel --version
minimap2 --version
trim_galore --version | grep -i version
cutadapt --version
fastqc --version
multiqc --version
bamCoverage --version
cooler --version
flash2 --version | head -n 1
fastq_screen --version
featureCounts -v 2>&1 | grep -i featurecounts
wget --version | head -n 1

echo "== python modules imported by the workflow scripts"
python - <<'PY'
import loguru, matplotlib.pyplot, numpy, pandas, pyBigWig, pyranges, pysam, seaborn  # noqa
import snakemake, tracknado, trackhub, yaml  # noqa
PY
test -s /opt/seqnado/multiqc_config.yaml || fail "MultiQC config missing"
test -s /opt/seqnado/seqnado.png || fail "MultiQC logo missing"

echo "== synthetic genome and reads"
python - <<'PY'
import gzip, random

random.seed(1)
genome = "".join(random.choice("ACGT") for _ in range(20000))
open("genome.fa", "w").write(f">chr1\n{genome}\n")
open("genes.gtf", "w").write(
    'chr1\tsmoke\texon\t1001\t19000\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
)
open("transcripts.fa", "w").write(f">t1\n{genome[1000:19000]}\n")
comp = str.maketrans("ACGT", "TGCA")
with gzip.open("r1.fq.gz", "wt") as r1, gzip.open("r2.fq.gz", "wt") as r2:
    for i in range(500):
        start = random.randrange(1000, 18000)
        insert = genome[start : start + 150]
        r1.write(f"@r{i}\n{insert[:100]}\n+\n{'I' * 100}\n")
        r2.write(f"@r{i}\n{insert[-100:].translate(comp)[::-1]}\n+\n{'I' * 100}\n")
PY

echo "== STAR"
STAR --runMode genomeGenerate --genomeDir star --genomeFastaFiles genome.fa \
    --sjdbGTFfile genes.gtf --sjdbOverhang 99 --genomeSAindexNbases 6 >/dev/null
STAR --genomeDir star --readFilesIn r1.fq.gz r2.fq.gz --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate --outFileNamePrefix star_ >/dev/null
mapped=$(samtools view -c -F 260 star_Aligned.sortedByCoord.out.bam)
[[ "$mapped" -ge 900 ]] || fail "STAR mapped only $mapped of 1000 reads"

echo "== bowtie2, samtools, picard, featureCounts, deepTools"
bowtie2-build genome.fa bt2 >/dev/null
bowtie2 -x bt2 --rg-id s --rg SM:s -1 r1.fq.gz -2 r2.fq.gz 2>/dev/null | samtools sort -o bt2.bam -
samtools index bt2.bam
mapped=$(samtools view -c -F 260 bt2.bam)
[[ "$mapped" -ge 900 ]] || fail "bowtie2 mapped only $mapped of 1000 reads"
picard MarkDuplicates I=bt2.bam O=dedup.bam M=dup.txt >picard.log 2>&1 || { cat picard.log; fail picard; }
featureCounts -p --countReadPairs -a genes.gtf -o counts.tsv bt2.bam >fc.log 2>&1 || { cat fc.log; fail featureCounts; }
bamCoverage -b bt2.bam -o cov.bw >cov.log 2>&1 || { cat cov.log; fail bamCoverage; }
bamCoverage -b bt2.bam -of bedgraph -o cov.bdg >>cov.log 2>&1
bedtools genomecov -bg -ibam bt2.bam >genomecov.bdg

echo "== HOMER and SEACR"
makeTagDirectory tags bt2.bam >homer.log 2>&1 || { cat homer.log; fail makeTagDirectory; }
findPeaks tags -style factor -o homer.txt >>homer.log 2>&1 || { cat homer.log; fail findPeaks; }
pos2bed.pl homer.txt -o homer.bed >>homer.log 2>&1 || { cat homer.log; fail pos2bed.pl; }
SEACR_1.3.sh cov.bdg 0.05 non stringent seacr >seacr.log 2>&1 || { cat seacr.log; fail SEACR; }
test -e seacr.stringent.bed || { cat seacr.log; fail "SEACR wrote no output"; }

echo "== trimming, merging and QC"
trim_galore --cores 1 --paired --basename s --output_dir trim r1.fq.gz r2.fq.gz >trim.log 2>&1 || { cat trim.log; fail trim_galore; }
fastqc -o . r1.fq.gz >fastqc.log 2>&1 || { cat fastqc.log; fail fastqc; }
test -s r1_fastqc.html || { cat fastqc.log; fail "fastqc wrote no report"; }
mkdir flash
flash2 r1.fq.gz r2.fq.gz -o out -d flash -t 1 -z --compress-prog-args pigz >flash.log 2>&1 || { cat flash.log; fail flash2; }
qualimap bamqc -bam bt2.bam -outdir qualimap >qualimap.log 2>&1 || { cat qualimap.log; fail qualimap; }
multiqc -o multiqc . --config /opt/seqnado/multiqc_config.yaml --no-data-dir >multiqc.log 2>&1 || { cat multiqc.log; fail multiqc; }

echo "== salmon, methylation, variants, contacts"
salmon index -t transcripts.fa -i salmon_idx >salmon.log 2>&1 || { cat salmon.log; fail "salmon index"; }
salmon quant -i salmon_idx -l A -1 r1.fq.gz -2 r2.fq.gz -o quant >>salmon.log 2>&1 || { cat salmon.log; fail "salmon quant"; }
MethylDackel extract -o meth genome.fa bt2.bam >meth.log 2>&1 || { cat meth.log; fail MethylDackel; }
bcftools mpileup -Ou -f genome.fa bt2.bam 2>/dev/null | bcftools call -mv -Oz -o calls.vcf.gz
tabix -f calls.vcf.gz
minimap2 -a genome.fa r1.fq.gz 2>/dev/null | samtools view -b -o mm2.bam -
printf 'chr1\t20000\n' >chrom.sizes
cooler makebins chrom.sizes 1000 >bins.bed
printf 'r\tchr1\t10\tchr1\t5000\n' >pairs.txt
cooler cload pairs -c1 2 -p1 3 -c2 4 -p2 5 bins.bed pairs.txt contacts.cool >cooler.log 2>&1 || { cat cooler.log; fail cooler; }

echo "seqnado-core smoke test passed"
