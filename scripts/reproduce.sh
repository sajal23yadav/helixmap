#!/usr/bin/env bash
# Reproduces every number in the README. usage: scripts/reproduce.sh <data dir>   (needs bwa, samtools, bcftools)
set -euo pipefail
D=$1; R=$D/ref/n315.fasta; O=$D/out; S=$D/sim; mkdir -p "$O"; H="java -Xmx3g -jar $(dirname "$0")/../target/helixmap.jar"
[ -f "$R.bwt" ] || bwa index "$R" 2>/dev/null
echo "### 1. Real reads: two S. aureus isolates"
for s in ERR044595 ERR064912; do
  echo "== $s"; f1=$D/${s}_1.fq.gz; f2=$D/${s}_2.fq.gz; all="$f1 $f2"
  if [ $s = ERR064912 ]; then $H repair $f1 $f2 "$O/${s}_1.fq.gz" "$O/${s}_2.fq.gz" "$O/${s}_single.fq.gz"; f1=$O/${s}_1.fq.gz; f2=$O/${s}_2.fq.gz; fi
  for t in 1 2; do $H map "$R" $f1 $f2 "$O/$s.sam" $t; done
  for t in 1 2; do a=$(date +%s.%N); bwa mem -t $t "$R" $f1 $f2 2>/dev/null > "$O/$s.bwa.sam"; echo "bwa mem, $t thread(s): $(echo "$(date +%s.%N) - $a" | bc) s"; done
  $H agree "$O/$s.sam" "$O/$s.bwa.sam"
  $H call "$R" "$O/$s.sam" "$O/$s.vcf" "$D/ref/n315.gb"
  samtools sort -@2 "$O/$s.bwa.sam" 2>/dev/null | bcftools mpileup -f "$R" - 2>/dev/null | bcftools call -mv --ploidy 1 -Ov -o "$O/$s.bwa.vcf"
  $H variants "$O/$s.vcf" "$O/$s.bwa.vcf" 30
  echo "resistance genes (all reads, with or without a mate):"; $H screen "$D/abricate_ncbi.fa" $all
done
echo "### 2. Simulated reads with a known answer"
zcat "$D/ERR044595_1.fq.gz" > "$S.quals.fq"; $H simulate "$R" "$S.quals.fq" "$S" 500000 0.005 0.0005; rm "$S.quals.fq"
$H map "$R" "$S/sim_1.fq" "$S/sim_2.fq" "$S/ours.sam"; bwa mem -t 2 "$R" "$S/sim_1.fq" "$S/sim_2.fq" 2>/dev/null > "$S/bwa.sam"
echo "HelixMap:"; $H accuracy "$S/ours.sam" truth; echo "BWA:"; $H accuracy "$S/bwa.sam" truth
$H call "$R" "$S/ours.sam" "$S/ours.vcf"; echo "HelixMap against the truth:"; $H variants "$S/ours.vcf" "$S/truth.tsv"
samtools sort -@2 "$S/bwa.sam" 2>/dev/null | bcftools mpileup -f "$R" - 2>/dev/null | bcftools call -mv --ploidy 1 -Ov -o "$S/bwa.vcf"
echo "BWA + bcftools against the truth:"; $H variants "$S/bwa.vcf" "$S/truth.tsv"
