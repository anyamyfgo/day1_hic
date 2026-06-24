#!/bin/bash

# День 3. ChIP-seq

python3 scripts/download_raw_reads.py --sample MoPh7_H3K9me3 --sample MoPh7_input

cd ../day1_HiC_practice/data/reference/
bwa index T2T_human.fna
cd ../../../day3_ChIPseq_practice

bwa mem -t 4 \
  ../day1_HiC_practice/data/reference/T2T_human.fna \
  results/alignments/MoPh7_H3K9me3/FilteredReads/R1.cln.fq.gz \
  results/alignments/MoPh7_H3K9me3/FilteredReads/R2.cln.fq.gz \
  > results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.sam \
  2> results/alignments/MoPh7_H3K9me3/logs/bwa_error.log


samtools view -bS -o results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.unsorted.bam \
  results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.sam
samtools sort -@ 4 -o results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.sorted.bam \
  results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.unsorted.bam
samtools index results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.sorted.bam


samtools view -b -q 30 -f 0x2 \
  results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.sorted.bam \
  > results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.q30.bam
samtools index results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.q30.bam

bedtools genomecov -ibam results/alignments/MoPh7_H3K9me3/MoPh7_H3K9me3.q30.bam -bg \
  > results/tracks/MoPh7_H3K9me3.q30.bedGraph
sort -k1,1 -k2,2n results/tracks/MoPh7_H3K9me3.q30.bedGraph \
  > results/tracks/MoPh7_H3K9me3.q30.sorted.bedGraph
bedGraphToBigWig results/tracks/MoPh7_H3K9me3.q30.sorted.bedGraph \
  ../day1_HiC_practice/data/reference/chrom.sizes.chr_fixed.txt \
  results/tracks/MoPh7_H3K9me3.q30.bw
