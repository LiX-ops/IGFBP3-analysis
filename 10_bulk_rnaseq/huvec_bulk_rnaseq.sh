#!/usr/bin/env bash
#PBS -q workq
#PBS -N HUVECOE_bulk
#PBS -l nodes=1
#PBS -l ncpus=8
#PBS -l mem=64gb
#PBS -l walltime=500:00:00
#PBS -j oe
#PBS -o /path/to/project/results/bulk/pbs.log

# HUVEC alignment and gene counting: available upstream stages for FigS2D.
# Input: one directory per sample, containing SAMPLE_R1.fq.gz/SAMPLE_R2.fq.gz.
# Output: sorted BAMs, fastp reports and one gene-fragment count matrix.
set -euo pipefail
raw_root=/path/to/HUVECOE/Rawdata
output_root=/path/to/project/results/bulk
tools=/share2/pub/zhangqi/Tools
fastp="$tools/fastp"
hisat2="$tools/miniconda3/envs/R4.4.1/bin/hisat2"
samtools="$tools/bin/samtools"
featurecounts="$tools/subread-2.1.1-Linux-x86_64/bin/featureCounts"
reference="$tools/GRCh38_index/GRCh38_index"
annotation="$tools/Homo_sapiens.GRCh38.112.gtf"
mkdir -p "$output_root/clean" "$output_root/bam"

for sample_dir in "$raw_root"/*/; do
  sample=$(basename "$sample_dir")
  clean="$output_root/clean/$sample"
  bam="$output_root/bam/${sample}_sorted.bam"
  mkdir -p "$clean"
  "$fastp" -i "$sample_dir/${sample}_R1.fq.gz" \
    -I "$sample_dir/${sample}_R2.fq.gz" \
    -o "$clean/${sample}_C1.fq.gz" -O "$clean/${sample}_C2.fq.gz" \
    -h "$clean/fastp.html" -j "$clean/fastp.json" -w 8
  "$hisat2" -x "$reference" -1 "$clean/${sample}_C1.fq.gz" \
    -2 "$clean/${sample}_C2.fq.gz" -S "$output_root/bam/$sample.sam" --dta -p 8
  "$samtools" view -bS "$output_root/bam/$sample.sam" > "$output_root/bam/$sample.bam"
  "$samtools" sort "$output_root/bam/$sample.bam" -o "$bam"
  "$samtools" index "$bam"
  rm -- "$output_root/bam/$sample.sam" "$output_root/bam/$sample.bam"
done

bams=("$output_root"/bam/*_sorted.bam)
"$featurecounts" -a "$annotation" -o "$output_root/merge_counts.txt" \
  -p --countReadPairs -B -t exon -g gene_id "${bams[@]}"

# The original DESeq2/GSEA generation script is not recovered; no replacement
# analysis is invented here. Use the recorded results for the existing panel.
