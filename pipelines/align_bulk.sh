#!/usr/bin/env bash
# One GSE90829 library: paired-end STAR alignment, unique reads only, then coordinate sort.
# Usage: align_bulk.sh RUN FASTQ_DIR STAR_INDEX OUTPUT_DIR
set -euo pipefail
run="$1"; fastq="$2"; index="$3"; out="$4/$run"
threads="${THREADS:-12}"
mkdir -p "$out"
STAR --runThreadN "$threads" --genomeDir "$index" \
    --readFilesIn "$fastq/${run}_1.fastq.gz" "$fastq/${run}_2.fastq.gz" --readFilesCommand zcat \
    --outFileNamePrefix "$out/$run." --outSAMtype BAM Unsorted --outSAMattributes NH HI AS nM \
    --outSAMorder Paired --outFilterMultimapNmax 1 --alignIntronMin 15 --alignIntronMax 10000 \
    --quantMode GeneCounts
samtools sort -@ "$threads" -m 2G -o "$out/$run.sorted.bam" "$out/$run.Aligned.out.bam"
samtools index "$out/$run.sorted.bam"
rm "$out/$run.Aligned.out.bam"
