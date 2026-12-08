#!/usr/bin/env bash
# One snapTotal-seq cell: trim read 1, align with STAR, keep unique primary alignments.
# Usage: align_snaptotal.sh CELL FASTQ_DIR STAR_INDEX OUTPUT_DIR
set -euo pipefail
cell="$1"; fastq="$2"; index="$3"; out="$4/$cell"
threads="${THREADS:-8}"
mkdir -p "$out"
cutadapt --cores "$threads" -a CTCCACACATCCTCAACCATCACTCAC --overlap 12 --minimum-length 30 \
    -o "$out/read1.trimmed.fastq" "$fastq/${cell}_1.fq.gz" > "$out/cutadapt.txt"
STAR --runThreadN "$threads" --genomeDir "$index" --readFilesIn "$out/read1.trimmed.fastq" \
    --twopassMode Basic --alignIntronMin 5 --alignIntronMax 5000 \
    --alignSJoverhangMin 8 --alignSJDBoverhangMin 3 --outFilterIntronMotifs RemoveNoncanonicalUnannotated \
    --outFilterMismatchNmax 5 --outFilterMismatchNoverLmax 0.05 \
    --outSAMtype BAM SortedByCoordinate --outFileNamePrefix "$out/star."
samtools view -@ "$threads" -b -q 255 -F 2308 -o "$out/unique.primary.bam" "$out/star.Aligned.sortedByCoord.out.bam"
samtools index "$out/unique.primary.bam"
samtools idxstats "$out/unique.primary.bam" > "$out/alignment_contigs.tsv"
rm "$out/star.Aligned.sortedByCoord.out.bam" "$out/read1.trimmed.fastq"
