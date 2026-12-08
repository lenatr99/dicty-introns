#!/usr/bin/env bash
# STAR 2.7.11b indexes: snaptotal/ (reference dd_chrFL_2024) and bulk/ (Cell Ranger dd_chrP4FL_240416).
set -euo pipefail
refs="$(cd "$(dirname "$0")/../references" && pwd)"
out="${1:-indexes}"
threads="${THREADS:-8}"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
for f in dd_masked_chrFL_2024.fasta dd_chrFL_2024.gtf dd_chrP4FL_240416.fa dd_chrP4FL_240416.gtf; do
    gzip -dc "$refs/$f.gz" > "$tmp/$f"
done
mkdir -p "$out/snaptotal" "$out/bulk"
STAR --runMode genomeGenerate --runThreadN "$threads" --genomeDir "$out/snaptotal" \
    --genomeFastaFiles "$tmp/dd_masked_chrFL_2024.fasta" --sjdbGTFfile "$tmp/dd_chrFL_2024.gtf" \
    --sjdbOverhang 150 --genomeSAindexNbases 11
STAR --runMode genomeGenerate --runThreadN "$threads" --genomeDir "$out/bulk" \
    --genomeFastaFiles "$tmp/dd_chrP4FL_240416.fa" --sjdbGTFfile "$tmp/dd_chrP4FL_240416.gtf" \
    --sjdbOverhang 100 --genomeSAindexNbases 11
