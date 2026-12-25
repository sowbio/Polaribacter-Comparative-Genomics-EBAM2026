#!/usr/bin/env bash

set -euo pipefail

cd /root/polaribacter-pangenome

INPUT="02_clean_genomes/decompressed"
OUTPUT="02_clean_genomes/formatted"
MAPS="02_clean_genomes/contig_name_maps"

mkdir -p "$OUTPUT" "$MAPS"

for fasta in "$INPUT"/*.fa
do
    genome=$(basename "$fasta" .fa)

    echo "========================================"
    echo "Genome : $genome"

    anvi-script-reformat-fasta "$fasta" \
        --simplify-names \
        --prefix "G${genome}" \
        --min-len 0 \
        -o "$OUTPUT/${genome}.fa" \
        -r "$MAPS/${genome}_contig_names.tsv"

    echo "[OK] $genome"

done

echo "Standardisation terminee."
