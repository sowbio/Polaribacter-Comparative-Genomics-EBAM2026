#!/usr/bin/env bash

set -euo pipefail

cd /root/polaribacter-pangenome

INPUT="02_clean_genomes/formatted"
OUTPUT="03_contigs_db"

mkdir -p "$OUTPUT"

for fasta in "$INPUT"/*.fa
do
    genome=$(basename "$fasta" .fa)
    db="$OUTPUT/${genome}.db"

    echo "========================================"
    echo "Genome : $genome"

    if [ -f "$db" ]
    then
        echo "[EXISTANT] Verification de $db"
        anvi-db-info "$db" > /dev/null 2>&1
        continue
    fi

    anvi-gen-contigs-database \
        -f "$fasta" \
        -o "$db" \
        -n "G${genome}"

    echo "[OK] $genome"

done

echo "========================================"
echo "Creation des bases terminee."

find "$OUTPUT" -maxdepth 1 -name '*.db' -type f | wc -l
