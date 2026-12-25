#!/usr/bin/env bash

set -euo pipefail

cd /root/polaribacter-pangenome

mkdir -p 16_logs/scg_taxonomy

for db in 03_contigs_db/*.db
do
    genome=$(basename "$db" .db)

    echo "========================================"
    echo "Genome : $genome"

    if [ "$genome" = "20110509_Bin_30_1" ]
    then
        echo "[DEJA VALIDE] $genome"
        continue
    fi

    anvi-run-scg-taxonomy \
        -c "$db" \
        -P 1 \
        -T 4 \
        --min-percent-identity 90 \
        --max-num-target-sequences 20 \
        2>&1 | tee "16_logs/scg_taxonomy/${genome}.log"

    echo "[OK] $genome"

done

echo "Annotation taxonomique terminee."
