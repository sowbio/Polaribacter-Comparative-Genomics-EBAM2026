#!/usr/bin/env bash

set -euo pipefail

cd /root/polaribacter-pangenome

mkdir -p 16_logs/hmms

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

    anvi-run-hmms \
        -c "$db" \
        -T 4 \
        2>&1 | tee "16_logs/hmms/${genome}.log"

    echo "[OK] $genome"

done

echo "Analyse HMM terminee."
