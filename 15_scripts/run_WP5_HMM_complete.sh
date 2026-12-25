#!/usr/bin/env bash

set -euo pipefail

cd /root/polaribacter-pangenome

START=$(date +%s)

ROOT="$PWD/09_cazymes"
DB="$ROOT/databases/dbcan_v5_2_20250913"
RAW="$ROOT/WP5_02_HMM_annotation"
OUT="$ROOT/WP5_03_HMM_classification"

FAA="$PWD/07_pangenome/final_exports/sequences/Polaribacter_48_all_proteins.faa"

mkdir -p "$RAW" "$OUT"

echo "=========================================="
echo "WP5.02A - INPUT VALIDATION"
echo "=========================================="

python - "$FAA" <<'PY'
import sys
import pandas as pd
from Bio import SeqIO

ids = [r.id for r in SeqIO.parse(sys.argv[1], "fasta")]

mapping = pd.read_csv(
    "07_pangenome/final_exports/tables/"
    "PAN_final_protein_mapping.tsv",
    sep="\t"
)

assert len(ids) == 106541
assert len(set(ids)) == 106541
assert mapping.protein_id.is_unique
assert set(ids) == set(mapping.protein_id)
assert mapping.genome_name.nunique() == 48

print("Proteins:", len(ids))
print("Genomes:", mapping.genome_name.nunique())
print("PASS: INPUT VALIDATION")
PY

sha256sum "$FAA" "$DB/dbCAN.hmm" "$DB/dbCAN-sub.hmm" \
    "$DB/fam-substrate-mapping.tsv" \
    > "$OUT/current_inputs.sha256"

if [ -f "$OUT/input_signature.sha256" ]; then
    cmp "$OUT/current_inputs.sha256" \
        "$OUT/input_signature.sha256"
else
    cp "$OUT/current_inputs.sha256" \
        "$OUT/input_signature.sha256"
fi

for METHOD in hmm dbCANsub
do
    echo "=========================================="
    echo "METHOD: $METHOD"
    echo "=========================================="

    DEST="$RAW/$METHOD"
    DONE="$RAW/${METHOD}.done"

    if [ "$METHOD" = "hmm" ]; then
        RESULT="dbCAN_hmm_results.tsv"
    else
        RESULT="dbCANsub_hmm_results.tsv"
    fi

    if [ -f "$DONE" ]; then
        test -s "$DEST/overview.tsv"
        test -s "$DEST/$RESULT"
        sha256sum -c "$DONE"
        echo "PASS: $METHOD already completed"
        continue
    fi

    if [ -d "$DEST" ]; then
        mv "$DEST" "${DEST}_incomplete_$(date +%Y%m%d_%H%M%S)"
    fi

    mkdir -p "$DEST"

    echo "START: $(date)"

    /usr/bin/time -v \
    conda run --no-capture-output -n dbcan_env \
        run_dbcan CAZyme_annotation \
        --input_raw_data "$FAA" \
        --mode protein \
        --output_dir "$DEST" \
        --db_dir "$DB" \
        --methods "$METHOD" \
        --threads 2 \
        --large \
        --large_dbsub \
        --memory_safety_factor 0.3 \
        --memory_safety_factor_dbsub 0.3 \
        --log-level INFO

    test -s "$DEST/overview.tsv"
    test -s "$DEST/$RESULT"

    sha256sum "$DEST/overview.tsv" "$DEST/$RESULT" \
        > "$DONE"

    echo "END: $(date)"
    echo "PASS: $METHOD"

    ls -lh "$DEST"
    free -h
done

echo "=========================================="
echo "WP5.03 - CLASSIFICATION"
echo "=========================================="

python 15_scripts/classify_WP5_HMM.py

sha256sum -c "$OUT/input_signature.sha256"

echo "=========================================="
echo "FINAL AUDIT"
echo "=========================================="

du -sh "$RAW" "$OUT"

END=$(date +%s)

echo "Execution time: $((END - START)) seconds"
echo "DIAMOND: NOT PERFORMED"
echo "PASS: WP5.02 HMM ANNOTATION"
echo "PASS: WP5.03 HMM CLASSIFICATION"

