#!/usr/bin/env bash

set -euo pipefail

cd /root/polaribacter-pangenome

START=$(date +%s)

ROOT="$PWD/09_cazymes"
DB="$ROOT/databases/dbcan_v5_2_20250913"
RAW="$ROOT/WP5_02_annotation"
OUT="$ROOT/WP5_03_classification"

FAA="$PWD/07_pangenome/final_exports/sequences/Polaribacter_48_all_proteins.faa"

mkdir -p "$RAW" "$OUT"

echo "=================================================="
echo "WP5.02A - INPUT VALIDATION"
echo "=================================================="

python - <<'PY'
from pathlib import Path
import pandas as pd

faa = Path(
    "07_pangenome/final_exports/sequences/"
    "Polaribacter_48_all_proteins.faa"
)

mapping = pd.read_csv(
    "07_pangenome/final_exports/tables/"
    "PAN_final_protein_mapping.tsv",
    sep="\t"
)

ids = [
    line[1:].split()[0]
    for line in faa.open()
    if line.startswith(">")
]

assert len(ids) == 106541
assert len(set(ids)) == 106541
assert mapping["protein_id"].is_unique
assert set(ids) == set(mapping["protein_id"])
assert mapping["genome_name"].nunique() == 48

print("Proteins:", len(ids))
print("Genomes:", mapping["genome_name"].nunique())
print("FASTA and protein mapping: identical IDs")
print("WP5.02A: PASS")
PY

for FILE in CAZy.dmnd dbCAN.hmm dbCAN-sub.hmm
do
    test -s "$DB/$FILE"
    echo "Database validated: $FILE"
done

sha256sum "$FAA" > "$OUT/input_before.sha256"

echo "=================================================="
echo "WP5.02B - SOFTWARE AND MEMORY VALIDATION"
echo "=================================================="

conda run -n dbcan_env python -c \
 'from importlib.metadata import version; print(version("dbcan")); assert version("dbcan") == "5.2.9"'

conda run -n dbcan_env \
    run_dbcan CAZyme_annotation --help \
    > "$OUT/annotation_help.txt"

grep -q -- '--large' "$OUT/annotation_help.txt"
grep -q -- '--threads' "$OUT/annotation_help.txt"

free -h
df -h .

echo "WP5.02B: PASS"

echo "=================================================="
echo "WP5.02C - DBCAN ANNOTATION"
echo "=================================================="

echo "Start: $(date)"
echo "Threads: 4"
echo "Methods: diamond,hmm,dbCANsub"
echo "Memory mode: large"

# Protect existing results against accidental overwriting.

if [ -e "$RAW/overview.tsv" ] || \
   [ -e "$RAW/overview.txt" ]; then

    echo "Existing annotation detected."
    echo "Review existing results before restarting."
    exit 1
fi

conda run --no-capture-output -n dbcan_env \
    run_dbcan CAZyme_annotation \
    --input_raw_data "$FAA" \
    --mode protein \
    --output_dir "$RAW" \
    --db_dir "$DB" \
    --methods diamond,hmm,dbCANsub \
    --threads 4 \
    --large

echo "End: $(date)"

echo "WP5.02C: PASS"

echo "=================================================="
echo "WP5.02D - OUTPUT VALIDATION"
echo "=================================================="

for FILE in \
    diamond.out \
    dbCAN_hmm_results.tsv \
    dbCANsub_hmm_results.tsv
do
    test -f "$RAW/$FILE"
    echo "Output detected: $FILE"
done

if [ -s "$RAW/overview.tsv" ]; then
    OVERVIEW="$RAW/overview.tsv"
elif [ -s "$RAW/overview.txt" ]; then
    OVERVIEW="$RAW/overview.txt"
else
    echo "ERROR: dbCAN overview missing"
    exit 1
fi

head -5 "$OVERVIEW"

find "$RAW" -maxdepth 1 -type f \
    -printf '%f\t%s bytes\n' \
    > "$OUT/raw_file_inventory.tsv"

echo "WP5.02D: PASS"

echo "=================================================="
echo "WP5.03 - CLASSIFICATION AND CONSENSUS"
echo "=================================================="

python 15_scripts/classify_WP5_CAZymes.py

sha256sum -c "$OUT/input_before.sha256"

echo "=================================================="
echo "FINAL WP5.02-03 AUDIT"
echo "=================================================="

du -sh "$RAW" "$OUT"

END=$(date +%s)

echo "Execution time: $((END - START)) seconds"
echo "WP5.02: PASS"
echo "WP5.03: PASS"
echo "PASS: WP5.02-03 COMPLETE"

