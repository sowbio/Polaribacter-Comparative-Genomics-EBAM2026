#!/usr/bin/env bash
set -euo pipefail

cd /root/polaribacter-pangenome

exec > >(tee 16_logs/WP5_pilot.log) 2>&1

ROOT="$PWD/09_cazymes"
DB="$ROOT/databases/dbcan_v5_2_20250913"
PILOT="$ROOT/WP5_pilot"
FAA="$PWD/07_pangenome/final_exports/sequences/Polaribacter_48_all_proteins.faa"

mkdir -p "$PILOT"

echo "=== PILOT INPUT ==="

python - "$FAA" "$PILOT/pilot_1000.faa" <<'PY'
import sys
import random
from Bio import SeqIO

records = list(SeqIO.parse(sys.argv[1], "fasta"))
assert len(records) == 106541

selected = random.Random(42).sample(records, 1000)
SeqIO.write(selected, sys.argv[2], "fasta")

print("Proteins:", len(selected))
print("PASS: PILOT INPUT")
PY

for METHOD in diamond hmm dbCANsub
do
    echo "=== METHOD: $METHOD ==="
    date

    DEST="$PILOT/$METHOD"
    mkdir -p "$DEST"

    /usr/bin/time -v conda run \
        --no-capture-output -n dbcan_env \
        run_dbcan CAZyme_annotation \
        --input_raw_data "$PILOT/pilot_1000.faa" \
        --mode protein \
        --output_dir "$DEST" \
        --db_dir "$DB" \
        --methods "$METHOD" \
        --threads 2 \
        --large \
        --large_dbsub \
        --memory_safety_factor 0.3 \
        --memory_safety_factor_dbsub 0.3 \
        --log-level INFO \
        --verbose_option

    echo "PASS: $METHOD"
    date
    ls -lh "$DEST"
    free -h
done

echo "=== OUTPUT INVENTORY ==="
find "$PILOT" -type f -printf '%p\t%s bytes\n'

echo "PASS: ALL PILOT METHODS COMPLETE"
