#!/usr/bin/env bash

set -euo pipefail

cd /root/polaribacter-pangenome

START=$(date +%s)

ENV_NAME="dbcan_env"
ROOT="$PWD/09_cazymes"
DB="$ROOT/databases/dbcan_v5_2_20250913"
AUDIT="$ROOT/WP5_01_setup"

mkdir -p "$DB" "$AUDIT"

echo "=================================================="
echo "WP5.01A - INPUT VALIDATION"
echo "=================================================="

python - <<'PY'
from pathlib import Path
import hashlib
import csv

manifest = Path(
    "09_cazymes/WP5_inputs/WP5_input_manifest.tsv"
)

with manifest.open() as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

assert len(rows) == 7

for row in rows:
    p = Path(row["path"])
    assert p.is_file(), p
    assert p.stat().st_size == int(row["size_bytes"]), p

    h = hashlib.sha256()

    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)

    assert h.hexdigest() == row["sha256"], p
    print("PASS:", p.name)

print("WP5.01A: PASS")
PY

echo "=================================================="
echo "WP5.01B - RESOURCE VALIDATION"
echo "=================================================="

df -h .
free -h
nproc

echo "Windows disk availability:"

if command -v powershell.exe >/dev/null 2>&1; then
    powershell.exe -NoProfile -Command \
      'Get-PSDrive -PSProvider FileSystem | Select-Object Name,Used,Free'
fi

echo "WP5.01B: Resource information collected"

echo "=================================================="
echo "WP5.01C - ISOLATED CONDA ENVIRONMENT"
echo "=================================================="

conda list -n anvio-9 --explicit \
    > "$AUDIT/anvio_environment_before.txt"

if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"
then
    echo "Existing environment detected: $ENV_NAME"
else
    conda create -y \
        -n "$ENV_NAME" \
        --override-channels \
        -c conda-forge \
        -c bioconda \
        --strict-channel-priority \
        python=3.11 \
        dbcan=5.2.9
fi

conda run -n "$ENV_NAME" python - <<'PY'
from importlib.metadata import version

v = version("dbcan")
print("dbCAN version:", v)
assert v == "5.2.9", v
PY

conda run -n "$ENV_NAME" run_dbcan --help \
    > "$AUDIT/dbcan_help.txt"

conda run -n "$ENV_NAME" \
    run_dbcan CAZyme_annotation --help \
    > "$AUDIT/dbcan_annotation_help.txt"

conda run -n "$ENV_NAME" \
    run_dbcan database --help \
    > "$AUDIT/dbcan_database_help.txt"

conda list -n "$ENV_NAME" \
    > "$AUDIT/dbcan_packages.txt"

conda list -n "$ENV_NAME" --explicit \
    > "$AUDIT/dbcan_environment_explicit.txt"

echo "WP5.01C: PASS"

echo "=================================================="
echo "WP5.01D - DATABASE DOWNLOAD"
echo "=================================================="

conda run --no-capture-output -n "$ENV_NAME" \
    run_dbcan database \
    --db_dir "$DB" \
    --aws_s3 \
    --no-cgc

echo "WP5.01D: PASS"

echo "=================================================="
echo "WP5.01E - DATABASE INVENTORY"
echo "=================================================="

python - <<'PY'
from pathlib import Path
import hashlib
import csv

db = Path(
    "09_cazymes/databases/dbcan_v5_2_20250913"
)

out = Path("09_cazymes/WP5_01_setup")

files = sorted(p for p in db.rglob("*") if p.is_file())

assert files, "No database files detected"

total = 0

with (out / "dbcan_database_manifest.tsv").open("w") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow(["path", "size_bytes", "sha256"])

    for p in files:
        size = p.stat().st_size
        assert size > 0, f"Empty file: {p}"

        h = hashlib.sha256()

        with p.open("rb") as source:
            for chunk in iter(lambda: source.read(1048576), b""):
                h.update(chunk)

        writer.writerow([str(p.resolve()), size, h.hexdigest()])
        total += size

        print(f"{p.name}: {size / 1024**2:.2f} MiB")

assert any(p.suffix == ".dmnd" for p in files), \
    "DIAMOND database missing"

assert any(p.suffix == ".hmm" for p in files), \
    "HMM database missing"

print("Database files:", len(files))
print(f"Database size: {total / 1024**3:.3f} GiB")
print("WP5.01E: PASS")
PY

echo "=================================================="
echo "WP5.01F - ENVIRONMENT INTEGRITY"
echo "=================================================="

conda list -n anvio-9 --explicit \
    > "$AUDIT/anvio_environment_after.txt"

cmp "$AUDIT/anvio_environment_before.txt" \
    "$AUDIT/anvio_environment_after.txt"

echo "Original anvio environment unchanged: PASS"

echo "WP5.01F: PASS"

echo "=================================================="
echo "FINAL WP5.01 AUDIT"
echo "=================================================="

echo "dbCAN version: 5.2.9"
echo "Database release: db_v5-2_9-13-2025"
echo "Database source: AWS S3"
echo "CGC databases: Deferred to WP6 if required"
echo "Protein sequences: 106541"
echo "Annotation: NOT STARTED"

du -sh "$DB" "$AUDIT"

END=$(date +%s)

echo "Execution time: $((END - START)) seconds"

echo "WP5.01A: PASS"
echo "WP5.01B: Resource information collected"
echo "WP5.01C: PASS"
echo "WP5.01D: PASS"
echo "WP5.01E: PASS"
echo "WP5.01F: PASS"

echo "PASS: WP5.01 SETUP COMPLETE"

