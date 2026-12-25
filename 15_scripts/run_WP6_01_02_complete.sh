#!/usr/bin/env bash
set -euo pipefail

cd /root/polaribacter-pangenome

OUT="10_puls/WP6_01_02_domains"
HMM="$OUT/profiles"
RAW="$OUT/raw"

FAA="07_pangenome/final_exports/sequences/Polaribacter_48_all_proteins.faa"

START=$(date +%s)

echo "=========================================="
echo "WP6.01-02 - TARGETED DOMAIN IDENTIFICATION"
echo "=========================================="

date

test -s "$FAA"
command -v hmmsearch
command -v curl

echo "=== INPUT PROTEINS ==="

N=$(grep -c '^>' "$FAA")
echo "Proteins: $N"
test "$N" -eq 106541

sha256sum "$FAA" > "$OUT/input.sha256"

echo "=== SOFTWARE VERSIONS ==="

hmmsearch -h | sed -n '1,5p'
conda run -n dbcan_env run_dbcan version

echo "=== DOWNLOAD TARGETED PROFILES ==="

for ACC in PF07980 PF12741 PF12771 PF14322 PF00884
do

    echo "Processing $ACC"

    if test -s "$HMM/$ACC.hmm" &&
       grep -q '^HMMER3' "$HMM/$ACC.hmm" &&
       grep -Eq "^ACC[[:space:]]+$ACC(\.|[[:space:]]|$)" "$HMM/$ACC.hmm"
    then
        echo "Existing profile retained: $ACC"
        continue
    fi

    URL="https://www.ebi.ac.uk/interpro/api/entry/pfam/${ACC}/?annotation=hmm"

    curl --fail --location \
        --retry 3 \
        --connect-timeout 30 \
        --max-time 180 \
        "$URL" \
        -o "$HMM/$ACC.download"

    python - "$HMM/$ACC.download" "$HMM/$ACC.hmm" "$ACC" <<'PY'
import sys
import gzip
from pathlib import Path

src, dst, acc = sys.argv[1:]
data = Path(src).read_bytes()

if data.startswith(b"\x1f\x8b"):
    data = gzip.decompress(data)

text = data.decode("utf-8")

assert text.startswith("HMMER3"), \
    f"Invalid HMM format: {acc}"

accessions = [
    line.split()[1].split(".")[0]
    for line in text.splitlines()
    if line.startswith("ACC ")
]

assert accessions == [acc], \
    f"Unexpected accession: {accessions}"

assert text.rstrip().endswith("//")

Path(dst).write_text(text)

print("PASS:", acc)
PY

    printf '%s\t%s\n' "$ACC" "$URL" \
        >> "$OUT/download_sources.tsv"

done

echo "=== TIGRFAM PROFILE ==="

ACC="TIGR04056"

if ! test -s "$HMM/$ACC.hmm"
then

    URL="https://www.ebi.ac.uk/interpro/api/entry/tigrfams/${ACC}/?annotation=hmm"

    if curl --fail --location \
        --retry 2 \
        --connect-timeout 30 \
        --max-time 180 \
        "$URL" \
        -o "$HMM/$ACC.download"
    then

        python - "$HMM/$ACC.download" "$HMM/$ACC.hmm" <<'PY'
import sys
import gzip
from pathlib import Path

data = Path(sys.argv[1]).read_bytes()

if data.startswith(b"\x1f\x8b"):
    data = gzip.decompress(data)

text = data.decode("utf-8")

assert text.startswith("HMMER3")

acc = [
    line.split()[1].split(".")[0]
    for line in text.splitlines()
    if line.startswith("ACC ")
]

assert acc == ["TIGR04056"]
assert text.rstrip().endswith("//")

Path(sys.argv[2]).write_text(text)

print("PASS: TIGR04056")
PY

        printf '%s\t%s\n' "$ACC" "$URL" \
            >> "$OUT/download_sources.tsv"

    else

        echo "STOP: TIGR04056 download unavailable."
        echo "Downloaded Pfam profiles are preserved."
        exit 1

    fi

fi

echo "=== PROFILE VALIDATION ==="

for ACC in TIGR04056 PF07980 PF12741 PF12771 PF14322 PF00884
do

    test -s "$HMM/$ACC.hmm"

    grep -q '^HMMER3' "$HMM/$ACC.hmm"

    grep -Eq "^ACC[[:space:]]+$ACC(\.|[[:space:]]|$)" \
        "$HMM/$ACC.hmm"

    echo "--- $ACC ---"

    grep -E '^(NAME|ACC|DESC|LENG|GA|TC|NC)[[:space:]]' \
        "$HMM/$ACC.hmm" || true

done

cat "$HMM/TIGR04056.hmm" \
    "$HMM/PF07980.hmm" \
    "$HMM/PF12741.hmm" \
    "$HMM/PF12771.hmm" \
    "$HMM/PF14322.hmm" \
    "$HMM/PF00884.hmm" \
    > "$OUT/PUL_targeted_profiles.hmm"

test "$(grep -c '^HMMER3' "$OUT/PUL_targeted_profiles.hmm")" -eq 6

sha256sum "$HMM/"*.hmm \
    > "$OUT/profile_checksums.sha256"

echo "=== HMM SEARCH ==="

/usr/bin/time -v hmmsearch \
    --cpu 2 \
    -E 1e-10 \
    --domE 1e-10 \
    --noali \
    --tblout "$RAW/PUL_targeted_hits.tbl" \
    --domtblout "$RAW/PUL_targeted_domains.domtbl" \
    "$OUT/PUL_targeted_profiles.hmm" \
    "$FAA" \
    > "$RAW/PUL_hmmsearch.txt"

echo "=== DOMAIN CLASSIFICATION ==="

python - <<'PY'
from pathlib import Path
import pandas as pd

out = Path("10_puls/WP6_01_02_domains")

roles = {
    "TIGR04056": "SusC_candidate",
    "PF07980": "SusD_like",
    "PF12741": "SusD_like",
    "PF12771": "SusD_like",
    "PF14322": "SusD_like",
    "PF00884": "Sulfatase_candidate"
}

rows = []

with open(out / "raw/PUL_targeted_domains.domtbl") as f:

    for line in f:

        if line.startswith("#") or not line.strip():
            continue

        x = line.split(maxsplit=22)

        acc = x[4].split(".")[0]

        assert acc in roles, acc

        hmm_len = int(x[5])
        hmm_from = int(x[15])
        hmm_to = int(x[16])

        coverage = (
            hmm_to - hmm_from + 1
        ) / hmm_len

        rows.append({
            "protein_id": x[0],
            "protein_length_HMM": int(x[2]),
            "profile_name": x[3],
            "profile_accession": x[4],
            "profile": acc,
            "role": roles[acc],
            "sequence_evalue": float(x[6]),
            "sequence_score": float(x[7]),
            "conditional_evalue": float(x[11]),
            "independent_evalue": float(x[12]),
            "domain_score": float(x[13]),
            "hmm_length": hmm_len,
            "hmm_from": hmm_from,
            "hmm_to": hmm_to,
            "protein_from": int(x[17]),
            "protein_to": int(x[18]),
            "hmm_coverage": coverage
        })

assert rows, "No HMM hits detected"

df = pd.DataFrame(rows)

mapping = pd.read_csv(
    "07_pangenome/final_exports/tables/"
    "PAN_final_protein_mapping.tsv",
    sep="\t"
)

meta = pd.read_csv(
    "08_functional_annotation/WP4_01_profiles/"
    "FUNC_genome_metadata.tsv",
    sep="\t"
)

assert mapping.protein_id.is_unique
assert meta.genome_name.is_unique

assert set(df.protein_id).issubset(
    set(mapping.protein_id)
)

df = df.merge(
    mapping,
    on="protein_id",
    how="left",
    validate="many_to_one"
)

assert (
    df.protein_length_HMM == df.protein_length
).all()

df = df.merge(
    meta,
    on="genome_name",
    how="left",
    validate="many_to_one"
)

assert df.genome_id.notna().all()

df["pass_evalue"] = (
    (df.sequence_evalue <= 1e-10) &
    (df.independent_evalue <= 1e-10)
)

df["pass_primary_coverage"] = (
    df.hmm_coverage >= 0.50
)

df["pass_strict_coverage"] = (
    df.hmm_coverage >= 0.70
)

primary = df[
    df.pass_evalue &
    df.pass_primary_coverage
].copy()

strict = df[
    df.pass_evalue &
    df.pass_strict_coverage
].copy()

def save(table, name):

    table.to_csv(
        out / name,
        sep="\t",
        index=False
    )

save(df, "PUL_all_domain_hits.tsv")

save(
    primary,
    "PUL_primary_domain_hits.tsv"
)

save(
    strict,
    "PUL_strict_domain_hits.tsv"
)

save(
    df[~df.pass_primary_coverage],
    "PUL_low_coverage_domain_hits.tsv"
)

proteins = (
    primary
    .sort_values(
        ["independent_evalue", "domain_score"],
        ascending=[True, False]
    )
    .drop_duplicates(["protein_id", "role"])
)

save(
    proteins,
    "PUL_primary_protein_candidates.tsv"
)

summary = (
    proteins.groupby("role")
    .agg(
        proteins=("protein_id", "nunique"),
        genomes=("genome_name", "nunique")
    )
    .reset_index()
)

save(summary, "PUL_domain_summary.tsv")

print("\n=== PRIMARY CANDIDATES ===")
print(summary.to_string(index=False))

print("\n=== PROFILE INVENTORY ===")

inventory = (
    primary.groupby(["profile", "role"])
    .agg(
        proteins=("protein_id", "nunique"),
        genomes=("genome_name", "nunique")
    )
    .reset_index()
)

save(inventory, "PUL_profile_inventory.tsv")

print(inventory.to_string(index=False))

print("\n=== COVERAGE SENSITIVITY ===")

for threshold in [0.35, 0.50, 0.70]:

    sub = df[
        df.pass_evalue &
        (df.hmm_coverage >= threshold)
    ]

    print("\nHMM coverage:", threshold)

    print(
        sub.groupby("role")
        .protein_id.nunique()
        .to_string()
    )

print("\nPASS: DOMAIN CLASSIFICATION")
PY

echo "=== INPUT INTEGRITY ==="

sha256sum -c "$OUT/input.sha256"
sha256sum -c "$OUT/profile_checksums.sha256"

echo "Execution seconds: $(($(date +%s)-START))"

echo "PASS: WP6.01"
echo "PASS: WP6.02"
echo "PASS: WP6.01-02 COMPLETE"

