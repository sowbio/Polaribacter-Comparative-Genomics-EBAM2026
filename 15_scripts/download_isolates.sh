#!/usr/bin/env bash

set -euo pipefail

cd /root/polaribacter-pangenome

DEST="01_raw_genomes/polaribacter_isolates"
META="00_metadata/polaribacter_isolates_metadata.tsv"

mkdir -p "$DEST"

while IFS=$'\t' read -r strain accession clade type filename url
do
    target="$DEST/$filename"

    echo "========================================"
    echo "Souche : $strain"
    echo "Accession : $accession"

    if [ -s "$target" ] && gzip -t "$target" 2>/dev/null
    then
        echo "[DEJA VALIDE] $filename"
        continue
    fi

    if curl -fL \
        --connect-timeout 30 \
        --max-time 300 \
        --retry 5 \
        --retry-all-errors \
        --retry-delay 5 \
        -o "$target.part" "$url" \
        && gzip -t "$target.part"
    then
        mv "$target.part" "$target"
        echo "[OK] $filename"
    else
        echo "[ECHEC] $filename"
    fi

    sleep 2

done < <(tail -n +2 "$META")

echo "========================================"
echo "Nombre de fichiers telecharges :"

find "$DEST" -maxdepth 1 -name '*.fna.gz' -type f | wc -l
