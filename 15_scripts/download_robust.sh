#!/usr/bin/env bash
set -euo pipefail

cd /root/polaribacter-pangenome
SCRIPT="$PWD/15_scripts/download_polaribacter_MAGs1.sh"

mkdir -p 01_raw_genomes/polaribacter_mags
cd 01_raw_genomes/polaribacter_mags

while read -r url; do
    url="${url/https:/http:}"
    file="${url##*/}"

    if [ -s "$file" ] && gzip -t "$file" 2>/dev/null; then
        echo "[DEJA VALIDE] $file"
        continue
    fi

    echo "[TELECHARGEMENT] $file"

    if curl -fL --connect-timeout 30 \
        --max-time 300 \
        --retry 5 \
        --retry-all-errors \
        --retry-delay 5 \
        -o "$file.part" "$url" \
        && gzip -t "$file.part"; then

        mv "$file.part" "$file"
        echo "[OK] $file"
    else
        echo "[ECHEC] $file"
    fi

    sleep 2

done < <(awk '/^curl / {print $3}' "$SCRIPT")

echo "Nombre de fichiers valides :"
find . -maxdepth 1 -name '*.fa.gz' -type f | wc -l
