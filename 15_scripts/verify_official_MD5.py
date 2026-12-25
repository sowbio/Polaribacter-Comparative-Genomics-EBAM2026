import hashlib
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from datetime import datetime, timezone

import pandas as pd

metadata = pd.read_csv(
    "00_metadata/polaribacter_all_genomes.tsv",
    sep="\t"
)

assert len(metadata) == 48
assert metadata["genome_id"].is_unique

base = Path("00_metadata/official_checksums")

(base / "ENA").mkdir(parents=True, exist_ok=True)
(base / "NCBI").mkdir(parents=True, exist_ok=True)

def download(url, output):

    if output.is_file() and output.stat().st_size > 0:
        return

    temporary = Path(str(output) + ".part")

    subprocess.run([
        "curl", "-fsSL",
        "--retry", "3",
        "--connect-timeout", "30",
        "--max-time", "120",
        url,
        "-o", str(temporary)
    ], check=True)

    temporary.replace(output)

def calculate_md5(path):

    md5 = hashlib.md5()

    with open(path, "rb") as handle:
        for chunk in iter(
            lambda: handle.read(1024 * 1024), b""
        ):
            md5.update(chunk)

    return md5.hexdigest()

rows = []

for row in metadata.itertuples(index=False):

    local_md5 = ""
    official_md5 = ""
    official_url = ""
    official_filename = ""
    error = ""

    try:

        local_file = Path(row.raw_path)

        local_md5 = calculate_md5(local_file)

        if row.genome_type == "MAG":

            official_url = (
                "https://www.ebi.ac.uk/ena/browser/api/xml/"
                + row.accession
            )

            xml_file = base / "ENA" / f"{row.accession}.xml"

            download(official_url, xml_file)

            root = ET.parse(xml_file).getroot()

            matches = [
                element
                for element in root.iter("FILE")
                if Path(
                    element.attrib.get("filename", "")
                ).name == row.filename
                and element.attrib.get(
                    "checksum_method", ""
                ).upper() == "MD5"
            ]

            assert len(matches) == 1, (
                "ENA checksum not uniquely identified"
            )

            official_md5 = matches[0].attrib["checksum"]
            official_filename = matches[0].attrib["filename"]

        elif row.genome_type == "isolate":

            directory = row.source_url.rsplit("/", 1)[0]

            official_url = directory + "/md5checksums.txt"

            official_filename = row.source_url.rsplit("/", 1)[1]

            checksum_file = (
                base / "NCBI" /
                f"{row.genome_id}_md5.txt"
            )

            download(official_url, checksum_file)

            matches = []

            for line in checksum_file.read_text().splitlines():

                fields = line.split(maxsplit=1)

                if len(fields) != 2:
                    continue

                checksum, filename = fields

                if filename.removeprefix("./") == official_filename:
                    matches.append(checksum)

            assert len(matches) == 1, (
                "NCBI checksum not uniquely identified"
            )

            official_md5 = matches[0]

        else:
            raise ValueError("Unknown genome type")

        assert len(official_md5) == 32
        int(official_md5, 16)

        status = (
            "PASS"
            if local_md5.lower() == official_md5.lower()
            else "FAIL"
        )

    except Exception as exc:

        status = "ERROR"
        error = str(exc)

    rows.append({
        "genome_id": row.genome_id,
        "accession": row.accession,
        "genome_type": row.genome_type,
        "database": row.database,
        "local_filename": row.filename,
        "official_filename": official_filename,
        "local_md5": local_md5,
        "official_md5": official_md5,
        "official_checksum_url": official_url,
        "status": status,
        "error": error,
        "verification_date_utc": datetime.now(
            timezone.utc
        ).isoformat()
    })

    print(f"[{status}] {row.genome_id}", flush=True)

    if error:
        print(f"  {error}", flush=True)

df = pd.DataFrame(rows)

assert len(df) == 48

df.to_csv(
    "04_quality_control/official_MD5_verification.tsv",
    sep="\t",
    index=False
)

print("\n=== FINAL SUMMARY ===")
print(df["status"].value_counts().to_string())

print("\n=== SUMMARY BY GENOME TYPE ===")

print(pd.crosstab(
    df["genome_type"],
    df["status"]
).to_string())

print("\nTotal genomes:", len(df))

if not df["status"].eq("PASS").all():
    raise SystemExit(1)

print("\nAll official MD5 checks passed.")
