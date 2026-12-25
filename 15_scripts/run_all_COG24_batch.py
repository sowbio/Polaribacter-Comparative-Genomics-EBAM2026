from pathlib import Path
from Bio import SeqIO
from collections import Counter
from decimal import Decimal
import pandas as pd
import sqlite3
import subprocess
import shutil
import time

root = Path.cwd()
base = root / "08_functional_annotation/COG/global_batches"
base.mkdir(parents=True, exist_ok=True)

sources = [
    "COG24_FUNCTION",
    "COG24_CATEGORY",
    "COG24_PATHWAY"
]

cols = [
    "gene_callers_id",
    "source",
    "accession",
    "function",
    "e_value"
]

def run(args):
    subprocess.run([str(x) for x in args], check=True)

def integrity(db):
    with sqlite3.connect(f"file:{db}?mode=ro", uri=True) as con:
        assert con.execute(
            "PRAGMA integrity_check"
        ).fetchall() == [("ok",)]

def normalize(path):
    df = pd.read_csv(
        path, sep="\t",
        dtype=str, keep_default_na=False
    )[cols].copy()

    df["gene_callers_id"] = df["gene_callers_id"].astype(int)
    df["e_value"] = df["e_value"].map(Decimal)

    return Counter(df.itertuples(index=False, name=None))

validated = {
    "20110509_Bin_30_1",
    "20120524_Bin_96_2",
    "20100511_Bin_60"
}

databases = sorted((root / "03_contigs_db").glob("*.db"))
assert len(databases) == 48

pending = []

for db in databases:
    integrity(db)

    with sqlite3.connect(f"file:{db}?mode=ro", uri=True) as con:
        existing = {
            r[0] for r in con.execute(
                "SELECT DISTINCT source FROM gene_functions"
            )
        }

    marker = base / f"{db.stem}.done"

    if db.stem in validated or marker.exists():
        assert set(sources).issubset(existing), db
        print("SKIP :", db.stem, flush=True)
    else:
        pending.append(db)

print("Genomes restants :", len(pending), flush=True)

start = time.monotonic()

for offset in range(0, len(pending), 3):

    group = pending[offset:offset+3]
    number = offset // 3 + 1

    folder = base / (
        "batch_" + "__".join(db.stem for db in group)
    )
    folder.mkdir(exist_ok=True)

    print(
        f"\n=== LOT {number}/{(len(pending)+2)//3} ===",
        flush=True
    )

    batch_start = time.monotonic()
    mapping = []
    records = []
    gid = 0

    for db in group:

        faa = folder / f"{db.stem}.faa"

        run([
            "anvi-get-sequences-for-gene-calls",
            "-c", db,
            "--get-aa-sequences",
            "--defline-format", "{gene_caller_id}",
            "-o", faa
        ])

        seen = set()

        for record in SeqIO.parse(faa, "fasta"):

            local_id = int(record.id)

            assert local_id not in seen
            assert len(record.seq) > 0

            seen.add(local_id)

            mapping.append({
                "global_gene_id": gid,
                "genome_id": db.stem,
                "gene_callers_id": local_id
            })

            record.id = str(gid)
            record.name = str(gid)
            record.description = ""

            records.append(record)
            gid += 1

        assert seen

    mapping = pd.DataFrame(mapping)

    mapping.to_csv(
        folder / "gene_id_mapping.tsv",
        sep="\t", index=False
    )

    fasta = folder / "batch.faa"

    SeqIO.write(records, fasta, "fasta")

    output = folder / "batch_COG24.tsv"

    run([
        "anvi-run-ncbi-cogs",
        "-f", fasta,
        "-o", output,
        "--cog-version", "COG24",
        "--search-with", "diamond",
        "-T", "4"
    ])

    df = pd.read_csv(
        output, sep="\t",
        dtype=str, keep_default_na=False
    )

    df = df.rename(
        columns={"gene_callers_id": "global_gene_id"}
    )

    df["global_gene_id"] = df["global_gene_id"].astype(int)

    merged = df.merge(
        mapping,
        on="global_gene_id",
        how="left",
        validate="many_to_one",
        indicator=True
    )

    assert (merged["_merge"] == "both").all()
    assert len(merged) == len(df)

    for db in group:

        genome = db.stem

        annotations = merged.loc[
            merged["genome_id"] == genome, cols
        ].copy()

        assert set(sources).issubset(
            set(annotations["source"])
        )

        tsv = folder / f"{genome}_COG24.tsv"

        annotations.to_csv(tsv, sep="\t", index=False)

        # Importation sur une copie de travail
        temp_db = folder / f"{genome}_working.db"
        shutil.copy2(db, temp_db)

        run([
            "anvi-import-functions",
            "-c", temp_db,
            "-i", tsv
        ])

        integrity(temp_db)

        exported = folder / f"{genome}_verified.tsv"

        run([
            "anvi-export-functions",
            "-c", temp_db,
            "--annotation-sources", ",".join(sources),
            "-o", exported
        ])

        assert normalize(tsv) == normalize(exported)

        # Remplacement uniquement apres validation
        temp_db.replace(db)

        (base / f"{genome}.done").write_text(
            "PASS\n"
        )

        print(
            f"PASS : {genome} | "
            f"{len(annotations)} annotations",
            flush=True
        )

    print(
        f"LOT TERMINE : "
        f"{(time.monotonic()-batch_start)/60:.2f} min",
        flush=True
    )

print(
    f"\nTemps total : {(time.monotonic()-start)/3600:.2f} h",
    flush=True
)

print("PASS : ALL 48 GENOMES COG24 COMPLETED")
