from pathlib import Path
from collections import Counter
import sqlite3
import shutil
import subprocess
import time
import os

root = Path.cwd()

db_dir = root / "03_contigs_db"

backup_dir = (
    root / "08_functional_annotation"
    / "backups/post_COG24"
)

run_dir = (
    root / "08_functional_annotation"
    / "KEGG/global_runs"
)

run_dir.mkdir(parents=True, exist_ok=True)

pilot = "20110509_Bin_30_1"

sources = (
    "KOfam",
    "KEGG_Module",
    "KEGG_Class",
    "KEGG_BRITE"
)

def connect(db):
    return sqlite3.connect(
        db.resolve().as_uri() + "?mode=ro",
        uri=True
    )

def integrity(db):
    with connect(db) as conn:
        return conn.execute(
            "PRAGMA integrity_check"
        ).fetchall() == [("ok",)]

def existing_annotations(db):
    with connect(db) as conn:
        rows = conn.execute("""
            SELECT gene_callers_id, source,
                   accession, function, e_value
            FROM gene_functions
            WHERE source NOT IN (?, ?, ?, ?)
        """, sources).fetchall()

    return Counter(rows)

def proteins(db):
    with connect(db) as conn:
        rows = conn.execute("""
            SELECT gene_callers_id, sequence
            FROM gene_amino_acid_sequences
        """).fetchall()

    return Counter(rows)

def kegg_counts(db):
    with connect(db) as conn:
        return {
            source: conn.execute("""
                SELECT COUNT(*)
                FROM gene_functions
                WHERE source = ?
            """, (source,)).fetchone()[0]
            for source in sources
        }

def validate(db, backup):

    assert integrity(db), (
        f"SQLite integrity failure: {db.name}"
    )

    assert existing_annotations(db) == \
        existing_annotations(backup), (
        f"Existing annotations changed: {db.name}"
    )

    assert proteins(db) == proteins(backup), (
        f"Protein sequences changed: {db.name}"
    )

    counts = kegg_counts(db)

    assert counts["KOfam"] > 0, (
        f"No KOfam annotations: {db.name}"
    )

    return counts

databases = sorted(db_dir.glob("*.db"))

assert len(databases) == 48
assert len(list(backup_dir.glob("*.db"))) == 48

pending = []
completed = 0

for db in databases:

    backup = backup_dir / db.name
    marker = run_dir / f"{db.stem}.done"

    assert backup.exists()

    if db.stem == pilot or marker.exists():

        validate(db, backup)

        if db.stem == pilot:
            assert kegg_counts(db) == kegg_counts(backup)

        completed += 1
        print(f"ALREADY VALIDATED : {db.stem}")

    else:
        pending.append(db)

print("\n========== KEGG GLOBAL ==========")
print(f"Total genomes : {len(databases)}")
print(f"Completed     : {completed}")
print(f"Pending       : {len(pending)}")
print("Threads       : 4")

start = time.monotonic()

for index, db in enumerate(pending, 1):

    genome_start = time.monotonic()

    backup = backup_dir / db.name
    work = run_dir / f"{db.stem}.working.db"
    marker = run_dir / f"{db.stem}.done"

    print(
        f"\n=== GENOME {index}/{len(pending)} "
        f": {db.stem} ===",
        flush=True
    )

    assert integrity(db)
    assert existing_annotations(db) == \
        existing_annotations(backup)
    assert proteins(db) == proteins(backup)

    if work.exists():
        archive = run_dir / (
            f"{db.stem}.interrupted_"
            f"{time.time_ns()}.db"
        )
        work.rename(archive)

    shutil.copy2(backup, work)

    command = [
        "anvi-run-kegg-kofams",
        "-c", str(work),
        "-T", "4"
    ]

    subprocess.run(command, check=True)

    counts = validate(work, backup)

    os.replace(work, db)

    assert validate(db, backup) == counts

    marker.write_text("PASS\n")

    completed += 1

    duration = (
        time.monotonic() - genome_start
    ) / 60

    print(f"PASS : {db.stem}")

    for source, count in counts.items():
        print(f"  {source}: {count}")

    print("  Existing annotations: IDENTICAL")
    print("  Protein sequences: IDENTICAL")
    print("  SQLite integrity: PASS")
    print(f"  Duration: {duration:.2f} min")
    print(f"  Global progress: {completed}/48")

    elapsed = time.monotonic() - start
    remaining = len(pending) - index

    eta = elapsed / index * remaining / 3600

    print(f"  Estimated remaining: {eta:.2f} h")

print("\n========== FINAL VALIDATION ==========")

for db in databases:
    validate(db, backup_dir / db.name)

assert completed == 48

print(f"Genomes validated: {completed}/48")
print(
    f"Total duration: "
    f"{(time.monotonic()-start)/3600:.2f} h"
)

print("PASS : ALL 48 GENOMES KEGG COMPLETED")
