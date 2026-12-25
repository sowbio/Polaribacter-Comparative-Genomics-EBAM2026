from pathlib import Path
from collections import Counter
import sqlite3

root = Path.cwd()

db_dir = root / "03_contigs_db"

backup_dir = (
    root / "08_functional_annotation"
    / "backups/pre_batch"
)

excluded = {
    "self",
    "gene_functions",
    "sqlite_sequence"
}

def connect(path):
    return sqlite3.connect(
        path.resolve().as_uri() + "?mode=ro",
        uri=True
    )

def tables(conn):
    return {
        r[0] for r in conn.execute("""
            SELECT name FROM sqlite_master
            WHERE type = 'table'
        """)
    }

databases = sorted(db_dir.glob("*.db"))

assert len(databases) == 48

validated = 0

for db in databases:

    backup = backup_dir / db.name

    assert backup.exists(), db.name

    with connect(db) as current, \
         connect(backup) as original:

        assert current.execute(
            "PRAGMA integrity_check"
        ).fetchall() == [("ok",)]

        current_tables = tables(current) - excluded
        original_tables = tables(original) - excluded

        assert current_tables == original_tables, (
            f"Table inventory changed: {db.name}"
        )

        for table in sorted(original_tables):

            name = '"' + table.replace('"', '""') + '"'

            before = Counter(
                original.execute(
                    f"SELECT * FROM {name}"
                ).fetchall()
            )

            after = Counter(
                current.execute(
                    f"SELECT * FROM {name}"
                ).fetchall()
            )

            assert before == after, (
                f"Modified table: {db.name} / {table}"
            )

    validated += 1

    print(
        f"PASS : {db.stem} | "
        f"{len(original_tables)} tables identical"
    )

assert validated == 48

print("\n========== FINAL VALIDATION ==========")
print(f"Genomes validated: {validated}/48")
print("Non-annotation tables: IDENTICAL")
print("SQLite integrity: PASS")
print("PASS : WP3.01 FINAL VALIDATION")
