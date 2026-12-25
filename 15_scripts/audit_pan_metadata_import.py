from pathlib import Path
from collections import Counter
from decimal import Decimal
import sqlite3
import pandas as pd
import filecmp

root = Path("07_pangenome")

original_path = (
    root / "global/Polaribacter_48"
    / "Polaribacter_48-PAN.db"
)

test_path = (
    root / "metadata/import_test"
    / "Polaribacter_48-PAN.db"
)

backup_path = (
    root / "backups/post_construction"
    / "Polaribacter_48-PAN.db"
)

storage_path = (
    root / "genomes_storage"
    / "Polaribacter_48-GENOMES.db"
)

storage_backup = (
    root / "backups/post_construction"
    / "Polaribacter_48-GENOMES.db"
)

def connect(path):
    assert path.is_file(), path

    return sqlite3.connect(
        path.resolve().as_uri() + "?mode=ro",
        uri=True
    )

original = connect(original_path)
test = connect(test_path)

print("========== DATABASE INTEGRITY ==========")

for label, conn in [
    ("Original PAN.db", original),
    ("Imported PAN.db", test)
]:

    result = conn.execute(
        "PRAGMA integrity_check"
    ).fetchall()

    assert result == [("ok",)]

    print(f"PASS | {label}")

assert filecmp.cmp(
    original_path,
    backup_path,
    shallow=False
)

assert filecmp.cmp(
    storage_path,
    storage_backup,
    shallow=False
)

print("Original PAN.db: UNCHANGED")
print("GENOMES.db: UNCHANGED")

def tables(conn):
    return {
        row[0] for row in conn.execute("""
            SELECT name
            FROM sqlite_master
            WHERE type = 'table'
        """)
    }

original_tables = tables(original)
test_tables = tables(test)

assert original_tables == test_tables

print("\n========== TABLE STRUCTURE AUDIT ==========")

for table in sorted(original_tables):

    schema_original = original.execute(
        f'PRAGMA table_info("{table}")'
    ).fetchall()

    schema_test = test.execute(
        f'PRAGMA table_info("{table}")'
    ).fetchall()

    assert schema_original == schema_test, table

print("Table inventory: IDENTICAL")
print("Table column structures: IDENTICAL")

print("\n========== PANGENOME CONTENT AUDIT ==========")

excluded = {
    "layer_additional_data",
    "self",
    "sqlite_sequence"
}

checked = 0

for table in sorted(original_tables - excluded):

    before = Counter(
        original.execute(
            f'SELECT * FROM "{table}"'
        )
    )

    after = Counter(
        test.execute(
            f'SELECT * FROM "{table}"'
        )
    )

    assert before == after, table

    print(
        f"PASS | {table} | "
        f"{sum(before.values())} rows identical"
    )

    checked += 1

    del before, after

print("\n========== NATIVE METADATA AUDIT ==========")

before = Counter(
    original.execute(
        "SELECT * FROM layer_additional_data"
    )
)

after = Counter(
    test.execute(
        "SELECT * FROM layer_additional_data"
    )
)

assert sum(before.values()) == 432
assert sum(after.values()) == 1200

removed = before - after

assert not removed

print("Original metadata rows: 432")
print("Preserved metadata rows: 432")
print("Removed metadata rows: 0")
print("Total metadata rows: 1200")

print("\n========== NEW METADATA AUDIT ==========")

schema = test.execute(
    "PRAGMA table_info(layer_additional_data)"
).fetchall()

columns = [row[1] for row in schema]

print("Table columns:", columns)

required = {
    "item_name",
    "data_key",
    "data_value",
    "data_type",
    "data_group"
}

assert required.issubset(columns)

groups = {
    "classification": 3,
    "quality": 5,
    "genome_features": 5,
    "taxonomy": 3
}

string_keys = {
    "Clade",
    "Genome_type",
    "Sampling_year",
    "Quality_group",
    "GTDB_genus",
    "GTDB_species"
}

integer_keys = {
    "N50_bp",
    "Contig_count",
    "Coding_gene_count"
}

validated = 0

for group, expected_count in groups.items():

    reference = pd.read_csv(
        root / "metadata"
        / f"pan_layers_{group}.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False
    ).set_index("name")

    assert reference.shape == (
        48, expected_count
    )

    rows = test.execute("""
        SELECT item_name,
               data_key,
               data_value,
               data_type
        FROM layer_additional_data
        WHERE data_group = ?
    """, (group,)).fetchall()

    assert len(rows) == 48 * expected_count

    observed = {}

    for name, key, value, dtype in rows:

        pair = (name, key)

        assert pair not in observed, pair

        observed[pair] = (value, dtype)

    expected_pairs = {
        (name, key)
        for name in reference.index
        for key in reference.columns
    }

    assert set(observed) == expected_pairs

    for name, key in expected_pairs:

        value, dtype = observed[(name, key)]
        expected = reference.loc[name, key]

        if key in string_keys:

            assert dtype == "str"
            assert str(value) == expected

        else:

            expected_type = (
                "int" if key in integer_keys
                else "float"
            )

            assert dtype == expected_type

            assert Decimal(str(value)) == (
                Decimal(expected)
            ), (name, key, value, expected)

        validated += 1

    print(
        f"PASS | {group} | "
        f"{len(rows)} values identical"
    )

assert validated == 768

print("\n========== INTERNAL METADATA CHANGES ==========")

old_self = Counter(
    original.execute("SELECT * FROM self")
)

new_self = Counter(
    test.execute("SELECT * FROM self")
)

print("Removed internal metadata:", list(
    (old_self - new_self).elements()
))

print("Added internal metadata:", list(
    (new_self - old_self).elements()
))

original.close()
test.close()

print("\n========== FINAL SUMMARY ==========")
print("Database integrity: PASS")
print("Original databases: UNCHANGED")
print("Non-excluded tables validated:", checked)
print("Native metadata preserved: 432/432")
print("New metadata validated: 768/768")
print("Total layer metadata: 1200")
print("Metadata duplicates: 0")
print("Metadata types: PASS")

print("\nPASS : PAN METADATA IMPORT AUDIT")
