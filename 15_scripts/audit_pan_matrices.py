from pathlib import Path
from collections import Counter
import sqlite3

root = Path("07_pangenome")

pan_path = (
    root / "global/Polaribacter_48"
    / "Polaribacter_48-PAN.db"
)

storage_path = (
    root / "genomes_storage"
    / "Polaribacter_48-GENOMES.db"
)

def connect(path):
    return sqlite3.connect(
        path.resolve().as_uri() + "?mode=ro",
        uri=True
    )

pan = connect(pan_path)
storage = connect(storage_path)

genomes = {
    row[0] for row in storage.execute(
        "SELECT genome_name FROM genome_info"
    )
}

clusters = {
    row[0] for row in pan.execute(
        "SELECT DISTINCT gene_cluster_id FROM gene_clusters"
    )
}

expected = Counter(
    pan.execute("""
        SELECT gene_cluster_id, genome_name
        FROM gene_clusters
    """).fetchall()
)

expected_keys = {
    (cluster, genome)
    for cluster in clusters
    for genome in genomes
}

print("========== PANGENOME MATRIX AUDIT ==========")
print("Genomes:", len(genomes))
print("Gene clusters:", len(clusters))
print("Expected matrix cells:", len(expected_keys))
print("Gene memberships:", sum(expected.values()))

assert len(genomes) == 48
assert len(clusters) == 9312
assert sum(expected.values()) == 106539
assert set(expected).issubset(expected_keys)

def load_matrix(table):

    rows = pan.execute(
        f"SELECT item, layer, value FROM {table}"
    ).fetchall()

    matrix = {}
    duplicates = 0

    for item, layer, value in rows:

        key = (item, layer)

        if key in matrix:
            duplicates += 1

        assert value is not None
        assert value >= 0
        assert int(value) == value

        matrix[key] = int(value)

    missing = expected_keys - set(matrix)
    unexpected = set(matrix) - expected_keys

    print("\nTable:", table)
    print("Rows:", len(rows))
    print("Unique cells:", len(matrix))
    print("Duplicate cells:", duplicates)
    print("Missing cells:", len(missing))
    print("Unexpected cells:", len(unexpected))

    assert duplicates == 0
    assert not missing
    assert not unexpected

    return matrix

frequency = load_matrix(
    "gene_cluster_frequencies"
)

presence = load_matrix(
    "gene_cluster_presence_absence"
)

print("\n========== MATRIX CONSISTENCY ==========")

frequency_errors = 0
presence_errors = 0
cross_matrix_errors = 0

for key in expected_keys:

    expected_frequency = expected.get(key, 0)
    expected_presence = int(expected_frequency > 0)

    if frequency[key] != expected_frequency:
        frequency_errors += 1

    if presence[key] != expected_presence:
        presence_errors += 1

    if presence[key] != int(frequency[key] > 0):
        cross_matrix_errors += 1

print("Frequency mismatches:", frequency_errors)
print("Presence mismatches:", presence_errors)
print("Cross-matrix mismatches:", cross_matrix_errors)

print("Total gene copies:", sum(frequency.values()))
print("Occupied cells:", sum(presence.values()))
print("Absent cells:", len(presence) - sum(presence.values()))

assert frequency_errors == 0
assert presence_errors == 0
assert cross_matrix_errors == 0
assert sum(frequency.values()) == 106539
assert set(presence.values()).issubset({0, 1})

pan.close()
storage.close()

print("\nPASS : PANGENOME MATRIX AUDIT")
