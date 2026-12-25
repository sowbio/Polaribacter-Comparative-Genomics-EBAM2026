from pathlib import Path
import sqlite3
import pandas as pd

root = Path("07_pangenome")

pan_path = (
    root / "global/Polaribacter_48"
    / "Polaribacter_48-PAN.db"
)

storage_path = (
    root / "genomes_storage"
    / "Polaribacter_48-GENOMES.db"
)

outdir = root / "statistics/composition"
outdir.mkdir(parents=True, exist_ok=True)

def connect(path):
    assert path.is_file(), path
    return sqlite3.connect(
        path.resolve().as_uri() + "?mode=ro",
        uri=True
    )

pan = connect(pan_path)
storage = connect(storage_path)

print("========== DATABASE VALIDATION ==========")

for conn in [pan, storage]:
    assert conn.execute(
        "PRAGMA integrity_check"
    ).fetchall() == [("ok",)]

genomes = {
    row[0] for row in storage.execute(
        "SELECT genome_name FROM genome_info"
    )
}

n_genomes = len(genomes)
assert n_genomes == 48

print("Genomes:", n_genomes)
print("SQLite integrity: PASS")

print("\n========== CLUSTER MEMBERSHIP ==========")

membership = pd.read_sql_query("""
    SELECT gene_cluster_id,
           genome_name,
           gene_caller_id
    FROM gene_clusters
""", pan)

assert len(membership) == 106539

assert not membership.duplicated(
    ["genome_name", "gene_caller_id"]
).any()

assert set(membership["genome_name"]) == genomes

assert membership["gene_cluster_id"].nunique() == 9312

print("Clustered proteins:", len(membership))
print("Gene clusters:", 9312)

print("\n========== COPY NUMBER ==========")

copies = (
    membership
    .groupby(["gene_cluster_id", "genome_name"])
    .size()
    .rename("copy_number")
    .reset_index()
)

assert len(copies) == 101764
assert copies["copy_number"].sum() == 106539

print("Occupied pairs:", len(copies))

print("\n========== CLUSTER STATISTICS ==========")

stats = (
    copies.groupby("gene_cluster_id")
    .agg(
        genomes_present=("genome_name", "size"),
        total_gene_copies=("copy_number", "sum"),
        multicopy_genomes=(
            "copy_number",
            lambda x: (x > 1).sum()
        ),
        max_copies_per_genome=("copy_number", "max")
    )
    .reset_index()
)

stats["genomes_absent"] = (
    n_genomes - stats["genomes_present"]
)

stats["prevalence_percent"] = (
    100 * stats["genomes_present"] / n_genomes
)

stats["extra_gene_copies"] = (
    stats["total_gene_copies"]
    - stats["genomes_present"]
)

stats = stats[[
    "gene_cluster_id",
    "genomes_present",
    "genomes_absent",
    "prevalence_percent",
    "total_gene_copies",
    "multicopy_genomes",
    "max_copies_per_genome",
    "extra_gene_copies"
]]

assert len(stats) == 9312
assert stats["gene_cluster_id"].is_unique
assert stats["genomes_present"].between(1, 48).all()
assert stats["total_gene_copies"].sum() == 106539
assert stats["genomes_present"].sum() == 101764
assert stats["genomes_absent"].sum() == 345212
assert stats["extra_gene_copies"].sum() == 4775

print("Cluster statistics: PASS")

print("\n========== MATRIX AUDIT ==========")

expected = {
    (row.gene_cluster_id, row.genome_name):
    int(row.copy_number)
    for row in copies.itertuples(index=False)
}

cluster_ids = set(stats["gene_cluster_id"])

for table in [
    "gene_cluster_frequencies",
    "gene_cluster_presence_absence"
]:

    observed = {}
    seen = set()

    for cluster, genome, value in pan.execute(
        f"SELECT item, layer, value FROM {table}"
    ):

        pair = (cluster, genome)

        assert pair not in seen
        assert cluster in cluster_ids
        assert genome in genomes
        assert value >= 0
        assert int(value) == value

        seen.add(pair)

        if value > 0:
            observed[pair] = int(value)

    assert len(seen) == 9312 * 48

    if table == "gene_cluster_frequencies":
        assert observed == expected

    else:
        assert observed == {
            pair: 1 for pair in expected
        }

    print(f"PASS | {table} | {len(seen)} cells")

    del observed, seen

print("\n========== DESCRIPTIVE STATISTICS ==========")

print(
    stats.drop(columns="gene_cluster_id")
    .describe()
    .round(3)
    .to_string()
)

print("\n========== EXPORT ==========")

stats.to_csv(
    outdir / "PAN_cluster_statistics.tsv",
    sep="\t",
    index=False,
    float_format="%.8f"
)

copies.to_csv(
    outdir / "PAN_cluster_genome_copy_numbers.tsv",
    sep="\t",
    index=False
)

pan.close()
storage.close()

print("\n========== FINAL SUMMARY ==========")
print("Genomes: 48")
print("Gene clusters: 9312")
print("Clustered proteins: 106539")
print("Occupied pairs: 101764")
print("Absent pairs: 345212")
print("Extra gene copies: 4775")
print("Frequency matrix: PASS")
print("Presence-absence matrix: PASS")
print("Exported TSV files: 2")

print("\nPASS : PAN CLUSTER STATISTICS")
