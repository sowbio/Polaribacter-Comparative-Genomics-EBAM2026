from pathlib import Path
import pandas as pd
import sqlite3
import hashlib

root = Path("07_pangenome")
meta = root / "metadata"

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

def read_table(path):
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

pan = connect(pan_path)
storage = connect(storage_path)

pan_names = {
    row[0] for row in pan.execute(
        "SELECT DISTINCT genome_name FROM gene_clusters"
    )
}

storage_names = {
    row[0] for row in storage.execute(
        "SELECT genome_name FROM genome_info"
    )
}

assert len(pan_names) == 48
assert pan_names == storage_names

print("========== GENOME IDENTIFIER AUDIT ==========")
print("PAN.db genomes:", len(pan_names))
print("GENOMES.db genomes:", len(storage_names))
print("Database genome names: IDENTICAL")

complete = read_table(
    meta / "pan_layers_complete.tsv"
).set_index("name")

assert complete.shape == (48, 16)
assert complete.index.is_unique
assert complete.columns.is_unique
assert set(complete.index) == pan_names
assert not complete.eq("").any().any()

groups = {
    "classification": 3,
    "quality": 5,
    "genome_features": 5,
    "taxonomy": 3
}

print("\n========== GROUP FILE AUDIT ==========")

combined_columns = []

for group, expected_columns in groups.items():

    table = read_table(
        meta / f"pan_layers_{group}.tsv"
    ).set_index("name")

    assert table.shape == (48, expected_columns)
    assert table.index.is_unique
    assert table.columns.is_unique
    assert set(table.index) == pan_names
    assert not table.eq("").any().any()

    reference = complete.loc[
        table.index, table.columns
    ]

    pd.testing.assert_frame_equal(
        table,
        reference
    )

    combined_columns.extend(table.columns)

    print(
        f"PASS | {group} | "
        f"{table.shape[0]} genomes | "
        f"{table.shape[1]} variables"
    )

assert len(set(combined_columns)) == 16
assert set(combined_columns) == set(complete.columns)

print("\n========== ORIGINAL DATA AUDIT ==========")

mapping = read_table(
    meta / "pan_genome_ID_mapping.tsv"
)

qc = read_table(
    Path("04_quality_control")
    / "genome_QC_taxonomy_master.tsv"
)

external = read_table(
    Path("00_metadata/external-genomes.tsv")
)

assert len(mapping) == 48
assert mapping["name"].is_unique
assert mapping["genome_id"].is_unique
assert qc["genome_id"].is_unique
assert set(mapping["name"]) == pan_names

pd.testing.assert_frame_equal(
    mapping[["name", "contigs_db_path"]]
    .sort_values("name").reset_index(drop=True),
    external[["name", "contigs_db_path"]]
    .sort_values("name").reset_index(drop=True)
)

assert all(
    Path(path).stem == genome_id
    for path, genome_id in zip(
        mapping["contigs_db_path"],
        mapping["genome_id"]
    )
)

reference = mapping.merge(
    qc,
    on="genome_id",
    validate="one_to_one"
).set_index("name")

assert set(reference.index) == pan_names

reference = reference.loc[complete.index]

numeric = {
    "Completeness_pct": "completeness",
    "Redundancy_pct": "redundancy",
    "N50_bp": "N50_bp",
    "Contig_count": "num_contigs",
    "Assembly_size_Mbp": "genome_size_Mbp",
    "Estimated_size_Mbp": "estimated_genome_size_Mbp",
    "GC_pct": "GC_percent",
    "Coding_gene_count": "num_genes",
    "Gene_density": "genes_per_Mbp",
    "Taxonomic_support_pct": "taxonomic_support_percent"
}

for target, source in numeric.items():

    observed = pd.to_numeric(
        complete[target], errors="raise"
    )

    expected = pd.to_numeric(
        reference[source], errors="raise"
    )

    pd.testing.assert_series_equal(
        observed,
        expected,
        check_names=False,
        check_dtype=False,
        check_exact=True
    )

    print(f"PASS | {target} | 48/48 values")

def is_missing(value):
    return str(value).strip().lower() in {
        "", "na", "nan", "n/a", "null"
    }

categorical = {
    "Clade": reference["clade"].replace({
        "unassigned": "Unassigned"
    }),
    "Genome_type": reference["genome_type"].replace({
        "isolate": "Isolate"
    }),
    "Sampling_year": reference["year"].map(
        lambda x: "Unknown"
        if is_missing(x) else f"Y{int(float(x))}"
    ),
    "GTDB_genus": reference["t_genus"].map(
        lambda x: "Unresolved"
        if is_missing(x) else x
    ),
    "GTDB_species": reference["t_species"].map(
        lambda x: "Unresolved"
        if is_missing(x) else x
    ),
    "Quality_group": reference.apply(
        lambda row: "Strict"
        if row["pass_strict"].lower() == "true"
        else "Filtered_only"
        if row["pass_filtered"].lower() == "true"
        else "Below_filter",
        axis=1
    )
}

for target, expected in categorical.items():

    pd.testing.assert_series_equal(
        complete[target],
        expected,
        check_names=False
    )

    print(f"PASS | {target} | 48/48 values")

print("\n========== DATABASE PROTECTION AUDIT ==========")

backup = root / "backups/post_construction"

for path in [pan_path, storage_path]:

    original_hash = hashlib.sha256(
        path.read_bytes()
    ).hexdigest()

    backup_hash = hashlib.sha256(
        (backup / path.name).read_bytes()
    ).hexdigest()

    assert original_hash == backup_hash

    print(f"UNCHANGED | {path.name}")

pan.close()
storage.close()

print("\n========== FINAL SUMMARY ==========")
print("Genomes validated: 48/48")
print("Metadata variables validated: 16/16")
print("Metadata values validated: 768/768")
print("Metadata groups validated: 4/4")
print("Genome ID mapping: PASS")
print("Original data consistency: PASS")
print("Database protection: PASS")

print("\nPASS : PAN METADATA AUDIT")
