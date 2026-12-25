from pathlib import Path
import pandas as pd
import sqlite3

root = Path.cwd()

output = root / "07_pangenome/metadata"
output.mkdir(parents=True, exist_ok=True)

qc = pd.read_csv(
    root / "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

external = pd.read_csv(
    root / "00_metadata/external-genomes.tsv",
    sep="\t"
)

original = pd.read_csv(
    root / "00_metadata/polaribacter_all_genomes.tsv",
    sep="\t"
)

print("========== INPUT VALIDATION ==========")

assert len(qc) == 48
assert len(external) == 48
assert len(original) == 48

assert qc["genome_id"].is_unique
assert original["genome_id"].is_unique
assert external["name"].is_unique

# Recover original genome IDs from CONTIGS.db filenames.

external["genome_id"] = external[
    "contigs_db_path"
].map(lambda x: Path(x).stem)

assert external["genome_id"].is_unique

assert set(qc["genome_id"]) == set(
    external["genome_id"]
)

assert set(qc["genome_id"]) == set(
    original["genome_id"]
)

data = external.merge(
    qc,
    on="genome_id",
    how="inner",
    validate="one_to_one"
)

assert len(data) == 48

print("Input genomes: 48/48")
print("Genome identifiers: UNIQUE")

# Validate exact anvi'o genome names.

storage = (
    root / "07_pangenome/genomes_storage"
    / "Polaribacter_48-GENOMES.db"
)

conn = sqlite3.connect(
    storage.resolve().as_uri() + "?mode=ro",
    uri=True
)

db_genomes = {
    row[0] for row in conn.execute(
        "SELECT genome_name FROM genome_info"
    )
}

conn.close()

assert len(db_genomes) == 48
assert set(data["name"]) == db_genomes

print("GENOMES.db identifiers: IDENTICAL")

# Prepare categorical variables.

valid_clades = {
    "1-a", "1-b",
    "2-a", "2-b",
    "3-a", "3-b"
}

print("\nOriginal clade labels:")
print(data["clade"].value_counts(dropna=False))

def normalize_clade(value):

    if pd.isna(value):
        return "Unassigned"

    value = str(value).strip()

    if value in valid_clades:
        return value

    if value.lower() in {
        "", "na", "nan", "none",
        "unassigned", "unknown",
        "not assigned", "unclassified",
        "not_assigned"
    }:
        return "Unassigned"

    raise ValueError(
        f"Unexpected clade label: {value}"
    )

data["Clade"] = data["clade"].map(
    normalize_clade
)

data["Genome_type"] = (
    data["genome_type"]
    .str.strip()
    .map({
        "MAG": "MAG",
        "isolate": "Isolate"
    })
)

assert data["Genome_type"].notna().all()


def format_year(value):

    if pd.isna(value):
        return "Unknown"

    return f"Y{int(float(value))}"

data["Sampling_year"] = data["year"].map(
    format_year
)

def quality_group(row):

    if str(row["pass_strict"]).lower() == "true":
        return "Strict"

    if str(row["pass_filtered"]).lower() == "true":
        return "Filtered_only"

    return "Below_filter"

data["Quality_group"] = data.apply(
    quality_group,
    axis=1
)

data["GTDB_genus"] = data[
    "t_genus"
].fillna("Unresolved")

data["GTDB_species"] = data[
    "t_species"
].fillna("Unresolved")

# Prepare numerical variables.

numeric_columns = {
    "completeness": "Completeness_pct",
    "redundancy": "Redundancy_pct",
    "N50_bp": "N50_bp",
    "num_contigs": "Contig_count",
    "genome_size_Mbp": "Assembly_size_Mbp",
    "estimated_genome_size_Mbp": "Estimated_size_Mbp",
    "GC_percent": "GC_pct",
    "num_genes": "Coding_gene_count",
    "genes_per_Mbp": "Gene_density",
    "taxonomic_support_percent": "Taxonomic_support_pct"
}

for source, target in numeric_columns.items():

    data[target] = pd.to_numeric(
        data[source],
        errors="raise"
    )

    assert data[target].notna().all(), target

# Validate expected clade composition.

expected_clades = {
    "1-a": 9,
    "1-b": 5,
    "2-a": 11,
    "2-b": 4,
    "3-a": 9,
    "3-b": 6,
    "Unassigned": 4
}

assert data["Clade"].value_counts().to_dict() == (
    expected_clades
)

assert data["Genome_type"].value_counts().to_dict() == {
    "MAG": 41,
    "Isolate": 7
}

assert data["Quality_group"].value_counts().to_dict() == {
    "Strict": 27,
    "Filtered_only": 16,
    "Below_filter": 5
}

# Define metadata groups.

groups = {
    "classification": [
        "Clade",
        "Genome_type",
        "Sampling_year"
    ],
    "quality": [
        "Completeness_pct",
        "Redundancy_pct",
        "N50_bp",
        "Contig_count",
        "Quality_group"
    ],
    "genome_features": [
        "Assembly_size_Mbp",
        "Estimated_size_Mbp",
        "GC_pct",
        "Coding_gene_count",
        "Gene_density"
    ],
    "taxonomy": [
        "GTDB_genus",
        "GTDB_species",
        "Taxonomic_support_pct"
    ]
}

data = data.sort_values(
    ["Clade", "genome_id"]
)

all_columns = []

print("\n========== METADATA EXPORT ==========")

for group, columns in groups.items():

    table = data[["name"] + columns].copy()

    assert table.notna().all().all()
    assert len(table) == 48

    path = output / f"pan_layers_{group}.tsv"

    table.to_csv(
        path,
        sep="\t",
        index=False
    )

    all_columns.extend(columns)

    print(
        f"{path.name}: "
        f"{len(table)} genomes, "
        f"{len(columns)} variables"
    )

data[["name"] + all_columns].to_csv(
    output / "pan_layers_complete.tsv",
    sep="\t",
    index=False
)

data[
    ["genome_id", "name", "contigs_db_path"]
].to_csv(
    output / "pan_genome_ID_mapping.tsv",
    sep="\t",
    index=False
)

print("\n========== CLADE DISTRIBUTION ==========")
print(data["Clade"].value_counts().sort_index())

print("\n========== GENOME TYPES ==========")
print(data["Genome_type"].value_counts())

print("\n========== SAMPLING YEARS ==========")
print(data["Sampling_year"].value_counts())

print("\n========== QUALITY GROUPS ==========")
print(data["Quality_group"].value_counts())

print("\n========== FINAL SUMMARY ==========")
print("Genomes:", len(data))
print("Metadata groups:", len(groups))
print("Metadata variables:", len(all_columns))
print("Genome name matching: PASS")
print("Missing metadata cells: 0")

print("\nPASS : PAN METADATA PREPARATION")
