from pathlib import Path
from collections import Counter
import sqlite3
import hashlib
import shutil
import subprocess
import time
import json
import sys
import platform
import pandas as pd

# ============================================================
# CONFIGURATION
# ============================================================

START = time.time()

ROOT = Path.cwd()
PAN_ROOT = Path("07_pangenome")

PAN = (
    PAN_ROOT / "global/Polaribacter_48/"
    "Polaribacter_48-PAN.db"
)

STORAGE = (
    PAN_ROOT / "genomes_storage/"
    "Polaribacter_48-GENOMES.db"
)

OUT = PAN_ROOT / "final_exports"

WP4 = Path(
    "08_functional_annotation/WP4_inputs"
)

AUDIT = OUT / "audit"
SEQ = OUT / "sequences"
TABLES = OUT / "tables"
COLLECTIONS = OUT / "collections"
HTML = OUT / "html"
WORK = OUT / "working_database"

for folder in [
    OUT, WP4, AUDIT, SEQ,
    TABLES, COLLECTIONS, HTML, WORK
]:
    folder.mkdir(
        parents=True, exist_ok=True
    )

CLADES = [
    "1-a", "1-b", "2-a",
    "2-b", "3-a", "3-b"
]

exports = []

def section(title):

    print(
        "\n" + "=" * 70
    )

    print(title)

    print(
        "=" * 70,
        flush=True
    )

def connect(path):

    return sqlite3.connect(
        path.resolve().as_uri() +
        "?mode=ro",
        uri=True
    )

def sha256(path):

    h = hashlib.sha256()

    with open(path, "rb") as f:

        for chunk in iter(
            lambda: f.read(1048576),
            b""
        ):
            h.update(chunk)

    return h.hexdigest()

def export(df, path):

    df.to_csv(
        path,
        sep="\t",
        index=False
    )

    assert path.is_file()
    assert path.stat().st_size > 0

    exports.append(path)

    print(
        f"EXPORT: {path} | "
        f"{len(df)} rows",
        flush=True
    )

def run(command):

    print(
        "\nCOMMAND:",
        " ".join(map(str, command)),
        flush=True
    )

    subprocess.run(
        list(map(str, command)),
        check=True
    )

# ============================================================
# WP3.11A - DATABASE AUDIT
# ============================================================

section("WP3.11A - DATABASE AUDIT")

mapping = pd.read_csv(
    PAN_ROOT / "metadata/"
    "pan_genome_ID_mapping.tsv",
    sep="\t"
)

assert len(mapping) == 48
assert mapping["name"].is_unique

contigs = [
    Path(p)
    for p in mapping["contigs_db_path"]
]

assert len(set(contigs)) == 48

independent = []

for clade in CLADES:

    folder = (
        PAN_ROOT / "clade_pangenomes" /
        f"Clade_{clade}"
    )

    local_pan = list(
        (folder / "PAN").glob("*-PAN.db")
    )

    local_storage = list(
        folder.glob("*-GENOMES.db")
    )

    assert len(local_pan) == 1
    assert len(local_storage) == 1

    independent.extend(
        local_pan + local_storage
    )

databases = [
    PAN, STORAGE
] + independent + contigs

assert len(databases) == 62

hashes = {}
records = []

for path in databases:

    assert path.is_file(), path

    with connect(path) as con:

        integrity = con.execute(
            "PRAGMA integrity_check"
        ).fetchone()[0]

    assert integrity == "ok", path

    digest = sha256(path)

    hashes[path] = digest

    records.append({
        "database": str(path),
        "size_bytes": path.stat().st_size,
        "integrity": integrity,
        "sha256": digest
    })

    print(
        f"PASS : {path}",
        flush=True
    )

export(
    pd.DataFrame(records),
    AUDIT / "WP3_database_integrity.tsv"
)

print("Databases validated: 62/62")
print("PASS : WP3.11A")

# ============================================================
# WP3.11B - CLUSTER EXPORTS
# ============================================================

section("WP3.11B - CLUSTER EXPORTS")

with connect(PAN) as con:

    members = pd.read_sql_query(
        """
        SELECT gene_cluster_id,
               genome_name,
               gene_caller_id
        FROM gene_clusters
        """,
        con
    )

assert len(members) == 106539

assert not members.duplicated([
    "genome_name",
    "gene_caller_id"
]).any()

assert members[
    "gene_cluster_id"
].nunique() == 9312

classification = pd.read_csv(
    PAN_ROOT /
    "statistics/composition/"
    "PAN_cluster_classification.tsv",
    sep="\t"
)

homogeneity = pd.read_csv(
    PAN_ROOT /
    "statistics/homogeneity/"
    "HOM_cluster_details.tsv",
    sep="\t"
)

specific = pd.read_csv(
    PAN_ROOT /
    "statistics/clade_specific/"
    "PAN_clade_specific_cluster_details.tsv",
    sep="\t"
)

prevalence = pd.read_csv(
    PAN_ROOT /
    "statistics/clade_specific/"
    "PAN_clade_prevalence_audited.tsv",
    sep="\t"
)

assert len(classification) == 9312
assert len(homogeneity) == 9312
assert len(prevalence) == 9312
assert len(specific) == 3514

for df in [
    classification,
    homogeneity,
    prevalence,
    specific
]:
    assert df["gene_cluster_id"].is_unique

assert set(
    classification["gene_cluster_id"]
) == set(
    members["gene_cluster_id"]
)

independent_counts = (
    members.groupby("gene_cluster_id")
    .agg(
        audited_gene_copies=(
            "gene_caller_id", "size"
        ),
        audited_genomes_present=(
            "genome_name", "nunique"
        )
    )
    .reset_index()
)

master = homogeneity.merge(
    independent_counts,
    on="gene_cluster_id",
    validate="one_to_one"
)

assert (
    master["total_gene_copies"] ==
    master["audited_gene_copies"]
).all()

assert (
    master["genomes_present"] ==
    master["audited_genomes_present"]
).all()

new_columns = [
    c for c in prevalence.columns
    if c == "gene_cluster_id"
    or c not in master.columns
]

master = master.merge(
    prevalence[new_columns],
    on="gene_cluster_id",
    validate="one_to_one"
)

assert len(master) == 9312

export(
    master,
    TABLES / "PAN_final_cluster_master.tsv"
)

export(
    members,
    TABLES / "PAN_final_gene_membership.tsv"
)

copy_matrix = pd.crosstab(
    members["gene_cluster_id"],
    members["genome_name"]
)

presence_matrix = (
    copy_matrix.gt(0).astype(int)
)

assert copy_matrix.shape == (9312, 48)

assert copy_matrix.to_numpy().sum() == 106539

assert (
    presence_matrix.to_numpy().sum()
    == 101764
)

export(
    copy_matrix.reset_index(),
    TABLES / "PAN_final_copy_matrix.tsv"
)

export(
    presence_matrix.reset_index(),
    TABLES / "PAN_final_presence_matrix.tsv"
)

print("PASS : WP3.11B")

# ============================================================
# WP3.11C - PROTEIN EXPORTS
# ============================================================

section("WP3.11C - PROTEIN EXPORTS")

with connect(STORAGE) as con:

    proteins = pd.read_sql_query(
        """
        SELECT genome_name,
               gene_caller_id,
               aa_sequence,
               partial
        FROM gene_info
        """,
        con
    )

assert len(proteins) == 106541

assert not proteins.duplicated([
    "genome_name",
    "gene_caller_id"
]).any()

assert proteins[
    "aa_sequence"
].notna().all()

assert proteins[
    "aa_sequence"
].str.len().gt(0).all()

proteins["protein_length"] = (
    proteins["aa_sequence"].str.len()
)

proteins["protein_id"] = (
    proteins["genome_name"].astype(str)
    + "__"
    + proteins["gene_caller_id"].astype(str)
)

assert proteins["protein_id"].is_unique

protein_master = proteins.merge(
    members,
    on=[
        "genome_name",
        "gene_caller_id"
    ],
    how="left",
    validate="one_to_one"
)

missing = protein_master[
    protein_master["gene_cluster_id"].isna()
].copy()

assert len(missing) == 2

assert set(zip(
    missing["genome_name"],
    missing["gene_caller_id"]
)) == {
    ("G20100504_Bin_96", 1742),
    ("G20100504_Bin_96", 1746)
}

def write_fasta(df, path):

    count = 0

    with open(path, "w") as f:

        for row in df.itertuples(
            index=False
        ):

            sequence = row.aa_sequence

            f.write(
                f">{row.protein_id}\n"
            )

            for i in range(
                0, len(sequence), 80
            ):

                f.write(
                    sequence[i:i+80] + "\n"
                )

            count += 1

    assert count == len(df)

    with open(path) as f:

        observed = sum(
            line.startswith(">")
            for line in f
        )

    assert observed == count

    exports.append(path)

    print(
        f"FASTA: {path} | "
        f"{count} proteins"
    )

write_fasta(
    protein_master,
    SEQ / "Polaribacter_48_all_proteins.faa"
)

write_fasta(
    protein_master[
        protein_master[
            "gene_cluster_id"
        ].notna()
    ],
    SEQ / "Polaribacter_48_clustered_proteins.faa"
)

write_fasta(
    missing,
    SEQ / "PAN_unclustered_proteins.faa"
)

# Individual proteomes for future CAZyme
# and functional analyses.

proteome_dir = SEQ / "individual_proteomes"

proteome_dir.mkdir(
    parents=True, exist_ok=True
)

for genome, group in protein_master.groupby(
    "genome_name"
):

    write_fasta(
        group,
        proteome_dir / f"{genome}.faa"
    )

export(
    protein_master.drop(
        columns="aa_sequence"
    ),
    TABLES / "PAN_final_protein_mapping.tsv"
)

print("All proteins: 106541")
print("Clustered proteins: 106539")
print("Unclustered proteins: 2")
print("Individual proteomes: 48")

print("PASS : WP3.11C")

# ============================================================
# WP3.11D - FUNCTIONAL ANNOTATIONS
# ============================================================

section("WP3.11D - FUNCTIONAL ANNOTATIONS")

with connect(STORAGE) as con:

    annotations = pd.read_sql_query(
        """
        SELECT genome_name,
               gene_callers_id
                   AS gene_caller_id,
               source,
               accession,
               function,
               e_value
        FROM gene_function_calls
        """,
        con
    )

assert len(annotations) == 339846

assert not annotations.duplicated([
    "genome_name",
    "gene_caller_id",
    "source"
]).any()

protein_keys = protein_master[[
    "genome_name",
    "gene_caller_id",
    "protein_id",
    "gene_cluster_id"
]]

annotations = annotations.merge(
    protein_keys,
    on=[
        "genome_name",
        "gene_caller_id"
    ],
    how="left",
    validate="many_to_one"
)

assert annotations[
    "protein_id"
].notna().all()

export(
    annotations,
    TABLES / "PAN_storage_annotations.tsv"
)

# Recover original annotations from
# the 48 CONTIGS databases.

original_parts = []

for row in mapping.itertuples(
    index=False
):

    path = Path(row.contigs_db_path)

    with connect(path) as con:

        part = pd.read_sql_query(
            """
            SELECT gene_callers_id
                       AS gene_caller_id,
                   source,
                   accession,
                   function,
                   e_value
            FROM gene_functions
            """,
            con
        )

    part.insert(
        0, "genome_name", row.name
    )

    original_parts.append(part)

original = pd.concat(
    original_parts,
    ignore_index=True
)

assert len(original) == 342172

original = original.merge(
    protein_keys,
    on=[
        "genome_name",
        "gene_caller_id"
    ],
    how="left",
    validate="many_to_one"
)

assert original[
    "protein_id"
].notna().all()

export(
    original,
    TABLES / "PAN_original_annotations.tsv"
)

source_summary = (
    original.groupby("source")
    .agg(
        annotation_rows=(
            "protein_id", "size"
        ),
        annotated_proteins=(
            "protein_id", "nunique"
        ),
        annotated_clusters=(
            "gene_cluster_id", "nunique"
        )
    )
    .reset_index()
)

export(
    source_summary,
    TABLES / "PAN_annotation_source_summary.tsv"
)

print(
    source_summary.to_string(index=False)
)

# Retain every cluster-accession association.
# No arbitrary majority annotation selection.

cluster_functions = (
    original.dropna(
        subset=[
            "gene_cluster_id",
            "accession"
        ]
    )
    .groupby([
        "gene_cluster_id",
        "source",
        "accession"
    ])
    .agg(
        supporting_proteins=(
            "protein_id", "nunique"
        ),
        supporting_genomes=(
            "genome_name", "nunique"
        )
    )
    .reset_index()
)

cluster_functions = (
    cluster_functions.merge(
        master[[
            "gene_cluster_id",
            "total_gene_copies",
            "genomes_present"
        ]],
        on="gene_cluster_id",
        validate="many_to_one"
    )
)

cluster_functions[
    "protein_support_pct"
] = (
    100 *
    cluster_functions["supporting_proteins"]
    /
    cluster_functions["total_gene_copies"]
)

export(
    cluster_functions,
    TABLES /
    "PAN_cluster_functional_associations.tsv"
)

print("PASS : WP3.11D")

# ============================================================
# WP3.11E - ANVIO COLLECTIONS
# ============================================================

section("WP3.11E - COLLECTIONS")

working_pan = (
    WORK / "Polaribacter_48-export-PAN.db"
)

# Recreate a clean working copy.
# Original database is never modified.

shutil.copy2(
    PAN,
    working_pan
)

assert sha256(working_pan) == hashes[PAN]

collection = master[[
    "gene_cluster_id",
    "pan_category"
]].copy()

assert len(collection) == 9312

category_path = (
    COLLECTIONS /
    "PAN_category_collection.tsv"
)

collection.to_csv(
    category_path,
    sep="\t",
    index=False,
    header=False
)

clade_collection = specific[[
    "gene_cluster_id",
    "clade"
]].copy()

clade_collection["clade"] = (
    "Clade_" +
    clade_collection["clade"]
    .str.replace("-", "_", regex=False)
)

clade_path = (
    COLLECTIONS /
    "PAN_clade_specific_collection.tsv"
)

clade_collection.to_csv(
    clade_path,
    sep="\t",
    index=False,
    header=False
)

run([
    "anvi-import-collection",
    category_path,
    "-p", working_pan,
    "-C", "PAN_CATEGORIES"
])

run([
    "anvi-import-collection",
    clade_path,
    "-p", working_pan,
    "-C", "CLADE_SPECIFIC"
])

with connect(working_pan) as con:

    assert con.execute(
        "PRAGMA integrity_check"
    ).fetchone()[0] == "ok"

assert sha256(PAN) == hashes[PAN]

print("PASS : WP3.11E")

# ============================================================
# WP3.11F - ANVIO HTML SUMMARY
# ============================================================

section("WP3.11F - HTML SUMMARY")

# Use a new directory for every execution
# to avoid overwriting previous summaries.

html_output = (
    HTML /
    time.strftime("PAN_summary_%Y%m%d_%H%M%S")
)

run([
    "anvi-summarize",
    "-p", working_pan,
    "-g", STORAGE,
    "-C", "PAN_CATEGORIES",
    "-o", html_output
])

html_files = list(
    html_output.rglob("*.html")
)

assert len(html_files) >= 1

for path in html_files:

    assert path.stat().st_size > 0

    print("HTML:", path)

print("PASS : WP3.11F")

# ============================================================
# WP3.11G - WP4 INPUTS AND INVENTORY
# ============================================================

section("WP3.11G - WP4 PREPARATION")

inputs = [
    TABLES / "PAN_final_cluster_master.tsv",
    TABLES / "PAN_final_gene_membership.tsv",
    TABLES / "PAN_final_protein_mapping.tsv",
    TABLES / "PAN_final_presence_matrix.tsv",
    TABLES / "PAN_final_copy_matrix.tsv",
    TABLES / "PAN_original_annotations.tsv",
    TABLES / "PAN_storage_annotations.tsv",
    TABLES /
    "PAN_cluster_functional_associations.tsv",
    SEQ / "Polaribacter_48_all_proteins.faa",
    Path(
        "04_quality_control/"
        "genome_QC_taxonomy_master.tsv"
    )
]

input_records = []

# Use an input manifest instead of
# duplicating large datasets.

for path in inputs:

    assert path.is_file()

    input_records.append({
        "filename": path.name,
        "absolute_path": str(path.resolve()),
        "size_bytes": path.stat().st_size,
        "sha256": sha256(path)
    })

export(
    pd.DataFrame(input_records),
    WP4 / "WP4_input_manifest.tsv"
)

# Inventory of generated figures.

figure_records = []

for path in sorted(
    Path("13_figures").rglob("*")
):

    if (
        path.is_file()
        and path.suffix.lower()
        in [".pdf", ".svg", ".png"]
    ):

        figure_records.append({
            "figure": path.stem,
            "format": path.suffix.lower()[1:],
            "directory": str(
                path.parent.parent
            ),
            "path": str(path),
            "size_bytes": path.stat().st_size
        })

figures = pd.DataFrame(
    figure_records
)

assert len(figures) > 0

export(
    figures,
    AUDIT / "WP3_figure_inventory.tsv"
)

figure_summary = (
    figures.groupby([
        "directory", "format"
    ])
    .size()
    .reset_index(name="files")
)

export(
    figure_summary,
    AUDIT / "WP3_figure_summary.tsv"
)

print(
    figure_summary.to_string(index=False)
)

# Verify each figure has all three formats.

figure_groups = (
    figures.groupby([
        "directory", "figure"
    ])["format"]
    .agg(lambda x: set(x))
)

incomplete_figures = [
    key
    for key, formats
    in figure_groups.items()
    if formats != {"pdf", "svg", "png"}
]

# Inventory scripts, logs and statistical tables.

inventory = []

for folder in [
    "00_metadata",
    "04_quality_control",
    "05_phylogenomics",
    "06_ani",
    "07_pangenome",
    "08_functional_annotation",
    "15_scripts",
    "16_logs"
]:

    for path in sorted(
        Path(folder).rglob("*")
    ):

        if not path.is_file():
            continue

        if path.suffix.lower() not in [
            ".tsv", ".py", ".sh",
            ".log", ".nex",
            ".treefile", ".json"
        ]:
            continue

        inventory.append({
            "path": str(path),
            "size_bytes": path.stat().st_size
        })

export(
    pd.DataFrame(inventory),
    AUDIT / "WP3_project_file_inventory.tsv"
)

# Capture computational environment.

environment = {
    "python": sys.version,
    "platform": platform.platform(),
    "pandas": pd.__version__,
    "project_root": str(ROOT),
    "conda_executable": shutil.which("conda"),
    "anvio_executable": shutil.which(
        "anvi-pan-genome"
    )
}

with open(
    AUDIT / "WP3_environment.json",
    "w"
) as f:

    json.dump(
        environment,
        f,
        indent=2
    )

with open(
    AUDIT / "WP3_anvio_version.txt",
    "w"
) as f:

    subprocess.run(
        ["anvi-self-test", "--version"],
        stdout=f,
        stderr=subprocess.STDOUT,
        check=True
    )

print("PASS : WP3.11G")

# ============================================================
# WP3.11H - FINAL VALIDATION
# ============================================================

section("WP3.11H - FINAL VALIDATION")

for path, digest in hashes.items():

    assert sha256(path) == digest, (
        f"Database changed: {path}"
    )

print(
    "Original databases unchanged: 62/62"
)

assert len(master) == 9312
assert len(members) == 106539
assert len(protein_master) == 106541
assert len(missing) == 2
assert len(original) == 342172
assert len(annotations) == 339846

expected_categories = {
    "Core_strict": 270,
    "Soft_core_exclusive": 598,
    "Shell": 2176,
    "Cloud_exclusive": 2158,
    "Genome_specific": 4110
}

assert (
    master["pan_category"]
    .value_counts().to_dict()
    == expected_categories
)

assert len(specific) == 3514

for path in exports:

    assert path.is_file()
    assert path.stat().st_size > 0

summary = {
    "genomes": 48,
    "MAGs": 41,
    "isolates": 7,
    "assigned_genomes": 44,
    "clades": 6,
    "pangenome_clusters": 9312,
    "strict_core": 270,
    "single_copy_core": 76,
    "multicopy_core": 194,
    "soft_core_exclusive": 598,
    "shell": 2176,
    "cloud_exclusive": 2158,
    "genome_specific": 4110,
    "true_singletons": 4013,
    "clade_specific": 3514,
    "all_proteins": 106541,
    "clustered_proteins": 106539,
    "unclustered_proteins": 2,
    "original_annotation_rows": 342172,
    "storage_annotation_rows": 339846,
    "databases_validated": 62,
    "original_databases_modified": 0,
    "scientific_figures_detected": len(
        figure_groups
    ),
    "graphic_files_detected": len(figures),
    "incomplete_figure_sets": len(
        incomplete_figures
    ),
    "visual_inspection": "PENDING",
    "interactive_state": "NOT_VERIFIED",
    "html_summary": str(html_output),
    "computational_status": "PASS"
}

export(
    pd.DataFrame(
        list(summary.items()),
        columns=["metric", "value"]
    ),
    AUDIT / "WP3_final_summary.tsv"
)

print("\n========== FINAL SUMMARY ==========")

for key, value in summary.items():

    print(f"{key}: {value}")

if incomplete_figures:

    print(
        "\nWARNING: Incomplete figure sets"
    )

    for key in incomplete_figures:

        print(key)

print(
    "\nExecution time:",
    round(
        (time.time() - START) / 60,
        2
    ),
    "minutes"
)

for stage in "ABCDEFGH":

    print(f"WP3.11{stage}: PASS")

print("\nPASS : WP3.11 COMPLETE")
print("PASS : WP3 COMPUTATIONAL WORKFLOW")
print("READY : WP4 FUNCTIONAL ANALYSIS")

