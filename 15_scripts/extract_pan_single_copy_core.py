from pathlib import Path
import pandas as pd
import sqlite3

root = Path("07_pangenome")

outdir = root / "statistics/single_copy_core"
outdir.mkdir(parents=True, exist_ok=True)

pan_db = (
    root / "global/Polaribacter_48"
    / "Polaribacter_48-PAN.db"
)

storage_db = (
    root / "genomes_storage"
    / "Polaribacter_48-GENOMES.db"
)

print("========== LOADING DATA ==========")

copies = pd.read_csv(
    root / "statistics/composition"
    / "PAN_cluster_genome_copy_numbers.tsv",
    sep="\t"
)

classification = pd.read_csv(
    root / "statistics/composition"
    / "PAN_cluster_classification.tsv",
    sep="\t"
)

assert len(copies) == 101764
assert copies["copy_number"].sum() == 106539

assert not copies.duplicated([
    "gene_cluster_id", "genome_name"
]).any()

matrix = copies.pivot(
    index="gene_cluster_id",
    columns="genome_name",
    values="copy_number"
).fillna(0).astype(int)

assert matrix.shape == (9312, 48)

print("\n========== CORE IDENTIFICATION ==========")

core = (matrix > 0).all(axis=1)

scg = (matrix == 1).all(axis=1)

multicopy_core = core & ~scg

assert core.sum() == 270
assert scg.sum() == 76
assert multicopy_core.sum() == 194

assert not (scg & multicopy_core).any()

assert (scg | multicopy_core).equals(core)

scg_ids = sorted(matrix.index[scg].tolist())

multicopy_ids = sorted(
    matrix.index[multicopy_core].tolist()
)

flags = classification[
    "is_single_copy_core"
].astype(str).str.lower()

assert flags.isin(["true", "false"]).all()

previous_scg = set(
    classification.loc[
        flags == "true",
        "gene_cluster_id"
    ]
)

assert set(scg_ids) == previous_scg

print("Strict core:", core.sum())
print("Single-copy core:", scg.sum())
print("Multicopy core:", multicopy_core.sum())
print("Previous classification: PASS")

print("\n========== PAN DATABASE EXTRACTION ==========")

with sqlite3.connect(
    pan_db.resolve().as_uri() + "?mode=ro",
    uri=True
) as con:

    assert con.execute(
        "PRAGMA integrity_check"
    ).fetchone()[0] == "ok"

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

scg_members = members[
    members["gene_cluster_id"].isin(scg_ids)
].copy()

assert len(scg_members) == 3648

assert not scg_members.duplicated([
    "gene_cluster_id", "genome_name"
]).any()

assert not scg_members.duplicated([
    "genome_name", "gene_caller_id"
]).any()

assert scg_members.groupby(
    "gene_cluster_id"
).size().eq(48).all()

assert scg_members.groupby(
    "genome_name"
).size().eq(76).all()

print("SCG membership rows:", len(scg_members))
print("Genomes per SCG: 48")
print("SCGs per genome: 76")
print("PAN membership validation: PASS")

print("\n========== PROTEIN VALIDATION ==========")

with sqlite3.connect(
    storage_db.resolve().as_uri() + "?mode=ro",
    uri=True
) as con:

    assert con.execute(
        "PRAGMA integrity_check"
    ).fetchone()[0] == "ok"

    proteins = pd.read_sql_query(
        """
        SELECT genome_name,
               gene_caller_id,
               LENGTH(aa_sequence) AS protein_length,
               partial
        FROM gene_info
        """,
        con
    )

assert len(proteins) == 106541

scg_members = scg_members.merge(
    proteins,
    on=["genome_name", "gene_caller_id"],
    how="left",
    validate="one_to_one",
    indicator=True
)

assert scg_members["_merge"].eq("both").all()

scg_members = scg_members.drop(
    columns="_merge"
)

assert scg_members["protein_length"].notna().all()
assert scg_members["protein_length"].gt(0).all()

assert scg_members["partial"].isin([0, 1]).all()

print("Protein membership: PASS")
print("Partial genes:", scg_members["partial"].sum())

print("\n========== SCG STATISTICS ==========")

summary = scg_members.groupby(
    "gene_cluster_id"
).agg(
    genomes=("genome_name", "nunique"),
    gene_copies=("gene_caller_id", "size"),
    mean_protein_length=("protein_length", "mean"),
    sd_protein_length=("protein_length", "std"),
    min_protein_length=("protein_length", "min"),
    max_protein_length=("protein_length", "max"),
    partial_genes=("partial", "sum")
).reset_index()

assert len(summary) == 76
assert summary["gene_copies"].sum() == 3648

print(summary.round(2).to_string(index=False))

print("\n========== EXPORT ==========")

(outdir / "PAN_single_copy_core_IDs.txt").write_text(
    "\n".join(scg_ids) + "\n"
)

(outdir / "PAN_multicopy_core_IDs.txt").write_text(
    "\n".join(multicopy_ids) + "\n"
)

scg_members.sort_values([
    "gene_cluster_id", "genome_name"
]).to_csv(
    outdir / "PAN_single_copy_core_members.tsv",
    sep="\t",
    index=False
)

summary.to_csv(
    outdir / "PAN_single_copy_core_summary.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

print("\n========== FINAL VALIDATION ==========")

print("Single-copy core clusters: 76")
print("Multicopy core clusters: 194")
print("SCG proteins: 3648")
print("Genome coverage: 48/48")
print("Database integrity: PASS")
print("Classification consistency: PASS")
print("Exported files: 4")

print("\nPASS : SINGLE COPY CORE EXTRACTION")
