from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path("07_pangenome")
COMP = ROOT / "statistics/composition"
SENS = ROOT / "sensitivity/core_genome"
OUT = ROOT / "statistics/clade_specific"

OUT.mkdir(parents=True, exist_ok=True)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

print("========== LOADING INPUTS ==========")

copies = pd.read_csv(
    COMP / "PAN_cluster_genome_copy_numbers.tsv",
    sep="\t"
)

classification = pd.read_csv(
    COMP / "PAN_cluster_classification.tsv",
    sep="\t"
)

previous = pd.read_csv(
    SENS / "PAN_interclade_cluster_matrix.tsv",
    sep="\t"
).set_index("gene_cluster_id")

previous_summary = pd.read_csv(
    SENS / "PAN_interclade_summary.tsv",
    sep="\t"
).set_index("clade")

mapping = pd.read_csv(
    ROOT / "metadata/pan_genome_ID_mapping.tsv",
    sep="\t"
)

qc = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

assert len(copies) == 101764
assert copies["copy_number"].sum() == 106539
assert copies["copy_number"].ge(1).all()
assert len(classification) == 9312
assert len(previous) == 9312

assert not copies.duplicated([
    "gene_cluster_id", "genome_name"
]).any()

print("Input files: PASS")

print("\n========== GENOME METADATA ==========")

metadata = mapping.merge(
    qc[[
        "genome_id",
        "clade",
        "genome_type",
        "completeness",
        "redundancy",
        "pass_filtered",
        "pass_strict"
    ]],
    on="genome_id",
    validate="one_to_one"
).rename(columns={"name": "genome_name"})

metadata["clade"] = (
    metadata["clade"]
    .fillna("unassigned")
    .astype(str)
    .str.lower()
)

metadata["genome_type"] = (
    metadata["genome_type"]
    .astype(str)
    .str.lower()
)

assert len(metadata) == 48
assert metadata["genome_name"].is_unique

assigned = metadata[
    metadata["clade"].isin(CLADES)
]

unassigned = metadata[
    ~metadata["clade"].isin(CLADES)
]

assert len(assigned) == 44
assert len(unassigned) == 4
assert metadata["genome_type"].eq("mag").sum() == 41
assert metadata["genome_type"].eq("isolate").sum() == 7

assert unassigned["genome_type"].eq("isolate").all()

print(
    metadata.groupby([
        "clade", "genome_type"
    ]).size().to_string()
)

print("Metadata validation: PASS")

print("\n========== PRESENCE MATRIX ==========")

matrix = copies.pivot(
    index="gene_cluster_id",
    columns="genome_name",
    values="copy_number"
).fillna(0).astype(int)

assert matrix.shape == (9312, 48)

assert set(matrix.columns) == set(
    metadata["genome_name"]
)

assert set(matrix.index) == set(
    classification["gene_cluster_id"]
)

presence = matrix.gt(0)

assert presence.to_numpy().sum() == 101764

print("Matrix shape:", matrix.shape)
print("Presence matrix: PASS")

print("\n========== CLADE PREVALENCE ==========")

counts = pd.DataFrame(index=matrix.index)
prevalence = pd.DataFrame(index=matrix.index)

for clade in CLADES:

    names = assigned.loc[
        assigned["clade"] == clade,
        "genome_name"
    ].tolist()

    counts[clade] = presence[names].sum(axis=1)

    prevalence[clade] = (
        counts[clade] / len(names)
    )

    print(
        f"Clade {clade}: "
        f"{len(names)} genomes"
    )

clades_present = counts.gt(0).sum(axis=1)

assert clades_present.value_counts().sort_index().to_dict() == {
    0: 3161,
    1: 3514,
    2: 627,
    3: 295,
    4: 234,
    5: 208,
    6: 1273
}

assert previous.index.is_unique
assert set(previous.index) == set(matrix.index)

assert clades_present.eq(
    previous["clades_present"].reindex(matrix.index)
).all()

print("Interclade distribution: PASS")

print("\n========== INDEPENDENT CLADE AUDIT ==========")

records = []

for clade in CLADES:

    n = int(
        assigned["clade"].eq(clade).sum()
    )

    present = counts[clade].gt(0)

    strict_core = counts[clade].eq(n)

    specific = (
        present & clades_present.eq(1)
    )

    specific_core = (
        specific & strict_core
    )

    record = {
        "clade": clade,
        "genomes": n,
        "pangenome_clusters": int(present.sum()),
        "core_strict": int(strict_core.sum()),
        "clade_specific_clusters": int(specific.sum()),
        "clade_specific_core": int(specific_core.sum())
    }

    records.append(record)

summary = pd.DataFrame(records).set_index("clade")

pd.testing.assert_frame_equal(
    summary.sort_index(),
    previous_summary[summary.columns].sort_index(),
    check_dtype=False
)

print(summary.to_string())

print("Previous clade results: PASS")

print("\n========== UNASSIGNED ISOLATES ==========")

unassigned_names = unassigned["genome_name"].tolist()

unassigned_counts = presence[
    unassigned_names
].sum(axis=1)

assert (
    clades_present.eq(0) &
    unassigned_counts.gt(0)
).sum() == 3161

print("Unassigned isolates:", len(unassigned_names))
print("Exclusive clusters: 3161")

print("\n========== EXPORT ==========")

audit = pd.DataFrame(index=matrix.index)

for clade in CLADES:
    audit[f"count_{clade}"] = counts[clade]
    audit[f"prevalence_{clade}"] = prevalence[clade]

audit["clades_present"] = clades_present
audit["unassigned_isolates_present"] = unassigned_counts

audit["assigned_genomes_present"] = counts.sum(axis=1)

audit["global_genomes_present"] = presence.sum(axis=1)

assert (
    audit["assigned_genomes_present"] +
    audit["unassigned_isolates_present"]
).eq(audit["global_genomes_present"]).all()

audit.to_csv(
    OUT / "PAN_clade_prevalence_audited.tsv",
    sep="\t",
    float_format="%.8f"
)

summary.to_csv(
    OUT / "PAN_clade_specific_baseline.tsv",
    sep="\t"
)

metadata.to_csv(
    OUT / "PAN_clade_specific_metadata.tsv",
    sep="\t",
    index=False
)

print("Prevalence matrix:", audit.shape)
print("Clade summary:", summary.shape)
print("Genome metadata:", metadata.shape)

print("\n========== FINAL VALIDATION ==========")

print("Genomes: 48")
print("Assigned genomes: 44")
print("MAGs: 41")
print("Isolates: 7")
print("Assigned clades: 6")
print("Global clusters: 9312")
print("Clade-specific clusters: 3514")
print("Interclade core: 1273")
print("Exported TSV files: 3")

print("\nPASS : WP3.07A CLADE INPUT VALIDATION")
