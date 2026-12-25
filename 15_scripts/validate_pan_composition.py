from pathlib import Path
import sqlite3
import pandas as pd
import numpy as np

root = Path("07_pangenome")
stats = root / "statistics"
comp = stats / "composition"
scg = stats / "single_copy_core"
gc = stats / "gene_copies"

pan = root / "global/Polaribacter_48/Polaribacter_48-PAN.db"

print("========== DATABASE VALIDATION ==========")

with sqlite3.connect(
    pan.resolve().as_uri() + "?mode=ro",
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
assert members["genome_name"].nunique() == 48
assert members["gene_cluster_id"].nunique() == 9312

assert not members.duplicated([
    "genome_name",
    "gene_caller_id"
]).any()

print("Database integrity: PASS")
print("Gene membership: PASS")

print("\n========== INDEPENDENT COPY MATRIX ==========")

matrix = pd.crosstab(
    members["gene_cluster_id"],
    members["genome_name"]
)

assert matrix.shape == (9312, 48)
assert matrix.to_numpy().sum() == 106539

presence = matrix.gt(0)
prevalence = presence.sum(axis=1)
total_copies = matrix.sum(axis=1)
extra = total_copies - prevalence

assert presence.to_numpy().sum() == 101764
assert extra.sum() == 4775

print("Matrix dimensions:", matrix.shape)
print("Occupied pairs: 101764")
print("Extra copies: 4775")
print("Independent matrix: PASS")

print("\n========== CATEGORY VALIDATION ==========")

categories = pd.Series(
    np.select(
        [
            prevalence.eq(48),
            prevalence.between(46, 47),
            prevalence.between(8, 45),
            prevalence.between(2, 7),
            prevalence.eq(1)
        ],
        [
            "Core_strict",
            "Soft_core_exclusive",
            "Shell",
            "Cloud_exclusive",
            "Genome_specific"
        ],
        default="Unclassified"
    ),
    index=matrix.index,
    name="pan_category"
)

expected = {
    "Core_strict": 270,
    "Soft_core_exclusive": 598,
    "Shell": 2176,
    "Cloud_exclusive": 2158,
    "Genome_specific": 4110
}

assert categories.value_counts().to_dict() == expected

classification = pd.read_csv(
    comp / "PAN_cluster_classification.tsv",
    sep="\t"
).set_index("gene_cluster_id")

assert classification.index.is_unique
assert set(classification.index) == set(matrix.index)

assert categories.eq(
    classification["pan_category"].reindex(matrix.index)
).all()

for category, count in expected.items():
    print(f"{category}: {count} | PASS")

print("\n========== COMPOSITION SUMMARY ==========")

independent = pd.DataFrame({
    "pan_category": categories,
    "gene_copies": total_copies,
    "occupied_pairs": prevalence,
    "extra_copies": extra
})

summary = independent.groupby("pan_category").agg(
    gene_clusters=("gene_copies", "size"),
    gene_copies=("gene_copies", "sum"),
    occupied_pairs=("occupied_pairs", "sum"),
    extra_copies=("extra_copies", "sum")
).sort_index()

exported = pd.read_csv(
    comp / "PAN_composition_summary.tsv",
    sep="\t"
).set_index("pan_category").sort_index()

pd.testing.assert_frame_equal(
    summary,
    exported[summary.columns],
    check_dtype=False
)

print(summary.to_string())
print("Composition summary: PASS")

print("\n========== PREVALENCE VALIDATION ==========")

observed_distribution = prevalence.value_counts().sort_index()

exported_distribution = pd.read_csv(
    comp / "PAN_prevalence_distribution.tsv",
    sep="\t"
).set_index("genomes_present")

assert set(exported_distribution.index) == set(
    observed_distribution.index
)

assert observed_distribution.eq(
    exported_distribution["gene_clusters"]
    .reindex(observed_distribution.index)
).all()

print("Prevalence distribution: PASS")

print("\n========== SINGLE-COPY CORE ==========")

scg_ids = set(
    matrix.index[matrix.eq(1).all(axis=1)]
)

multicopy_core = set(
    matrix.index[
        prevalence.eq(48) & matrix.gt(1).any(axis=1)
    ]
)

assert len(scg_ids) == 76
assert len(multicopy_core) == 194
assert scg_ids.isdisjoint(multicopy_core)

exported_scgs = set(
    (scg / "PAN_single_copy_core_IDs.txt")
    .read_text().splitlines()
)

exported_multicopy = set(
    (scg / "PAN_multicopy_core_IDs.txt")
    .read_text().splitlines()
)

assert scg_ids == exported_scgs
assert multicopy_core == exported_multicopy

scg_members = pd.read_csv(
    scg / "PAN_single_copy_core_members.tsv",
    sep="\t"
)

keys = [
    "gene_cluster_id",
    "genome_name",
    "gene_caller_id"
]

expected_members = members.loc[
    members["gene_cluster_id"].isin(scg_ids),
    keys
].sort_values(keys).reset_index(drop=True)

actual_members = scg_members[
    keys
].sort_values(keys).reset_index(drop=True)

pd.testing.assert_frame_equal(
    expected_members,
    actual_members,
    check_dtype=False
)

assert len(actual_members) == 3648

print("Single-copy core: 76 | PASS")
print("Multicopy core: 194 | PASS")
print("SCG membership: 3648 | PASS")

print("\n========== FUNCTIONAL CONSENSUS ==========")

annotations = pd.read_csv(
    scg / "PAN_SCG_functional_annotations.tsv",
    sep="\t"
)

consensus = pd.read_csv(
    scg / "PAN_SCG_functional_consensus.tsv",
    sep="\t"
)

assert len(annotations) == 8343
assert len(consensus) == 228

assert set(consensus["gene_cluster_id"]) == scg_ids

assert not consensus.duplicated([
    "gene_cluster_id",
    "source"
]).any()

assert consensus.groupby(
    "source"
).size().eq(76).all()

counts = annotations.groupby([
    "gene_cluster_id",
    "source"
]).size()

reported = consensus.set_index([
    "gene_cluster_id",
    "source"
])["annotated_proteins"]

assert counts.reindex(
    reported.index,
    fill_value=0
).eq(reported).all()

print("Functional annotation counts: PASS")

print("\n========== MULTICOPY VALIDATION ==========")

multi = matrix.gt(1).any(axis=1)

assert multi.sum() == 1779

exported_multi = pd.read_csv(
    gc / "PAN_multicopy_clusters.tsv",
    sep="\t"
).set_index("gene_cluster_id")

assert exported_multi.index.is_unique
assert set(exported_multi.index) == set(
    matrix.index[multi]
)

assert exported_multi["extra_copies"].eq(
    extra.reindex(exported_multi.index)
).all()

assert exported_multi["max_copies_per_genome"].eq(
    matrix.max(axis=1).reindex(exported_multi.index)
).all()

assert exported_multi["multicopy_genomes"].eq(
    matrix.gt(1).sum(axis=1).reindex(exported_multi.index)
).all()

print("Multicopy clusters: 1779 | PASS")

print("\n========== PER-GENOME VALIDATION ==========")

genomes = pd.read_csv(
    gc / "PAN_copy_number_by_genome.tsv",
    sep="\t"
).set_index("genome_name")

assert genomes.index.is_unique
assert set(genomes.index) == set(matrix.columns)

assert genomes["gene_clusters"].eq(
    presence.sum(axis=0).reindex(genomes.index)
).all()

assert genomes["gene_copies"].eq(
    matrix.sum(axis=0).reindex(genomes.index)
).all()

assert genomes["extra_copies"].eq(
    (matrix.sum(axis=0) - presence.sum(axis=0))
    .reindex(genomes.index)
).all()

assert genomes["multicopy_clusters"].eq(
    matrix.gt(1).sum(axis=0).reindex(genomes.index)
).all()

print("Per-genome copy statistics: 48/48 | PASS")

print("\n========== FINAL SUMMARY ==========")

print("Genomes: 48")
print("Gene clusters: 9312")
print("Gene copies: 106539")
print("Core strict: 270")
print("Soft-core exclusive: 598")
print("Soft-core inclusive: 868")
print("Shell: 2176")
print("Cloud exclusive: 2158")
print("Genome-specific: 4110")
print("Single-copy core: 76")
print("Multicopy core: 194")
print("Multicopy clusters: 1779")
print("Extra copies: 4775")

print("\nPASS : WP3.06 COMPOSITION VALIDATION")
