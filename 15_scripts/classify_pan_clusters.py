from pathlib import Path
import pandas as pd
import numpy as np

outdir = Path(
    "07_pangenome/statistics/composition"
)

df = pd.read_csv(
    outdir / "PAN_cluster_statistics.tsv",
    sep="\t"
)

print("========== INPUT VALIDATION ==========")

assert len(df) == 9312
assert df["gene_cluster_id"].is_unique
assert df["genomes_present"].between(1, 48).all()
assert df["total_gene_copies"].sum() == 106539
assert df["genomes_present"].sum() == 101764
assert df["extra_gene_copies"].sum() == 4775

print("Input clusters:", len(df))
print("Input validation: PASS")

print("\n========== CLUSTER CLASSIFICATION ==========")

n = df["genomes_present"]

categories = [
    "Core_strict",
    "Soft_core_exclusive",
    "Shell",
    "Cloud_exclusive",
    "Genome_specific"
]

conditions = [
    n == 48,
    n.between(46, 47),
    n.between(8, 45),
    n.between(2, 7),
    n == 1
]

assert np.column_stack(
    conditions
).sum(axis=1).tolist() == [1] * len(df)

df["pan_category"] = np.select(
    conditions,
    categories,
    default="Unclassified"
)

assert not (
    df["pan_category"] == "Unclassified"
).any()

print("Mutually exclusive categories: PASS")

print("\n========== COMPLEMENTARY CLASSIFICATION ==========")

df["is_core_strict"] = n == 48

df["is_soft_core_inclusive"] = n >= 46

df["is_accessory"] = n < 48

df["is_single_copy_core"] = (
    (n == 48)
    & (df["total_gene_copies"] == 48)
    & (df["max_copies_per_genome"] == 1)
)

df["is_multicopy_core"] = (
    (n == 48)
    & (df["multicopy_genomes"] > 0)
)

df["is_true_singleton"] = (
    df["total_gene_copies"] == 1
)

df["is_genome_specific_multicopy"] = (
    (n == 1)
    & (df["total_gene_copies"] > 1)
)

df["is_multicopy_cluster"] = (
    df["multicopy_genomes"] > 0
)

assert (
    df["is_single_copy_core"].sum()
    + df["is_multicopy_core"].sum()
    == df["is_core_strict"].sum()
)

assert (
    df["is_true_singleton"].sum()
    + df["is_genome_specific_multicopy"].sum()
    == (n == 1).sum()
)

assert (
    df["is_core_strict"].sum()
    + df["is_accessory"].sum()
    == 9312
)

assert (
    df["is_true_singleton"]
    <= (n == 1)
).all()

print("Complementary categories: PASS")

print("\n========== PANGENOME COMPOSITION ==========")

summary = (
    df.groupby("pan_category")
    .agg(
        gene_clusters=("gene_cluster_id", "size"),
        gene_copies=("total_gene_copies", "sum"),
        occupied_pairs=("genomes_present", "sum"),
        extra_copies=("extra_gene_copies", "sum")
    )
    .reindex(categories, fill_value=0)
    .reset_index()
)

summary["cluster_percent"] = (
    100 * summary["gene_clusters"] / 9312
)

summary["gene_copy_percent"] = (
    100 * summary["gene_copies"] / 106539
)

assert summary["gene_clusters"].sum() == 9312
assert summary["gene_copies"].sum() == 106539
assert summary["occupied_pairs"].sum() == 101764
assert summary["extra_copies"].sum() == 4775

assert np.isclose(
    summary["cluster_percent"].sum(), 100
)

assert np.isclose(
    summary["gene_copy_percent"].sum(), 100
)

print(
    summary.round(3).to_string(index=False)
)

print("\n========== COMPLEMENTARY SUMMARY ==========")

flags = [
    "is_core_strict",
    "is_soft_core_inclusive",
    "is_accessory",
    "is_single_copy_core",
    "is_multicopy_core",
    "is_true_singleton",
    "is_genome_specific_multicopy",
    "is_multicopy_cluster"
]

records = []

for flag in flags:

    subset = df[df[flag]]

    records.append({
        "category": flag,
        "gene_clusters": len(subset),
        "cluster_percent": (
            100 * len(subset) / len(df)
        ),
        "gene_copies": int(
            subset["total_gene_copies"].sum()
        )
    })

complementary = pd.DataFrame(records)

print(
    complementary.round(3).to_string(index=False)
)

print("\n========== PREVALENCE DISTRIBUTION ==========")

distribution = (
    df.groupby("genomes_present")
    .agg(
        gene_clusters=("gene_cluster_id", "size"),
        gene_copies=("total_gene_copies", "sum")
    )
    .reindex(range(1, 49), fill_value=0)
    .reset_index()
)

distribution["prevalence_percent"] = (
    100 * distribution["genomes_present"] / 48
)

distribution["cluster_percent"] = (
    100 * distribution["gene_clusters"] / 9312
)

assert len(distribution) == 48
assert distribution["gene_clusters"].sum() == 9312
assert distribution["gene_copies"].sum() == 106539

print(
    distribution.round(3).to_string(index=False)
)

print("\n========== EXPORT ==========")

outputs = {
    "PAN_cluster_classification.tsv": df,
    "PAN_composition_summary.tsv": summary,
    "PAN_complementary_summary.tsv": complementary,
    "PAN_prevalence_distribution.tsv": distribution
}

for filename, table in outputs.items():

    table.to_csv(
        outdir / filename,
        sep="\t",
        index=False,
        float_format="%.8f"
    )

    print(f"Saved: {filename} | {len(table)} rows")

print("\n========== FINAL SUMMARY ==========")
print("Classified clusters: 9312/9312")
print("Gene copies: 106539")
print("Main categories: 5")
print("Unclassified clusters: 0")
print("Category overlap: 0 (main categories)")
print("Complementary classification: PASS")
print("Prevalence distribution: PASS")
print("Exported TSV files: 4")

print("\nPASS : PAN CLUSTER CLASSIFICATION")
