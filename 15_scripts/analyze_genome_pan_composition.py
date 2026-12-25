from pathlib import Path
import pandas as pd
import numpy as np

root = Path("07_pangenome")
outdir = root / "statistics/composition"

print("========== LOADING DATA ==========")

qc = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

mapping = pd.read_csv(
    root / "metadata/pan_genome_ID_mapping.tsv",
    sep="\t"
)

qc = qc.merge(
    mapping[["genome_id", "name"]],
    on="genome_id",
    validate="one_to_one"
)

copies = pd.read_csv(
    outdir / "PAN_cluster_genome_copy_numbers.tsv",
    sep="\t"
)

classification = pd.read_csv(
    outdir / "PAN_cluster_classification.tsv",
    sep="\t"
)

categories = [
    "Core_strict",
    "Soft_core_exclusive",
    "Shell",
    "Cloud_exclusive",
    "Genome_specific"
]

print("\n========== INPUT VALIDATION ==========")

assert len(qc) == 48
assert qc["name"].is_unique

assert len(classification) == 9312
assert classification["gene_cluster_id"].is_unique

assert len(copies) == 101764
assert copies["copy_number"].sum() == 106539
assert (copies["copy_number"] > 0).all()

assert not copies.duplicated([
    "gene_cluster_id",
    "genome_name"
]).any()

assert set(copies["genome_name"]) == set(qc["name"])

assert set(copies["gene_cluster_id"]) == set(
    classification["gene_cluster_id"]
)

assert set(classification["pan_category"]) == set(
    categories
)

print("Genome metadata: PASS")
print("Cluster classification: PASS")
print("Copy number data: PASS")

data = copies.merge(
    classification[[
        "gene_cluster_id",
        "pan_category"
    ]],
    on="gene_cluster_id",
    validate="many_to_one"
)

assert len(data) == 101764

print("\n========== PER-GENOME COMPOSITION ==========")

records = []
long_records = []

for genome in qc.itertuples(index=False):

    sub = data[
        data["genome_name"] == genome.name
    ]

    total_clusters = len(sub)

    total_copies = int(
        sub["copy_number"].sum()
    )

    record = {
        "genome_id": genome.genome_id,
        "genome_name": genome.name,
        "clade": genome.clade,
        "genome_type": genome.genome_type,
        "completeness": genome.completeness,
        "redundancy": genome.redundancy,
        "total_clusters": total_clusters,
        "total_gene_copies": total_copies,
        "multicopy_clusters": int(
            (sub["copy_number"] > 1).sum()
        ),
        "extra_gene_copies": (
            total_copies - total_clusters
        )
    }

    cluster_sum = 0
    copy_sum = 0

    for category in categories:

        part = sub[
            sub["pan_category"] == category
        ]

        n_clusters = len(part)

        n_copies = int(
            part["copy_number"].sum()
        )

        cluster_pct = (
            100 * n_clusters / total_clusters
        )

        copy_pct = (
            100 * n_copies / total_copies
        )

        record[f"{category}_clusters"] = n_clusters

        record[f"{category}_copies"] = n_copies

        record[f"{category}_cluster_pct"] = (
            cluster_pct
        )

        record[f"{category}_copy_pct"] = copy_pct

        long_records.append({
            "genome_id": genome.genome_id,
            "genome_name": genome.name,
            "clade": genome.clade,
            "genome_type": genome.genome_type,
            "completeness": genome.completeness,
            "pan_category": category,
            "gene_clusters": n_clusters,
            "gene_copies": n_copies,
            "cluster_percent": cluster_pct,
            "gene_copy_percent": copy_pct
        })

        cluster_sum += n_clusters
        copy_sum += n_copies

    assert cluster_sum == total_clusters
    assert copy_sum == total_copies

    assert record["Core_strict_clusters"] == 270

    assert np.isclose(
        sum(
            record[f"{c}_cluster_pct"]
            for c in categories
        ),
        100
    )

    assert np.isclose(
        sum(
            record[f"{c}_copy_pct"]
            for c in categories
        ),
        100
    )

    records.append(record)

results = pd.DataFrame(records)

long_df = pd.DataFrame(long_records)

assert len(results) == 48
assert len(long_df) == 240

assert results["total_clusters"].sum() == 101764

assert results["total_gene_copies"].sum() == 106539

assert results["extra_gene_copies"].sum() == 4775

assert results["Genome_specific_clusters"].sum() == 4110

assert results["Genome_specific_copies"].sum() == 4257

print(results[[
    "genome_id",
    "clade",
    "completeness",
    "total_clusters",
    "total_gene_copies",
    "Core_strict_clusters",
    "Soft_core_exclusive_clusters",
    "Shell_clusters",
    "Cloud_exclusive_clusters",
    "Genome_specific_clusters"
]].round(2).to_string(index=False))

print("\n========== CATEGORY AUDIT ==========")

expected = {
    "Core_strict": (12960, 13824),
    "Soft_core_exclusive": (27827, 28952),
    "Shell": (49428, 51658),
    "Cloud_exclusive": (7439, 7848),
    "Genome_specific": (4110, 4257)
}

for category in categories:

    sub = long_df[
        long_df["pan_category"] == category
    ]

    occupied = int(sub["gene_clusters"].sum())
    proteins = int(sub["gene_copies"].sum())

    assert (occupied, proteins) == expected[category]

    print(
        f"PASS | {category} | "
        f"occupied_pairs={occupied} | "
        f"gene_copies={proteins}"
    )

print("\n========== DESCRIPTIVE STATISTICS ==========")

metrics = [
    "total_clusters",
    "total_gene_copies",
    "multicopy_clusters",
    "extra_gene_copies"
]

for category in categories:

    metrics.extend([
        f"{category}_clusters",
        f"{category}_copies",
        f"{category}_cluster_pct",
        f"{category}_copy_pct"
    ])

descriptive = results[metrics].describe().T

print(descriptive.round(3).to_string())

print("\n========== EXPORT ==========")

results.to_csv(
    outdir / "PAN_genome_composition.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

long_df.to_csv(
    outdir / "PAN_genome_composition_long.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

descriptive.to_csv(
    outdir / "PAN_genome_composition_descriptive.tsv",
    sep="\t",
    index_label="metric",
    float_format="%.6f"
)

print("\n========== FINAL VALIDATION ==========")

print("Genomes analyzed: 48/48")
print("Categories per genome: 5/5")
print("Genome-category combinations: 240")
print("Occupied cluster-genome pairs: 101764")
print("Total gene copies: 106539")
print("Extra gene copies: 4775")
print("Category totals: PASS")
print("Percentage consistency: PASS")
print("Exported TSV files: 3")

print("\nPASS : PER-GENOME PAN COMPOSITION")
