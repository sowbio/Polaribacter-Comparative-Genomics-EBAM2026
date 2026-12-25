from pathlib import Path
import pandas as pd
import numpy as np

outdir = Path("07_pangenome/statistics/composition")

print("========== LOADING DATA ==========")

data = pd.read_csv(
    outdir / "PAN_genome_composition.tsv",
    sep="\t"
)

qc = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

data = data.merge(
    qc[[
        "genome_id",
        "pass_filtered",
        "pass_strict"
    ]],
    on="genome_id",
    validate="one_to_one"
)

clades = [
    "1-a", "1-b",
    "2-a", "2-b",
    "3-a", "3-b"
]

categories = [
    "Core_strict",
    "Soft_core_exclusive",
    "Shell",
    "Cloud_exclusive",
    "Genome_specific"
]

assert len(data) == 48
assert data["genome_id"].is_unique

assert data["total_clusters"].sum() == 101764
assert data["total_gene_copies"].sum() == 106539
assert data["extra_gene_copies"].sum() == 4775

for col in ["pass_filtered", "pass_strict"]:

    values = data[col].astype(str).str.lower()

    assert values.isin(["true", "false"]).all()

    data[col] = values == "true"

data["genome_type"] = (
    data["genome_type"].str.lower()
)

assert set(data["genome_type"]) == {
    "mag", "isolate"
}

data["clade"] = data["clade"].fillna(
    "unassigned"
)

assigned = data["clade"].isin(clades)

mag = data["genome_type"] == "mag"

assert assigned.sum() == 44
assert mag.sum() == 41
assert (mag & assigned).sum() == 41

assert data["pass_filtered"].sum() == 43
assert data["pass_strict"].sum() == 27

print("Input validation: PASS")

datasets = {
    "Assigned_44": data[assigned],
    "MAG_only_41": data[mag],
    "MAG_filtered_36": data[
        mag & data["pass_filtered"]
    ],
    "MAG_strict_20": data[
        mag & data["pass_strict"]
    ],
    "Isolates_7": data[~mag]
}

expected_sizes = {
    "Assigned_44": 44,
    "MAG_only_41": 41,
    "MAG_filtered_36": 36,
    "MAG_strict_20": 20,
    "Isolates_7": 7
}

metrics = [
    "completeness",
    "redundancy",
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

records = []
composition_records = []
membership_records = []

print("\n========== DATASET VALIDATION ==========")

for label, subset in datasets.items():

    assert len(subset) == expected_sizes[label]

    print(
        f"{label} | genomes={len(subset)}"
    )

    for genome in subset.itertuples(index=False):

        membership_records.append({
            "dataset": label,
            "genome_id": genome.genome_id,
            "clade": genome.clade,
            "genome_type": genome.genome_type,
            "completeness": genome.completeness
        })

    for clade, group in subset.groupby("clade"):

        n = len(group)

        for metric in metrics:

            values = group[metric]

            records.append({
                "dataset": label,
                "clade": clade,
                "genomes": n,
                "metric": metric,
                "mean": values.mean(),
                "sd": values.std(ddof=1),
                "median": values.median(),
                "q25": values.quantile(0.25),
                "q75": values.quantile(0.75),
                "min": values.min(),
                "max": values.max()
            })

        record = {
            "dataset": label,
            "clade": clade,
            "genomes": n,
            "mean_completeness": (
                group["completeness"].mean()
            ),
            "mean_total_clusters": (
                group["total_clusters"].mean()
            ),
            "mean_total_gene_copies": (
                group["total_gene_copies"].mean()
            )
        }

        for category in categories:

            record[f"{category}_mean_clusters"] = (
                group[f"{category}_clusters"].mean()
            )

            record[f"{category}_mean_copies"] = (
                group[f"{category}_copies"].mean()
            )

            record[f"{category}_mean_cluster_pct"] = (
                group[f"{category}_cluster_pct"].mean()
            )

            record[f"{category}_mean_copy_pct"] = (
                group[f"{category}_copy_pct"].mean()
            )

        assert np.isclose(
            sum(
                record[f"{c}_mean_cluster_pct"]
                for c in categories
            ),
            100
        )

        assert np.isclose(
            sum(
                record[f"{c}_mean_copy_pct"]
                for c in categories
            ),
            100
        )

        assert record[
            "Core_strict_mean_clusters"
        ] == 270

        composition_records.append(record)

summary = pd.DataFrame(records)

composition = pd.DataFrame(composition_records)

membership = pd.DataFrame(membership_records)

assert len(membership) == 148
assert len(composition) == 26
assert len(summary) == 676

assert not membership.duplicated([
    "dataset",
    "genome_id"
]).any()

print("\n========== CLADE COMPOSITION ==========")

display_cols = [
    "dataset",
    "clade",
    "genomes",
    "mean_completeness",
    "mean_total_clusters"
] + [
    f"{c}_mean_cluster_pct"
    for c in categories
]

print(
    composition[display_cols]
    .round(2)
    .to_string(index=False)
)

print("\n========== QUALITY SENSITIVITY ==========")

sensitivity = composition[
    composition["dataset"].isin([
        "MAG_only_41",
        "MAG_filtered_36",
        "MAG_strict_20"
    ])
].copy()

for category in categories:

    metric = f"{category}_mean_cluster_pct"

    table = sensitivity.pivot(
        index="clade",
        columns="dataset",
        values=metric
    ).reindex(clades)

    print(f"\n{category}")
    print(table.round(3).to_string())

print("\n========== EXPORT ==========")

summary.to_csv(
    outdir / "PAN_clade_composition_statistics.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

composition.to_csv(
    outdir / "PAN_clade_composition_summary.tsv",
    sep="\t",
    index=False,
    float_format="%.6f"
)

membership.to_csv(
    outdir / "PAN_clade_composition_membership.tsv",
    sep="\t",
    index=False
)

print("\n========== FINAL VALIDATION ==========")

print("Datasets analyzed: 5/5")
print("Dataset-genome memberships: 148")
print("Dataset-clade combinations: 26")
print("Descriptive statistics rows: 676")
print("Percentage consistency: PASS")
print("Global core consistency: PASS")
print("Exported TSV files: 3")

print("\nPASS : CLADE PAN COMPOSITION")
