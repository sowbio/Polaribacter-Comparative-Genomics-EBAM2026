from pathlib import Path
import pandas as pd
import numpy as np
import math

root = Path("07_pangenome")

outdir = root / "sensitivity/core_genome"
outdir.mkdir(parents=True, exist_ok=True)

print("========== LOADING INPUT DATA ==========")

qc = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

mapping = pd.read_csv(
    root / "metadata/pan_genome_ID_mapping.tsv",
    sep="\t"
)

copies = pd.read_csv(
    root / "statistics/composition"
    / "PAN_cluster_genome_copy_numbers.tsv",
    sep="\t"
)

print("\n========== INPUT VALIDATION ==========")

assert len(qc) == 48
assert qc["genome_id"].is_unique

assert len(mapping) == 48
assert mapping["genome_id"].is_unique
assert mapping["name"].is_unique

assert set(qc["genome_id"]) == set(mapping["genome_id"])

qc = qc.merge(
    mapping[["genome_id", "name"]],
    on="genome_id",
    validate="one_to_one"
)

assert len(qc) == 48

assert len(copies) == 101764
assert copies["copy_number"].sum() == 106539

assert copies["gene_cluster_id"].nunique() == 9312

assert not copies.duplicated(
    ["gene_cluster_id", "genome_name"]
).any()

assert (copies["copy_number"] > 0).all()

assert set(copies["genome_name"]) == set(qc["name"])

for col in ["pass_filtered", "pass_strict"]:
    values = qc[col].astype(str).str.lower()

    assert values.isin(["true", "false"]).all()

    qc[col] = values.map({
        "true": True,
        "false": False
    })

assert qc["pass_filtered"].sum() == 43
assert qc["pass_strict"].sum() == 27

assert (
    ~qc["pass_strict"] | qc["pass_filtered"]
).all()

print("Genome mapping: PASS")
print("Copy number data: PASS")
print("Quality filters: PASS")

print("\n========== EXTERNAL GENOME LIST AUDIT ==========")

for filename, selected in [
    (
        "external-genomes.tsv",
        qc
    ),
    (
        "external-genomes_filtered.tsv",
        qc[qc["pass_filtered"]]
    ),
    (
        "external-genomes_strict.tsv",
        qc[qc["pass_strict"]]
    )
]:

    external = pd.read_csv(
        Path("00_metadata") / filename,
        sep="\t"
    )

    assert external["name"].is_unique

    assert set(external["name"]) == set(selected["name"])

    print(f"PASS | {filename} | {len(external)} genomes")

print("\n========== BUILDING COPY NUMBER MATRIX ==========")

matrix = copies.pivot(
    index="gene_cluster_id",
    columns="genome_name",
    values="copy_number"
).fillna(0).astype(int)

assert matrix.shape == (9312, 48)

assert matrix.to_numpy().sum() == 106539

assert (matrix > 0).to_numpy().sum() == 101764

print("Matrix shape:", matrix.shape)
print("Matrix validation: PASS")

print("\n========== DEFINING GENOME SUBSETS ==========")

mag = qc["genome_type"].str.lower() == "mag"

assigned = qc["clade"].isin([
    "1-a", "1-b",
    "2-a", "2-b",
    "3-a", "3-b"
])

subsets = {
    "Global_48": qc,
    "Filtered_43": qc[qc["pass_filtered"]],
    "Strict_27": qc[qc["pass_strict"]],
    "MAG_only_41": qc[mag],
    "MAG_filtered_36": qc[
        mag & qc["pass_filtered"]
    ],
    "MAG_strict_20": qc[
        mag & qc["pass_strict"]
    ],
    "Assigned_clades_44": qc[assigned]
}

expected_sizes = {
    "Global_48": 48,
    "Filtered_43": 43,
    "Strict_27": 27,
    "MAG_only_41": 41,
    "MAG_filtered_36": 36,
    "MAG_strict_20": 20,
    "Assigned_clades_44": 44
}

for label, selected in subsets.items():

    assert len(selected) == expected_sizes[label]

    print(f"{label}: {len(selected)} genomes")

print("\n========== CORE SENSITIVITY ANALYSIS ==========")

records = []
cluster_records = []
genome_records = []

global_core = set(
    matrix.index[(matrix > 0).sum(axis=1) == 48]
)

assert len(global_core) == 270

for label, selected in subsets.items():

    names = selected["name"].tolist()

    n = len(names)

    submatrix = matrix[names]

    prevalence = (submatrix > 0).sum(axis=1)

    total_copies = submatrix.sum(axis=1)

    present = prevalence > 0

    core = prevalence == n

    soft_threshold = math.ceil(0.95 * n)

    soft_core = prevalence >= soft_threshold

    single_copy_core = (
        core & (total_copies == n)
    )

    multicopy_core = (
        core & (total_copies > n)
    )

    specific = prevalence == 1

    true_singletons = total_copies == 1

    accessory = present & ~core

    pan_size = int(present.sum())

    core_size = int(core.sum())

    core_ids = set(matrix.index[core])

    assert global_core.issubset(core_ids)

    assert (
        core.sum() + accessory.sum()
        == pan_size
    )

    assert (
        single_copy_core.sum()
        + multicopy_core.sum()
        == core_size
    )

    assert (true_singletons <= specific).all()

    records.append({
        "dataset": label,
        "genomes": n,
        "mean_completeness": selected[
            "completeness"
        ].mean(),
        "min_completeness": selected[
            "completeness"
        ].min(),
        "mean_redundancy": selected[
            "redundancy"
        ].mean(),
        "pangenome_clusters": pan_size,
        "core_strict": core_size,
        "core_percent": 100 * core_size / pan_size,
        "soft_core_threshold": soft_threshold,
        "soft_core_inclusive": int(soft_core.sum()),
        "single_copy_core": int(single_copy_core.sum()),
        "multicopy_core": int(multicopy_core.sum()),
        "accessory_clusters": int(accessory.sum()),
        "genome_specific": int(specific.sum()),
        "true_singletons": int(true_singletons.sum()),
        "total_gene_copies": int(total_copies.sum()),
        "additional_core_vs_global": core_size - 270
    })

    for cluster in sorted(core_ids):

        cluster_records.append({
            "dataset": label,
            "gene_cluster_id": cluster,
            "single_copy_core": bool(
                single_copy_core.loc[cluster]
            ),
            "global_core": cluster in global_core
        })

    for row in selected.itertuples(index=False):

        genome_records.append({
            "dataset": label,
            "genome_id": row.genome_id,
            "genome_name": row.name,
            "clade": row.clade,
            "genome_type": row.genome_type,
            "completeness": row.completeness,
            "redundancy": row.redundancy
        })

    print(
        f"{label} | "
        f"n={n} | "
        f"pan={pan_size} | "
        f"core={core_size} | "
        f"soft-core={int(soft_core.sum())} | "
        f"SCG={int(single_copy_core.sum())}"
    )

summary = pd.DataFrame(records)

global_row = summary.iloc[0]

assert global_row["pangenome_clusters"] == 9312
assert global_row["core_strict"] == 270
assert global_row["soft_core_inclusive"] == 868
assert global_row["single_copy_core"] == 76
assert global_row["genome_specific"] == 4110
assert global_row["true_singletons"] == 4013
assert global_row["total_gene_copies"] == 106539

print("\n========== GLOBAL REFERENCE AUDIT ==========")
print("Global pangenome reference: PASS")

print("\n========== SUMMARY TABLE ==========")

print(summary.round(3).to_string(index=False))

print("\n========== EXPORT ==========")

summary.to_csv(
    outdir / "PAN_core_sensitivity_summary.tsv",
    sep="\t",
    index=False,
    float_format="%.8f"
)

pd.DataFrame(cluster_records).to_csv(
    outdir / "PAN_core_sensitivity_clusters.tsv",
    sep="\t",
    index=False
)

pd.DataFrame(genome_records).to_csv(
    outdir / "PAN_core_sensitivity_genomes.tsv",
    sep="\t",
    index=False
)

print("\n========== FINAL SUMMARY ==========")
print("Datasets analyzed: 7/7")
print("Genome mapping: PASS")
print("Matrix validation: PASS")
print("Global reference: PASS")
print("Core membership consistency: PASS")
print("Exported TSV files: 3")

print("\nPASS : CORE GENOME SENSITIVITY")
