from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr

root = Path("07_pangenome")
outdir = root / "sensitivity/core_genome"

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
    root / "statistics/composition"
    / "PAN_cluster_genome_copy_numbers.tsv",
    sep="\t"
)

matrix = copies.pivot(
    index="gene_cluster_id",
    columns="genome_name",
    values="copy_number"
).fillna(0).astype(int)

assert matrix.shape == (9312, 48)
assert matrix.to_numpy().sum() == 106539
assert set(matrix.columns) == set(qc["name"])
assert len(qc) == 48

presence = matrix > 0

prevalence = presence.sum(axis=1)

global_core = prevalence == 48

assert global_core.sum() == 270

print("Input validation: PASS")

print("\n========== LEAVE-ONE-OUT ANALYSIS ==========")

records = []
rescued_clusters = []

for row in qc.itertuples(index=False):

    genome = row.name

    submatrix = matrix.drop(columns=genome)

    assert submatrix.shape == (9312, 47)

    subprevalence = (
        submatrix > 0
    ).sum(axis=1)

    new_core = subprevalence == 47

    rescued = new_core & ~global_core

    expected_rescued = (
        (prevalence == 47)
        & ~presence[genome]
    )

    assert rescued.equals(expected_rescued)

    core_size = int(new_core.sum())

    gain = core_size - 270

    assert gain == rescued.sum()
    assert gain >= 0

    records.append({
        "genome_id": row.genome_id,
        "genome_name": genome,
        "clade": row.clade,
        "genome_type": row.genome_type,
        "completeness": row.completeness,
        "redundancy": row.redundancy,
        "genomes_remaining": 47,
        "core_after_exclusion": core_size,
        "core_gain": gain,
        "core_gain_percent": 100 * gain / 270
    })

    for cluster in matrix.index[rescued]:

        rescued_clusters.append({
            "excluded_genome": genome,
            "gene_cluster_id": cluster
        })

results = pd.DataFrame(records)

results = results.sort_values(
    ["core_gain", "completeness"],
    ascending=[False, True]
)

rescued_df = pd.DataFrame(rescued_clusters)

assert len(results) == 48

assert results["genome_name"].is_unique

assert results["core_gain"].sum() == 319

assert len(rescued_df) == 319

assert rescued_df["gene_cluster_id"].is_unique

print(results.round(3).to_string(index=False))

print("\n========== DESCRIPTIVE ASSOCIATION ==========")

mag_results = results[
    results["genome_type"].str.lower() == "mag"
]

correlation_records = []

for label, data in [
    ("All_genomes", results),
    ("MAGs_only", mag_results)
]:

    rho, p = spearmanr(
        data["completeness"],
        data["core_gain"]
    )

    correlation_records.append({
        "dataset": label,
        "genomes": len(data),
        "spearman_rho": rho,
        "nominal_p_value": p
    })

    print(
        f"{label} | "
        f"n={len(data)} | "
        f"rho={rho:.6f} | "
        f"nominal p={p:.6g}"
    )

print("\n========== EXPORT ==========")

results.to_csv(
    outdir / "PAN_core_leave_one_out.tsv",
    sep="\t",
    index=False
)

rescued_df.to_csv(
    outdir / "PAN_core_leave_one_out_clusters.tsv",
    sep="\t",
    index=False
)

pd.DataFrame(correlation_records).to_csv(
    outdir / "PAN_core_leave_one_out_correlations.tsv",
    sep="\t",
    index=False
)

print("\n========== FINAL SUMMARY ==========")
print("Genomes tested: 48/48")
print("Global strict core: 270")
print("Clusters present in 47 genomes: 319")
print("Total recovered clusters: 319")
print("Independent prevalence validation: PASS")
print("Exported TSV files: 3")

print("\nPASS : CORE LEAVE-ONE-OUT")
