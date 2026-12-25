from pathlib import Path
import pandas as pd

root = Path("07_pangenome")
outdir = root / "sensitivity/core_genome"

outdir.mkdir(parents=True, exist_ok=True)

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

presence = matrix > 0

assert presence.all(axis=1).sum() == 270

clades = [
    "1-a", "1-b",
    "2-a", "2-b",
    "3-a", "3-b"
]

expected_sizes = [9, 5, 11, 4, 9, 6]

assigned = qc[qc["clade"].isin(clades)]

assert len(assigned) == 44

print("Input validation: PASS")

print("\n========== CLADE PANGENOMES ==========")

clade_presence = pd.DataFrame(
    index=matrix.index
)

clade_core = pd.DataFrame(
    index=matrix.index
)

clade_prevalence = pd.DataFrame(
    index=matrix.index
)

records = []

for clade, expected in zip(
    clades, expected_sizes
):

    names = assigned.loc[
        assigned["clade"] == clade,
        "name"
    ].tolist()

    n = len(names)

    assert n == expected

    prevalence = presence[names].sum(axis=1)

    clade_presence[clade] = prevalence > 0

    clade_core[clade] = prevalence == n

    clade_prevalence[clade] = (
        100 * prevalence / n
    )

    records.append({
        "clade": clade,
        "genomes": n,
        "pangenome_clusters": int(
            clade_presence[clade].sum()
        ),
        "core_strict": int(
            clade_core[clade].sum()
        )
    })

    print(
        f"{clade} | "
        f"n={n} | "
        f"pan={clade_presence[clade].sum()} | "
        f"core={clade_core[clade].sum()}"
    )

print("\n========== INTERCLADE CORE ==========")

n_clades = clade_presence.sum(axis=1)

interclade_core = n_clades == 6

strict_44 = presence[
    assigned["name"].tolist()
].all(axis=1)

strict_48 = presence.all(axis=1)

assert strict_44.sum() == 285

assert strict_48.sum() == 270

assert strict_44.equals(
    clade_core.all(axis=1)
)

assert (strict_48 <= strict_44).all()

assert (strict_44 <= interclade_core).all()

n_common = int(interclade_core.sum())

print("Global strict core (48):", strict_48.sum())

print("Assigned strict core (44):", strict_44.sum())

print("Common to all six clade pangenomes:", n_common)

print("Additional clusters vs strict 48:", n_common - 270)

print("Avci reference:", 1275)

print("Difference vs Avci:", n_common - 1275)

print("\n========== CLADE-SPECIFIC CLUSTERS ==========")

for record in records:

    clade = record["clade"]

    specific = (
        clade_presence[clade]
        & (n_clades == 1)
    )

    specific_core = (
        specific & clade_core[clade]
    )

    record["clade_specific_clusters"] = int(
        specific.sum()
    )

    record["clade_specific_core"] = int(
        specific_core.sum()
    )

summary = pd.DataFrame(records)

print(summary.to_string(index=False))

print("\n========== CLADE PREVALENCE DISTRIBUTION ==========")

distribution = (
    n_clades.value_counts()
    .reindex(range(7), fill_value=0)
    .sort_index()
    .rename_axis("clades_present")
    .reset_index(name="gene_clusters")
)

assert distribution["gene_clusters"].sum() == 9312

assert (n_clades > 0).sum() == 6151

print(distribution.to_string(index=False))

print("\n========== EXPORT ==========")

output = clade_presence.astype(int).add_prefix(
    "present_"
)

output = output.join(
    clade_prevalence.add_prefix("prevalence_")
)

output["clades_present"] = n_clades

output["interclade_core"] = interclade_core

output["strict_core_44"] = strict_44

output["strict_core_48"] = strict_48

output.to_csv(
    outdir / "PAN_interclade_cluster_matrix.tsv",
    sep="\t",
    index_label="gene_cluster_id"
)

summary.to_csv(
    outdir / "PAN_interclade_summary.tsv",
    sep="\t",
    index=False
)

distribution.to_csv(
    outdir / "PAN_interclade_distribution.tsv",
    sep="\t",
    index=False
)

output.loc[interclade_core].to_csv(
    outdir / "PAN_interclade_core_clusters.tsv",
    sep="\t",
    index_label="gene_cluster_id"
)

print("\n========== FINAL VALIDATION ==========")

print("Clades analyzed: 6/6")
print("Assigned genomes: 44")
print("Global reference: PASS")
print("Core inclusion consistency: PASS")
print("Exported TSV files: 4")

print("\nPASS : INTERCLADE CORE ANALYSIS")
