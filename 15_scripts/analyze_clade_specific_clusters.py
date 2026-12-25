from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path("07_pangenome")
OUT = ROOT / "statistics/clade_specific"
COMP = ROOT / "statistics/composition"

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

print("========== LOADING INPUTS ==========")

audit = pd.read_csv(
    OUT / "PAN_clade_prevalence_audited.tsv",
    sep="\t"
).set_index("gene_cluster_id")

baseline = pd.read_csv(
    OUT / "PAN_clade_specific_baseline.tsv",
    sep="\t"
).set_index("clade")

metadata = pd.read_csv(
    OUT / "PAN_clade_specific_metadata.tsv",
    sep="\t"
)

classification = pd.read_csv(
    COMP / "PAN_cluster_classification.tsv",
    sep="\t"
).set_index("gene_cluster_id")

assert audit.shape == (9312, 16)
assert len(metadata) == 48
assert len(baseline) == 6

assert audit.index.is_unique
assert classification.index.is_unique
assert set(audit.index) == set(classification.index)

assert audit["clades_present"].eq(1).sum() == 3514

print("Input validation: PASS")

# ============================================================
# CLADE-SPECIFIC CLUSTER CLASSIFICATION
# ============================================================

print("\n========== CLADE-SPECIFIC ANALYSIS ==========")

records = []
details = []
prevalence_records = []

for clade in CLADES:

    n = int(
        metadata["clade"].eq(clade).sum()
    )

    count = audit[f"count_{clade}"]

    assert count.between(0, n).all()

    present = count.gt(0)

    specific = (
        present &
        audit["clades_present"].eq(1)
    )

    strict_core = count.eq(n)

    specific_core = (
        specific & strict_core
    )

    exclusive = (
        specific &
        audit["unassigned_isolates_present"].eq(0)
    )

    exclusive_core = (
        exclusive & strict_core
    )

    threshold_80 = int(np.ceil(0.80 * n))

    specific_80 = (
        specific & count.ge(threshold_80)
    )

    exclusive_80 = (
        exclusive & count.ge(threshold_80)
    )

    shared_unassigned = (
        specific &
        audit["unassigned_isolates_present"].gt(0)
    )

    assert specific.sum() == baseline.loc[
        clade, "clade_specific_clusters"
    ]

    assert specific_core.sum() == baseline.loc[
        clade, "clade_specific_core"
    ]

    assert exclusive.sum() + shared_unassigned.sum() == specific.sum()

    assert exclusive_core.sum() <= specific_core.sum()
    assert specific_core.sum() <= specific_80.sum()
    assert specific_80.sum() <= specific.sum()

    record = {
        "clade": clade,
        "genomes": n,
        "pangenome_clusters": int(present.sum()),
        "core_strict": int(strict_core.sum()),
        "clade_specific": int(specific.sum()),
        "globally_exclusive": int(exclusive.sum()),
        "shared_with_unassigned": int(shared_unassigned.sum()),
        "clade_specific_core": int(specific_core.sum()),
        "globally_exclusive_core": int(exclusive_core.sum()),
        "threshold_80_genomes": threshold_80,
        "clade_specific_80": int(specific_80.sum()),
        "globally_exclusive_80": int(exclusive_80.sum()),
        "specific_pct_of_pangenome":
            100 * specific.sum() / present.sum(),
        "exclusive_pct_of_specific":
            100 * exclusive.sum() / specific.sum(),
        "specific_core_pct_of_specific":
            100 * specific_core.sum() / specific.sum(),
        "specific_core_pct_of_clade_core":
            100 * specific_core.sum() / strict_core.sum()
    }

    records.append(record)

    # Export individual candidate clusters

    ids = audit.index[specific]

    detail = pd.DataFrame(index=ids)

    detail["clade"] = clade
    detail["clade_genomes"] = n

    detail["genomes_present_in_clade"] = count.loc[ids]

    detail["within_clade_prevalence_pct"] = (
        100 * count.loc[ids] / n
    )

    detail["unassigned_isolates_present"] = (
        audit.loc[ids, "unassigned_isolates_present"]
    )

    detail["global_genomes_present"] = (
        audit.loc[ids, "global_genomes_present"]
    )

    detail["global_pan_category"] = (
        classification.loc[ids, "pan_category"]
    )

    detail["total_gene_copies"] = (
        classification.loc[ids, "total_gene_copies"]
    )

    detail["is_clade_specific_core"] = specific_core.loc[ids]

    detail["is_globally_exclusive"] = exclusive.loc[ids]

    detail["is_globally_exclusive_core"] = (
        exclusive_core.loc[ids]
    )

    detail["is_clade_specific_80"] = specific_80.loc[ids]

    detail["is_globally_exclusive_80"] = (
        exclusive_80.loc[ids]
    )

    details.append(detail.reset_index())

    # Distribution of within-clade prevalence

    for k in range(1, n + 1):

        mask = count.eq(k)

        prevalence_records.append({
            "clade": clade,
            "clade_genomes": n,
            "genomes_present": k,
            "prevalence_pct": 100 * k / n,
            "clade_specific_clusters":
                int((specific & mask).sum()),
            "globally_exclusive_clusters":
                int((exclusive & mask).sum())
        })

summary = pd.DataFrame(records)

candidates = pd.concat(
    details,
    ignore_index=True
)

prevalence_distribution = pd.DataFrame(
    prevalence_records
)

# ============================================================
# GLOBAL VALIDATION
# ============================================================

assert len(summary) == 6
assert len(candidates) == 3514

assert candidates["gene_cluster_id"].is_unique

assert summary["clade_specific"].sum() == 3514
assert summary["clade_specific_core"].sum() == 730

assert (
    summary["globally_exclusive"].sum() +
    summary["shared_with_unassigned"].sum()
) == 3514

assert prevalence_distribution[
    "clade_specific_clusters"
].sum() == 3514

assert prevalence_distribution[
    "globally_exclusive_clusters"
].sum() == summary["globally_exclusive"].sum()

assert len(prevalence_distribution) == 44

assert (
    candidates["genomes_present_in_clade"] +
    candidates["unassigned_isolates_present"]
).eq(candidates["global_genomes_present"]).all()

# ============================================================
# RESULTS
# ============================================================

print("\n========== SPECIFICITY SUMMARY ==========")

print(summary[[
    "clade",
    "genomes",
    "clade_specific",
    "globally_exclusive",
    "shared_with_unassigned",
    "clade_specific_core",
    "globally_exclusive_core"
]].to_string(index=False))

print("\n========== HIGH-PREVALENCE CLUSTERS ==========")

print(summary[[
    "clade",
    "genomes",
    "threshold_80_genomes",
    "clade_specific_80",
    "globally_exclusive_80"
]].to_string(index=False))

print("\n========== RELATIVE SPECIFICITY ==========")

print(summary[[
    "clade",
    "specific_pct_of_pangenome",
    "exclusive_pct_of_specific",
    "specific_core_pct_of_specific",
    "specific_core_pct_of_clade_core"
]].round(3).to_string(index=False))

print("\n========== PREVALENCE DISTRIBUTION ==========")

print(
    prevalence_distribution.round(3)
    .to_string(index=False)
)

print("\n========== GLOBAL TOTALS ==========")

for column in [
    "clade_specific",
    "globally_exclusive",
    "shared_with_unassigned",
    "clade_specific_core",
    "globally_exclusive_core",
    "clade_specific_80",
    "globally_exclusive_80"
]:

    print(
        f"{column}: "
        f"{int(summary[column].sum())}"
    )

# ============================================================
# EXPORT
# ============================================================

outputs = {
    "PAN_clade_specificity_summary.tsv":
        summary,

    "PAN_clade_specific_cluster_details.tsv":
        candidates,

    "PAN_clade_specific_prevalence_distribution.tsv":
        prevalence_distribution
}

print("\n========== EXPORT ==========")

for filename, df in outputs.items():

    df.to_csv(
        OUT / filename,
        sep="\t",
        index=False,
        float_format="%.8f"
    )

    print(f"{filename}: {len(df)} rows")

print("\n========== FINAL VALIDATION ==========")

print("Clades: 6/6")
print("Specific clusters: 3514")
print("Specific core clusters: 730")
print("Duplicate candidate clusters: 0")
print("Specificity consistency: PASS")
print("Prevalence consistency: PASS")
print("Exported TSV files: 3")

print("\nPASS : WP3.07B CLADE SPECIFICITY ANALYSIS")
