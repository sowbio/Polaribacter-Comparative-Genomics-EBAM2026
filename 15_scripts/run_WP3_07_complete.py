from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path("07_pangenome")
COMP = ROOT / "statistics/composition"
SENS = ROOT / "sensitivity/core_genome"
OUT = ROOT / "statistics/clade_specific"

FIG = Path("13_figures/WP3_clade_specific")

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

COLORS = {
    "1-a": "#4477AA",
    "1-b": "#66CCEE",
    "2-a": "#228833",
    "2-b": "#CCBB44",
    "3-a": "#EE6677",
    "3-b": "#AA3377"
}

THRESHOLDS = [0.70, 0.80, 0.90, 1.00]
OUTSIDE_THRESHOLDS = [0.00, 0.10, 0.20]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 600
})

exports = []
figures = []

def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70, flush=True)

def read(path):
    assert path.is_file(), path
    df = pd.read_csv(path, sep="\t")
    assert not df.empty, path
    return df

def export(df, filename, index=False):
    path = OUT / filename

    df.to_csv(
        path,
        sep="\t",
        index=index,
        float_format="%.8f"
    )

    assert path.stat().st_size > 0
    exports.append(path)

    print(
        f"EXPORT: {filename} | {len(df)} rows",
        flush=True
    )

def save(fig, name):
    for fmt in ["PDF", "SVG", "PNG"]:
        path = FIG / fmt / f"{name}.{fmt.lower()}"

        fig.savefig(
            path,
            bbox_inches="tight",
            pad_inches=0.15,
            dpi=600
        )

        assert path.stat().st_size > 0

    plt.close(fig)
    figures.append(name)

    print(f"PASS : {name}", flush=True)

# ============================================================
# INPUT VALIDATION
# ============================================================

section("INPUT VALIDATION")

audit = read(
    OUT / "PAN_clade_prevalence_audited.tsv"
).set_index("gene_cluster_id")

baseline = read(
    OUT / "PAN_clade_specific_baseline.tsv"
).set_index("clade")

metadata = read(
    OUT / "PAN_clade_specific_metadata.tsv"
)

classification = read(
    COMP / "PAN_cluster_classification.tsv"
).set_index("gene_cluster_id")

copies = read(
    COMP / "PAN_cluster_genome_copy_numbers.tsv"
)

membership = read(
    SENS / "PAN_core_sensitivity_genomes.tsv"
)

assert audit.shape == (9312, 16)
assert len(metadata) == 48
assert len(copies) == 101764
assert copies["copy_number"].sum() == 106539

assert audit.index.is_unique
assert classification.index.is_unique
assert metadata["genome_name"].is_unique

assert set(audit.index) == set(classification.index)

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

matrix = copies.pivot(
    index="gene_cluster_id",
    columns="genome_name",
    values="copy_number"
).fillna(0).astype(int)

matrix = matrix.reindex(audit.index)

assert matrix.shape == (9312, 48)

assert set(matrix.columns) == set(
    metadata["genome_name"]
)

presence = matrix.gt(0)

assert presence.to_numpy().sum() == 101764

assert presence.sum(axis=1).eq(
    audit["global_genomes_present"]
).all()

sizes = {
    c: int(metadata["clade"].eq(c).sum())
    for c in CLADES
}

counts = pd.DataFrame({
    c: audit[f"count_{c}"]
    for c in CLADES
})

prevalence = pd.DataFrame({
    c: counts[c] / sizes[c]
    for c in CLADES
})

assert counts.gt(0).sum(axis=1).eq(
    audit["clades_present"]
).all()

for c in CLADES:
    names = metadata.loc[
        metadata["clade"].eq(c),
        "genome_name"
    ].tolist()

    assert presence[names].sum(axis=1).eq(
        counts[c]
    ).all()

print("Genomes:", len(metadata))
print("Gene clusters:", len(audit))
print("Input validation: PASS")

# ============================================================
# WP3.07B — SPECIFIC AND EXCLUSIVE CLUSTERS
# ============================================================

section("WP3.07B - CLADE SPECIFICITY")

summary_records = []
specific_details = []
distribution_records = []

for c in CLADES:

    n = sizes[c]
    count = counts[c]

    present = count.gt(0)
    core = count.eq(n)

    specific = (
        present &
        audit["clades_present"].eq(1)
    )

    exclusive = (
        specific &
        audit["unassigned_isolates_present"].eq(0)
    )

    specific_core = specific & core
    exclusive_core = exclusive & core

    specific_80 = specific & count.ge(
        int(np.ceil(0.80 * n))
    )

    exclusive_80 = exclusive & count.ge(
        int(np.ceil(0.80 * n))
    )

    assert specific.sum() == baseline.loc[
        c, "clade_specific_clusters"
    ]

    assert specific_core.sum() == baseline.loc[
        c, "clade_specific_core"
    ]

    summary_records.append({
        "clade": c,
        "genomes": n,
        "pangenome_clusters": int(present.sum()),
        "core_strict": int(core.sum()),
        "clade_specific": int(specific.sum()),
        "globally_exclusive": int(exclusive.sum()),
        "shared_with_unassigned":
            int((specific & ~exclusive).sum()),
        "clade_specific_core": int(specific_core.sum()),
        "globally_exclusive_core": int(exclusive_core.sum()),
        "threshold_80_genomes": int(np.ceil(0.80 * n)),
        "clade_specific_80": int(specific_80.sum()),
        "globally_exclusive_80": int(exclusive_80.sum()),
        "specific_pct_of_pangenome":
            100 * specific.sum() / present.sum(),
        "exclusive_pct_of_specific":
            100 * exclusive.sum() / specific.sum(),
        "specific_core_pct_of_specific":
            100 * specific_core.sum() / specific.sum(),
        "specific_core_pct_of_clade_core":
            100 * specific_core.sum() / core.sum()
    })

    ids = audit.index[specific]

    d = pd.DataFrame(index=ids)

    d["clade"] = c
    d["clade_genomes"] = n
    d["genomes_present_in_clade"] = count.loc[ids]

    d["within_clade_prevalence_pct"] = (
        100 * prevalence.loc[ids, c]
    )

    d["unassigned_isolates_present"] = (
        audit.loc[ids, "unassigned_isolates_present"]
    )

    d["global_genomes_present"] = (
        audit.loc[ids, "global_genomes_present"]
    )

    d["global_pan_category"] = (
        classification.loc[ids, "pan_category"]
    )

    d["total_gene_copies"] = (
        classification.loc[ids, "total_gene_copies"]
    )

    d["is_clade_specific_core"] = specific_core.loc[ids]
    d["is_globally_exclusive"] = exclusive.loc[ids]

    d["is_globally_exclusive_core"] = (
        exclusive_core.loc[ids]
    )

    d["is_clade_specific_80"] = specific_80.loc[ids]
    d["is_globally_exclusive_80"] = exclusive_80.loc[ids]

    specific_details.append(d.reset_index())

    for k in range(1, n + 1):

        distribution_records.append({
            "clade": c,
            "clade_genomes": n,
            "genomes_present": k,
            "prevalence_pct": 100 * k / n,
            "clade_specific_clusters":
                int((specific & count.eq(k)).sum()),
            "globally_exclusive_clusters":
                int((exclusive & count.eq(k)).sum())
        })

summary = pd.DataFrame(summary_records)
details = pd.concat(specific_details, ignore_index=True)
distribution = pd.DataFrame(distribution_records)

assert len(details) == 3514
assert details["gene_cluster_id"].is_unique
assert summary["clade_specific_core"].sum() == 730
assert len(distribution) == 44

export(summary, "PAN_clade_specificity_summary.tsv")

export(
    details,
    "PAN_clade_specific_cluster_details.tsv"
)

export(
    distribution,
    "PAN_clade_specific_prevalence_distribution.tsv"
)

print(summary[[
    "clade",
    "clade_specific",
    "globally_exclusive",
    "clade_specific_core",
    "globally_exclusive_core",
    "clade_specific_80"
]].to_string(index=False))

print("PASS : WP3.07B")

# ============================================================
# WP3.07C — HIGH-PREVALENCE SIGNATURES
# ============================================================

section("WP3.07C - CHARACTERISTIC CLUSTERS")

threshold_records = []
signature_records = []

for c in CLADES:

    others = [x for x in CLADES if x != c]

    within = prevalence[c]

    outside_max = prevalence[others].max(axis=1)

    outside_pooled = (
        counts[others].sum(axis=1) /
        sum(sizes[x] for x in others)
    )

    delta = within - outside_max

    for inside_t in THRESHOLDS:

        for outside_t in OUTSIDE_THRESHOLDS:

            mask = (
                within.ge(inside_t) &
                outside_max.le(outside_t)
            )

            threshold_records.append({
                "clade": c,
                "genomes": sizes[c],
                "minimum_inside_prevalence": inside_t,
                "maximum_outside_prevalence": outside_t,
                "minimum_inside_genomes":
                    int(np.ceil(inside_t * sizes[c])),
                "characteristic_clusters": int(mask.sum())
            })

    # Main operational signature:
    # >=80% inside and <=20% in EACH other clade

    main = (
        within.ge(0.80) &
        outside_max.le(0.20)
    )

    ids = audit.index[main]

    d = pd.DataFrame(index=ids)

    d["clade"] = c
    d["clade_genomes"] = sizes[c]
    d["within_clade_count"] = counts.loc[ids, c]
    d["within_clade_prevalence"] = within.loc[ids]

    d["maximum_other_clade_prevalence"] = (
        outside_max.loc[ids]
    )

    d["pooled_other_clade_prevalence"] = (
        outside_pooled.loc[ids]
    )

    d["prevalence_difference"] = delta.loc[ids]

    d["unassigned_isolates_present"] = (
        audit.loc[ids, "unassigned_isolates_present"]
    )

    d["is_clade_specific"] = outside_max.loc[ids].eq(0)

    d["is_globally_exclusive"] = (
        outside_max.loc[ids].eq(0) &
        audit.loc[ids, "unassigned_isolates_present"].eq(0)
    )

    d["global_pan_category"] = (
        classification.loc[ids, "pan_category"]
    )

    for other in CLADES:
        d[f"prevalence_{other}"] = prevalence.loc[ids, other]

    signature_records.append(d.reset_index())

threshold_summary = pd.DataFrame(threshold_records)

signatures = pd.concat(
    signature_records,
    ignore_index=True
)

assert len(threshold_summary) == 72

assert signatures["within_clade_prevalence"].ge(0.80).all()

assert signatures[
    "maximum_other_clade_prevalence"
].le(0.20).all()

assert not signatures.duplicated([
    "gene_cluster_id", "clade"
]).any()

export(
    threshold_summary,
    "PAN_clade_signature_threshold_sensitivity.tsv"
)

export(
    signatures,
    "PAN_clade_characteristic_clusters.tsv"
)

print(
    signatures.groupby("clade")
    .size().reindex(CLADES, fill_value=0)
    .to_string()
)

print("PASS : WP3.07C")

# ============================================================
# WP3.07D — INTERCLADE SHARING
# ============================================================

section("WP3.07D - INTERCLADE SHARING")

sets = {
    c: set(audit.index[counts[c].gt(0)])
    for c in CLADES
}

core_sets = {
    c: set(audit.index[counts[c].eq(sizes[c])])
    for c in CLADES
}

shared_matrix = pd.DataFrame(
    0, index=CLADES, columns=CLADES
)

jaccard = pd.DataFrame(
    0.0, index=CLADES, columns=CLADES
)

core_shared = shared_matrix.copy()
pair_records = []

for a in CLADES:

    for b in CLADES:

        intersection = len(sets[a] & sets[b])
        union = len(sets[a] | sets[b])

        shared_matrix.loc[a, b] = intersection

        jaccard.loc[a, b] = (
            intersection / union
        )

        core_shared.loc[a, b] = len(
            core_sets[a] & core_sets[b]
        )

for a, b in combinations(CLADES, 2):

    pair_records.append({
        "clade_A": a,
        "clade_B": b,
        "shared_clusters": shared_matrix.loc[a, b],
        "union_clusters": len(sets[a] | sets[b]),
        "jaccard_similarity": jaccard.loc[a, b],
        "jaccard_distance": 1 - jaccard.loc[a, b],
        "shared_strict_core_clusters":
            core_shared.loc[a, b]
    })

patterns = counts.gt(0).astype(int)

pattern_strings = patterns.apply(
    lambda row: "|".join(
        c for c in CLADES if row[c] == 1
    ) or "None_assigned",
    axis=1
)

pattern_details = pd.DataFrame({
    "gene_cluster_id": audit.index,
    "clade_pattern": pattern_strings.to_numpy(),
    "clades_present": audit["clades_present"].to_numpy()
})

pattern_summary = (
    pattern_details
    .groupby(["clade_pattern", "clades_present"])
    .size()
    .rename("gene_clusters")
    .reset_index()
    .sort_values("gene_clusters", ascending=False)
)

assert pattern_summary["gene_clusters"].sum() == 9312

assert np.allclose(jaccard, jaccard.T)
assert np.allclose(np.diag(jaccard), 1)

assert len(set.intersection(*sets.values())) == 1273

for c in CLADES:
    assert shared_matrix.loc[c, c] == baseline.loc[
        c, "pangenome_clusters"
    ]

export(
    shared_matrix,
    "PAN_clade_shared_cluster_matrix.tsv",
    index=True
)

export(
    jaccard,
    "PAN_clade_jaccard_similarity.tsv",
    index=True
)

export(
    1 - jaccard,
    "PAN_clade_jaccard_distance.tsv",
    index=True
)

export(
    core_shared,
    "PAN_clade_shared_core_matrix.tsv",
    index=True
)

export(
    pd.DataFrame(pair_records),
    "PAN_clade_pairwise_sharing.tsv"
)

export(
    pattern_details,
    "PAN_clade_sharing_patterns.tsv"
)

export(
    pattern_summary,
    "PAN_clade_sharing_pattern_summary.tsv"
)

print("Jaccard similarity:")
print(jaccard.round(3).to_string())

print("PASS : WP3.07D")

# ============================================================
# WP3.07E — QUALITY SENSITIVITY
# ============================================================

section("WP3.07E - QUALITY SENSITIVITY")

DATASETS = [
    "Assigned_clades_44",
    "Filtered_43",
    "Strict_27",
    "MAG_only_41",
    "MAG_filtered_36",
    "MAG_strict_20"
]

quality_records = []
quality_candidates = []
candidate_sets = {}

for dataset in DATASETS:

    selected = membership.loc[
        membership["dataset"].eq(dataset),
        "genome_name"
    ].tolist()

    assert len(selected) > 0
    assert len(selected) == len(set(selected))

    m = metadata[
        metadata["genome_name"].isin(selected)
    ]

    assert len(m) == len(selected)

    dcounts = pd.DataFrame(index=audit.index)
    dn = {}

    for c in CLADES:

        names = m.loc[
            m["clade"].eq(c),
            "genome_name"
        ].tolist()

        assert len(names) > 0, (dataset, c)

        dn[c] = len(names)

        dcounts[c] = presence[names].sum(axis=1)

    dp = pd.DataFrame({
        c: dcounts[c] / dn[c]
        for c in CLADES
    })

    for c in CLADES:

        others = [x for x in CLADES if x != c]

        present = dcounts[c].gt(0)

        specific = (
            present &
            dcounts[others].sum(axis=1).eq(0)
        )

        specific_core = (
            specific &
            dcounts[c].eq(dn[c])
        )

        specific_80 = (
            specific & dp[c].ge(0.80)
        )

        characteristic = (
            dp[c].ge(0.80) &
            dp[others].max(axis=1).le(0.20)
        )

        quality_records.append({
            "dataset": dataset,
            "clade": c,
            "genomes": dn[c],
            "pangenome_clusters": int(present.sum()),
            "core_strict": int(dcounts[c].eq(dn[c]).sum()),
            "clade_specific": int(specific.sum()),
            "clade_specific_core": int(specific_core.sum()),
            "clade_specific_80": int(specific_80.sum()),
            "characteristic_clusters":
                int(characteristic.sum())
        })

        candidate_sets[(dataset, c, "specific")] = set(
            audit.index[specific]
        )

        candidate_sets[(dataset, c, "core")] = set(
            audit.index[specific_core]
        )

        candidate_sets[(dataset, c, "characteristic")] = set(
            audit.index[characteristic]
        )

        ids = audit.index[characteristic]

        quality_candidates.append(pd.DataFrame({
            "dataset": dataset,
            "clade": c,
            "gene_cluster_id": ids,
            "clade_genomes": dn[c],
            "within_clade_prevalence":
                dp.loc[ids, c].to_numpy(),
            "maximum_other_clade_prevalence":
                dp.loc[ids, others].max(axis=1).to_numpy()
        }))

quality_summary = pd.DataFrame(quality_records)

quality_details = pd.concat(
    quality_candidates,
    ignore_index=True
)

assert len(quality_summary) == 36

# Baseline concordance

for c in CLADES:

    r = quality_summary[
        quality_summary["dataset"].eq("Assigned_clades_44") &
        quality_summary["clade"].eq(c)
    ].iloc[0]

    assert r["clade_specific"] == baseline.loc[
        c, "clade_specific_clusters"
    ]

    assert r["clade_specific_core"] == baseline.loc[
        c, "clade_specific_core"
    ]

# Retention relative to assigned-genome baseline

retention_records = []

for dataset in DATASETS:

    for c in CLADES:

        for metric in [
            "specific", "core", "characteristic"
        ]:

            ref = candidate_sets[
                ("Assigned_clades_44", c, metric)
            ]

            current = candidate_sets[
                (dataset, c, metric)
            ]

            retained = len(ref & current)

            retention_records.append({
                "dataset": dataset,
                "clade": c,
                "candidate_type": metric,
                "baseline_clusters": len(ref),
                "current_clusters": len(current),
                "retained_clusters": retained,
                "lost_clusters": len(ref - current),
                "new_clusters": len(current - ref),
                "retention_pct":
                    100 * retained / len(ref)
                    if len(ref) else np.nan
            })

retention = pd.DataFrame(retention_records)

export(
    quality_summary,
    "PAN_clade_quality_sensitivity.tsv"
)

export(
    quality_details,
    "PAN_clade_quality_signature_details.tsv"
)

export(
    retention,
    "PAN_clade_candidate_retention.tsv"
)

print(quality_summary.to_string(index=False))

print("PASS : WP3.07E")

# ============================================================
# WP3.07F — CANDIDATE EXTRACTION
# ============================================================

section("WP3.07F - CANDIDATE EXTRACTION")

candidates = signatures.copy()

for dataset in DATASETS:

    candidates[f"retained_{dataset}"] = [
        gc in candidate_sets[
            (dataset, c, "characteristic")
        ]
        for gc, c in zip(
            candidates["gene_cluster_id"],
            candidates["clade"]
        )
    ]

retained_columns = [
    f"retained_{d}" for d in DATASETS
]

candidates["datasets_retained"] = (
    candidates[retained_columns].sum(axis=1)
)

candidates["robust_all_datasets"] = (
    candidates["datasets_retained"].eq(len(DATASETS))
)

candidates["robust_MAG_datasets"] = (
    candidates[[
        "retained_MAG_only_41",
        "retained_MAG_filtered_36",
        "retained_MAG_strict_20"
    ]].all(axis=1)
)

candidates = candidates.sort_values(
    [
        "clade",
        "datasets_retained",
        "prevalence_difference",
        "within_clade_prevalence",
        "gene_cluster_id"
    ],
    ascending=[True, False, False, False, True]
)

export(
    candidates,
    "PAN_clade_ranked_candidates.tsv"
)

export(
    candidates[candidates["robust_all_datasets"]],
    "PAN_clade_robust_candidates.tsv"
)

export(
    candidates[candidates["robust_MAG_datasets"]],
    "PAN_clade_robust_MAG_candidates.tsv"
)

export(
    details[details["is_globally_exclusive_core"]],
    "PAN_globally_exclusive_core_candidates.tsv"
)

LISTS = OUT / "candidate_IDs"
LISTS.mkdir(exist_ok=True)

list_files = []

for c in CLADES:

    subsets = {
        "specific":
            details[details["clade"].eq(c)],

        "globally_exclusive":
            details[
                details["clade"].eq(c) &
                details["is_globally_exclusive"]
            ],

        "specific_core":
            details[
                details["clade"].eq(c) &
                details["is_clade_specific_core"]
            ],

        "globally_exclusive_core":
            details[
                details["clade"].eq(c) &
                details["is_globally_exclusive_core"]
            ],

        "characteristic":
            candidates[candidates["clade"].eq(c)],

        "robust":
            candidates[
                candidates["clade"].eq(c) &
                candidates["robust_all_datasets"]
            ]
    }

    for name, df in subsets.items():

        path = LISTS / f"Clade_{c}_{name}.txt"

        ids = sorted(
            df["gene_cluster_id"].unique()
        )

        path.write_text(
            "".join(f"{gc}\n" for gc in ids)
        )

        assert len(path.read_text().splitlines()) == len(ids)

        list_files.append(path)

        print(
            f"{path.name}: {len(ids)} clusters"
        )

candidate_summary = (
    candidates.groupby("clade")
    .agg(
        characteristic_clusters=("gene_cluster_id", "size"),
        robust_all_datasets=("robust_all_datasets", "sum"),
        robust_MAG_datasets=("robust_MAG_datasets", "sum")
    )
    .reindex(CLADES, fill_value=0)
    .reset_index()
)

export(
    candidate_summary,
    "PAN_clade_candidate_summary.tsv"
)

print(candidate_summary.to_string(index=False))

print("PASS : WP3.07F")

# ============================================================
# WP3.07G — INDEPENDENT FINAL VALIDATION
# ============================================================

section("WP3.07G - FINAL VALIDATION")

assert len(details) == 3514

assert summary["clade_specific"].sum() == 3514

assert summary["clade_specific_core"].sum() == 730

assert (
    summary["globally_exclusive"] +
    summary["shared_with_unassigned"]
).eq(summary["clade_specific"]).all()

assert distribution[
    "clade_specific_clusters"
].sum() == 3514

assert distribution[
    "globally_exclusive_clusters"
].sum() == summary["globally_exclusive"].sum()

assert len(list_files) == 36

for c in CLADES:

    names = metadata.loc[
        metadata["clade"].eq(c),
        "genome_name"
    ].tolist()

    assigned_other = metadata.loc[
        metadata["clade"].isin(
            [x for x in CLADES if x != c]
        ),
        "genome_name"
    ].tolist()

    all_other = [
        x for x in matrix.columns
        if x not in names
    ]

    independent_specific = (
        presence[names].any(axis=1) &
        ~presence[assigned_other].any(axis=1)
    )

    independent_exclusive = (
        presence[names].any(axis=1) &
        ~presence[all_other].any(axis=1)
    )

    independent_core = (
        presence[names].all(axis=1) &
        ~presence[assigned_other].any(axis=1)
    )

    independent_exclusive_core = (
        presence[names].all(axis=1) &
        ~presence[all_other].any(axis=1)
    )

    d = details[details["clade"].eq(c)]

    assert set(d["gene_cluster_id"]) == set(
        presence.index[independent_specific]
    )

    assert set(d.loc[
        d["is_globally_exclusive"],
        "gene_cluster_id"
    ]) == set(
        presence.index[independent_exclusive]
    )

    assert set(d.loc[
        d["is_clade_specific_core"],
        "gene_cluster_id"
    ]) == set(
        presence.index[independent_core]
    )

    assert set(d.loc[
        d["is_globally_exclusive_core"],
        "gene_cluster_id"
    ]) == set(
        presence.index[independent_exclusive_core]
    )

    print(f"Clade {c}: independent validation PASS")

assert (
    retention["retained_clusters"] +
    retention["lost_clusters"]
).eq(retention["baseline_clusters"]).all()

assert (
    retention["retained_clusters"] +
    retention["new_clusters"]
).eq(retention["current_clusters"]).all()

assert candidates["retained_Assigned_clades_44"].all()

print("PASS : WP3.07G")

# ============================================================
# WP3.07H — SCIENTIFIC FIGURES
# ============================================================

section("WP3.07H - SCIENTIFIC FIGURES")

x = np.arange(6)
colors = [COLORS[c] for c in CLADES]

# ------------------------------------------------------------
# CLS01 - Specificity and exclusivity
# ------------------------------------------------------------

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

s = summary.set_index("clade").loc[CLADES]

for ax, a, b, title in [
    (
        axes[0],
        "clade_specific",
        "globally_exclusive",
        "A. Specific gene clusters"
    ),
    (
        axes[1],
        "clade_specific_core",
        "globally_exclusive_core",
        "B. Specific core clusters"
    )
]:

    ax.bar(
        x - 0.18, s[a], width=0.36,
        color="#4477AA",
        label="Specific among assigned clades"
    )

    ax.bar(
        x + 0.18, s[b], width=0.36,
        color="#228833",
        label="Exclusive across all 48 genomes"
    )

    ax.set_xticks(x)
    ax.set_xticklabels(CLADES)
    ax.set_ylabel("Gene clusters")
    ax.set_title(title)
    ax.grid(axis="y", alpha=0.15)
    ax.legend(fontsize=8)

fig.tight_layout()

save(fig, "CLS01_clade_specificity")

# ------------------------------------------------------------
# CLS02 - Within-clade prevalence
# ------------------------------------------------------------

fig, axes = plt.subplots(2, 3, figsize=(13, 8))

for ax, c in zip(axes.flat, CLADES):

    d = distribution[
        distribution["clade"].eq(c)
    ]

    ax.bar(
        d["genomes_present"],
        d["clade_specific_clusters"],
        color=COLORS[c]
    )

    ax.set_xticks(d["genomes_present"])

    ax.set_title(
        f"Clade {c} (n={sizes[c]})"
    )

    ax.set_xlabel("Genomes containing cluster")
    ax.set_ylabel("Specific clusters")
    ax.grid(axis="y", alpha=0.15)

fig.tight_layout()

save(fig, "CLS02_specific_cluster_prevalence")

# ------------------------------------------------------------
# CLS03 - Threshold sensitivity
# ------------------------------------------------------------

fig, axes = plt.subplots(1, 3, figsize=(15, 5))

for ax, outside in zip(axes, OUTSIDE_THRESHOLDS):

    for c in CLADES:

        d = threshold_summary[
            threshold_summary["clade"].eq(c) &
            threshold_summary[
                "maximum_outside_prevalence"
            ].eq(outside)
        ]

        ax.plot(
            100 * d["minimum_inside_prevalence"],
            d["characteristic_clusters"],
            marker="o",
            color=COLORS[c],
            label=c
        )

    ax.set_title(
        f"Outside prevalence <= {100*outside:.0f}%"
    )

    ax.set_xlabel("Minimum within-clade prevalence (%)")
    ax.set_ylabel("Characteristic clusters")
    ax.set_xticks([70, 80, 90, 100])
    ax.grid(alpha=0.15)

axes[-1].legend(title="Clade")

fig.tight_layout()

save(fig, "CLS03_signature_threshold_sensitivity")

# ------------------------------------------------------------
# CLS04 - Jaccard similarity
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(7, 6))

im = ax.imshow(
    jaccard.to_numpy(),
    cmap="Blues",
    vmin=0,
    vmax=1
)

ax.set_xticks(x)
ax.set_yticks(x)

ax.set_xticklabels(CLADES)
ax.set_yticklabels(CLADES)

for i in range(6):

    for j in range(6):

        v = jaccard.iloc[i, j]

        ax.text(
            j, i, f"{v:.2f}",
            ha="center",
            va="center",
            color="white" if v > 0.60 else "black"
        )

fig.colorbar(
    im, ax=ax,
    label="Jaccard similarity"
)

ax.set_title("Interclade gene repertoire similarity")

save(fig, "CLS04_interclade_jaccard")

# ------------------------------------------------------------
# CLS05 - Shared gene clusters
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(7, 6))

im = ax.imshow(
    shared_matrix.to_numpy(),
    cmap="Blues"
)

ax.set_xticks(x)
ax.set_yticks(x)
ax.set_xticklabels(CLADES)
ax.set_yticklabels(CLADES)

limit = shared_matrix.to_numpy().max() * 0.60

for i in range(6):

    for j in range(6):

        v = shared_matrix.iloc[i, j]

        ax.text(
            j, i, str(v),
            ha="center", va="center",
            color="white" if v > limit else "black"
        )

fig.colorbar(im, ax=ax, label="Shared gene clusters")

ax.set_title("Shared gene clusters between clades")

save(fig, "CLS05_interclade_shared_clusters")

# ------------------------------------------------------------
# CLS06 - Quality sensitivity
# ------------------------------------------------------------

fig, axes = plt.subplots(2, 3, figsize=(15, 9))

short_labels = [
    "Assigned",
    "Filtered",
    "Strict",
    "MAGs",
    "MAG filt.",
    "MAG strict"
]

for ax, c in zip(axes.flat, CLADES):

    d = quality_summary[
        quality_summary["clade"].eq(c)
    ].set_index("dataset").loc[DATASETS]

    ax.plot(
        x,
        d["clade_specific"],
        marker="o",
        color=COLORS[c],
        label="Specific"
    )

    ax.plot(
        x,
        d["clade_specific_core"],
        marker="s",
        color="#444444",
        linestyle="--",
        label="Specific core"
    )

    ax.set_xticks(x)

    ax.set_xticklabels([
        f"{label}\n(n={n})"
        for label, n in zip(
            short_labels, d["genomes"]
        )
    ], rotation=30, ha="right", fontsize=8)

    ax.set_title(f"Clade {c}")
    ax.set_ylabel("Gene clusters")
    ax.grid(axis="y", alpha=0.15)

axes[0, 0].legend(fontsize=8)

fig.tight_layout()

save(fig, "CLS06_quality_sensitivity")

# ------------------------------------------------------------
# CLS07 - Robust candidates
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 5))

d = candidate_summary.set_index("clade").loc[CLADES]

for offset, metric, color, label in [
    (
        -0.25,
        "characteristic_clusters",
        "#4477AA",
        "Characteristic"
    ),
    (
        0,
        "robust_MAG_datasets",
        "#CCBB44",
        "Retained in all MAG datasets"
    ),
    (
        0.25,
        "robust_all_datasets",
        "#228833",
        "Retained in all datasets"
    )
]:

    ax.bar(
        x + offset,
        d[metric],
        width=0.24,
        color=color,
        label=label
    )

ax.set_xticks(x)
ax.set_xticklabels(CLADES)
ax.set_xlabel("Clade")
ax.set_ylabel("Candidate gene clusters")
ax.set_title("Robustness of characteristic gene clusters")
ax.legend(fontsize=9)
ax.grid(axis="y", alpha=0.15)

save(fig, "CLS07_robust_candidates")

# ------------------------------------------------------------
# CLS08 - Sharing patterns
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 6))

d = pattern_summary[
    pattern_summary["clades_present"].gt(0)
].head(15).sort_values("gene_clusters")

ax.barh(
    d["clade_pattern"],
    d["gene_clusters"],
    color=[
        "#228833" if n == 6 else "#4477AA"
        for n in d["clades_present"]
    ]
)

ax.set_xlabel("Gene clusters")
ax.set_ylabel("Clade combination")
ax.set_title("Most frequent assigned-clade sharing patterns")

save(fig, "CLS08_clade_sharing_patterns")

# ============================================================
# FINAL OUTPUT AUDIT
# ============================================================

section("FINAL WP3.07 AUDIT")

assert len(figures) == 8
assert len(set(figures)) == 8

for fmt in ["PDF", "SVG", "PNG"]:

    for name in figures:

        path = FIG / fmt / f"{name}.{fmt.lower()}"

        assert path.is_file()
        assert path.stat().st_size > 0

    print(f"{fmt}: 8/8 | PASS")

for path in exports:
    assert path.is_file()
    assert path.stat().st_size > 0

print("\n========== SCIENTIFIC SUMMARY ==========")

print(summary[[
    "clade",
    "genomes",
    "clade_specific",
    "globally_exclusive",
    "clade_specific_core",
    "globally_exclusive_core",
    "clade_specific_80"
]].to_string(index=False))

print("\n========== CANDIDATE SUMMARY ==========")

print(candidate_summary.to_string(index=False))

print("\n========== GLOBAL TOTALS ==========")

print("Global clusters:", len(audit))
print("Specific clusters:", len(details))

print(
    "Globally exclusive clusters:",
    summary["globally_exclusive"].sum()
)

print(
    "Specific core clusters:",
    summary["clade_specific_core"].sum()
)

print(
    "Globally exclusive core clusters:",
    summary["globally_exclusive_core"].sum()
)

print("Characteristic candidates:", len(candidates))

print(
    "Robust candidates:",
    candidates["robust_all_datasets"].sum()
)

print("New TSV tables:", len(exports))
print("Candidate ID lists:", len(list_files))
print("Scientific figures:", len(figures))
print("Graphic files:", len(figures) * 3)
print("Database modifications: none")

print("\nWP3.07B: PASS")
print("WP3.07C: PASS")
print("WP3.07D: PASS")
print("WP3.07E: PASS")
print("WP3.07F: PASS")
print("WP3.07G: PASS")
print("WP3.07H: PASS")

print("\nPASS : WP3.07 COMPLETE")
