from pathlib import Path
import sqlite3
import hashlib
import time
import re
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ============================================================
# CONFIGURATION
# ============================================================

START = time.time()

ROOT = Path("07_pangenome")

PAN = (
    ROOT / "global/Polaribacter_48/"
    "Polaribacter_48-PAN.db"
)

OUT = ROOT / "statistics/homogeneity"

FIG = Path("13_figures/WP3_homogeneity")

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(
        parents=True, exist_ok=True
    )

CLADES = [
    "1-a", "1-b", "2-a",
    "2-b", "3-a", "3-b"
]

CATEGORIES = [
    "Core_strict",
    "Soft_core_exclusive",
    "Shell",
    "Cloud_exclusive",
    "Genome_specific"
]

CAT_LABELS = [
    "Core", "Soft-core",
    "Shell", "Cloud", "Specific"
]

CAT_COLORS = [
    "#4477AA", "#66CCEE",
    "#228833", "#CCBB44",
    "#AA3377"
]

CL_COLORS = [
    "#4477AA", "#66CCEE",
    "#228833", "#CCBB44",
    "#EE6677", "#AA3377"
]

METRICS = ["GHI", "FHI", "CHI"]

exports = []
figures = []

rng = np.random.default_rng(42)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 600
})

def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70, flush=True)

def checksum(path):
    h = hashlib.sha256()

    with open(path, "rb") as f:
        for chunk in iter(
            lambda: f.read(1048576), b""
        ):
            h.update(chunk)

    return h.hexdigest()

def export(df, name):

    path = OUT / name

    df.to_csv(
        path,
        sep="\t",
        index=False,
        float_format="%.8f"
    )

    assert path.stat().st_size > 0

    exports.append(path)

    print(
        f"EXPORT: {name} | "
        f"{len(df)} rows"
    )

def save(fig, name):

    for fmt in ["PDF", "SVG", "PNG"]:

        path = (
            FIG / fmt /
            f"{name}.{fmt.lower()}"
        )

        fig.savefig(
            path,
            dpi=600,
            bbox_inches="tight",
            pad_inches=0.15
        )

        assert path.stat().st_size > 0

    plt.close(fig)

    figures.append(name)

    print(f"PASS : {name}", flush=True)

def normalize(value):

    return re.sub(
        r"[^a-z0-9]+",
        "_",
        str(value).lower()
    ).strip("_")

# ============================================================
# WP3.10BA - EXTRACTION
# ============================================================

section("WP3.10BA - INDEX EXTRACTION")

assert PAN.is_file()

original_hash = checksum(PAN)

with sqlite3.connect(
    PAN.resolve().as_uri() + "?mode=ro",
    uri=True
) as con:

    assert con.execute(
        "PRAGMA integrity_check"
    ).fetchone()[0] == "ok"

    additional = pd.read_sql_query(
        """
        SELECT item_name,
               data_key,
               data_value,
               data_group
        FROM item_additional_data
        """,
        con
    )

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

assert not members.duplicated([
    "genome_name", "gene_caller_id"
]).any()

assert members[
    "gene_cluster_id"
].nunique() == 9312

inventory = (
    additional.groupby(
        ["data_group", "data_key"],
        dropna=False
    )
    .size()
    .reset_index(name="rows")
)

print(
    inventory.to_string(index=False)
)

export(
    inventory,
    "HOM_database_key_inventory.tsv"
)

ALIASES = {
    "GHI": [
        "geometric_homogeneity_index",
        "geometric_homogeneity",
        "ghi"
    ],
    "FHI": [
        "functional_homogeneity_index",
        "functional_homogeneity",
        "fhi"
    ],
    "CHI": [
        "combined_homogeneity_index",
        "combined_homogeneity",
        "chi"
    ],
    "AAI_mean": [
        "AAI_avg",
        "AAI_mean",
        "average_amino_acid_identity",
        "mean_amino_acid_identity",
        "amino_acid_identity_avg"
    ],
    "AAI_min": [
        "AAI_min",
        "minimum_amino_acid_identity"
    ],
    "AAI_max": [
        "AAI_max",
        "maximum_amino_acid_identity"
    ]
}

data = pd.DataFrame({
    "gene_cluster_id": sorted(
        members["gene_cluster_id"].unique()
    )
})

mapping = []

for metric, aliases in ALIASES.items():

    aliases = {
        normalize(x) for x in aliases
    }

    selected = additional[
        additional["data_key"]
        .map(normalize)
        .isin(aliases)
    ].copy()

    if selected.empty:

        if metric in METRICS:

            raise RuntimeError(
                f"Required index not found: {metric}"
            )

        print(
            f"OPTIONAL INDEX UNAVAILABLE: {metric}"
        )

        continue

    selected["numeric_value"] = (
        pd.to_numeric(
            selected["data_value"],
            errors="coerce"
        )
    )

    conflicts = (
        selected.groupby("item_name")[
            "numeric_value"
        ]
        .nunique(dropna=False)
        .gt(1)
    )

    assert not conflicts.any(), (
        f"Conflicting values: {metric}"
    )

    for key in selected["data_key"].unique():

        mapping.append({
            "metric": metric,
            "database_key": key
        })

    selected = selected.drop_duplicates(
        "item_name"
    )

    assert set(selected["item_name"]) <= set(
        data["gene_cluster_id"]
    )

    data = data.merge(
        selected[[
            "item_name", "numeric_value"
        ]].rename(columns={
            "item_name": "gene_cluster_id",
            "numeric_value": metric
        }),
        on="gene_cluster_id",
        how="left",
        validate="one_to_one"
    )

    print(
        metric,
        "| matched rows:",
        len(selected)
    )

export(
    pd.DataFrame(mapping),
    "HOM_index_mapping.tsv"
)

print("PASS : WP3.10BA")

# ============================================================
# WP3.10BB - VALIDATION AND METADATA
# ============================================================

section("WP3.10BB - VALUE VALIDATION")

classification = pd.read_csv(
    ROOT / "statistics/composition/"
    "PAN_cluster_classification.tsv",
    sep="\t"
)

specific = pd.read_csv(
    ROOT / "statistics/clade_specific/"
    "PAN_clade_specific_cluster_details.tsv",
    sep="\t"
)

assert len(classification) == 9312

assert len(specific) == 3514

assert classification[
    "gene_cluster_id"
].is_unique

assert specific[
    "gene_cluster_id"
].is_unique

data = data.merge(
    classification,
    on="gene_cluster_id",
    validate="one_to_one"
)

data = data.merge(
    specific[[
        "gene_cluster_id",
        "clade",
        "within_clade_prevalence_pct",
        "is_globally_exclusive"
    ]],
    on="gene_cluster_id",
    how="left",
    validate="one_to_one"
)

assert len(data) == 9312

assert data["clade"].notna().sum() == 3514

assert data["total_gene_copies"].sum() == 106539

assert set(data["pan_category"]) == set(
    CATEGORIES
)

# A true singleton has no second protein
# with which to compare its sequence.

data["eligible_multisequence"] = (
    data["total_gene_copies"] >= 2
)

assert (
    ~data["eligible_multisequence"]
).sum() == 4013

audit = []

available = [
    x for x in ALIASES
    if x in data.columns
]

for metric in available:

    values = data[metric].copy()

    negative = values.lt(0)

    maximum = (
        1 if metric in METRICS
        else 100
    )

    assert not values.gt(maximum).any(), (
        metric,
        "Values above expected range"
    )

    # Negative sentinel values are invalid,
    # not biological low-homogeneity scores.

    data[metric] = values.mask(negative)

    audit.append({
        "metric": metric,
        "total_clusters": len(data),
        "original_missing": int(
            values.isna().sum()
        ),
        "negative_sentinel": int(
            negative.sum()
        ),
        "valid_all_clusters": int(
            data[metric].notna().sum()
        ),
        "valid_multisequence_clusters": int(
            (
                data[metric].notna() &
                data["eligible_multisequence"]
            ).sum()
        ),
        "minimum_valid": data[metric].min(),
        "maximum_valid": data[metric].max()
    })

# Preserve original AAI scale.
# Do not automatically convert percentages
# into proportions without verification.

if {
    "AAI_min", "AAI_mean", "AAI_max"
} <= set(available):

    aai = data[[
        "AAI_min", "AAI_mean", "AAI_max"
    ]].dropna()

    assert (
        aai["AAI_min"] <=
        aai["AAI_mean"] + 1e-6
    ).all()

    assert (
        aai["AAI_mean"] <=
        aai["AAI_max"] + 1e-6
    ).all()

audit = pd.DataFrame(audit)

export(
    audit,
    "HOM_index_validation.tsv"
)

print(audit.to_string(index=False))

eligible = data[
    data["eligible_multisequence"]
].copy()

assert len(eligible) == 5299

for metric in METRICS:

    assert eligible[metric].notna().any(), (
        f"No usable values: {metric}"
    )

export(
    data,
    "HOM_cluster_details.tsv"
)

print("PASS : WP3.10BB")

# ============================================================
# DESCRIPTIVE STATISTICS
# ============================================================

def describe(group, metric):

    v = group[metric].dropna()

    return {
        "metric": metric,
        "total_clusters": len(group),
        "valid_clusters": len(v),
        "missing_clusters": len(group) - len(v),
        "mean": v.mean(),
        "sd": v.std(ddof=1),
        "median": v.median(),
        "q025": v.quantile(0.025),
        "q25": v.quantile(0.25),
        "q75": v.quantile(0.75),
        "q975": v.quantile(0.975),
        "minimum": v.min(),
        "maximum": v.max()
    }

# ============================================================
# WP3.10BC - GLOBAL DISTRIBUTIONS
# ============================================================

section("WP3.10BC - GLOBAL DISTRIBUTIONS")

records = []

for label, group in [
    ("All_clusters", data),
    ("Multisequence_only", eligible)
]:

    for metric in available:

        records.append({
            "dataset": label,
            **describe(group, metric)
        })

global_summary = pd.DataFrame(records)

export(
    global_summary,
    "HOM_global_summary.tsv"
)

print(
    global_summary.round(4)
    .to_string(index=False)
)

print("PASS : WP3.10BC")

# ============================================================
# WP3.10BD - PANGENOME CATEGORIES
# ============================================================

section("WP3.10BD - PANGENOME CATEGORIES")

records = []

for category in CATEGORIES:

    group = eligible[
        eligible["pan_category"].eq(
            category
        )
    ]

    for metric in available:

        records.append({
            "pan_category": category,
            **describe(group, metric)
        })

category_summary = pd.DataFrame(records)

export(
    category_summary,
    "HOM_category_summary.tsv"
)

print(
    category_summary[[
        "pan_category",
        "metric",
        "valid_clusters",
        "mean",
        "median",
        "q25",
        "q75"
    ]].round(4).to_string(index=False)
)

print("PASS : WP3.10BD")

# ============================================================
# WP3.10BE - CLADE-SPECIFIC CLUSTERS
# ============================================================

section("WP3.10BE - CLADE SPECIFICITY")

records = []

for clade in CLADES:

    group = eligible[
        eligible["clade"].eq(clade)
    ]

    for metric in available:

        records.append({
            "clade": clade,
            **describe(group, metric)
        })

clade_summary = pd.DataFrame(records)

export(
    clade_summary,
    "HOM_clade_specific_summary.tsv"
)

print(
    clade_summary[[
        "clade",
        "metric",
        "valid_clusters",
        "mean",
        "median"
    ]].round(4).to_string(index=False)
)

print("PASS : WP3.10BE")

# ============================================================
# WP3.10BF - LOW HOMOGENEITY SCREENING
# ============================================================

section("WP3.10BF - LOW HOMOGENEITY")

thresholds = [0.50, 0.70, 0.90]

records = []

groups = [
    ("Global", "All", eligible)
]

groups += [
    (
        "Category",
        category,
        eligible[
            eligible["pan_category"].eq(
                category
            )
        ]
    )
    for category in CATEGORIES
]

groups += [
    (
        "Clade_specific",
        clade,
        eligible[
            eligible["clade"].eq(clade)
        ]
    )
    for clade in CLADES
]

for group_type, label, group in groups:

    for metric in METRICS:

        v = group[metric].dropna()

        for threshold in thresholds:

            count = int(
                v.lt(threshold).sum()
            )

            records.append({
                "group_type": group_type,
                "group": label,
                "metric": metric,
                "threshold": threshold,
                "valid_clusters": len(v),
                "below_threshold": count,
                "below_threshold_pct": (
                    100 * count / len(v)
                    if len(v) else np.nan
                )
            })

threshold_summary = pd.DataFrame(records)

export(
    threshold_summary,
    "HOM_threshold_sensitivity.tsv"
)

low = eligible[
    eligible[METRICS]
    .lt(0.70)
    .any(axis=1)
].copy()

for metric in METRICS:

    low[f"{metric}_below_070"] = (
        low[metric].lt(0.70)
    )

low = low.sort_values(
    "CHI",
    na_position="last"
)

export(
    low,
    "HOM_low_homogeneity_candidates.tsv"
)

print(
    "Clusters flagged below 0.70:",
    len(low)
)

print(
    threshold_summary[
        threshold_summary["group_type"]
        .eq("Global")
    ].round(4).to_string(index=False)
)

print("PASS : WP3.10BF")

# ============================================================
# WP3.10BG - EXPLORATORY CORRELATIONS
# ============================================================

section("WP3.10BG - CORRELATIONS")

variables = available + [
    "genomes_present",
    "total_gene_copies",
    "extra_gene_copies"
]

records = []

for metric in METRICS:

    for variable in variables:

        if metric == variable:
            continue

        pair = eligible[[
            metric, variable
        ]].dropna()

        if (
            len(pair) >= 3 and
            pair[metric].nunique() > 1 and
            pair[variable].nunique() > 1
        ):

            rho, _ = spearmanr(
                pair[metric],
                pair[variable]
            )

        else:

            rho = np.nan

        records.append({
            "metric": metric,
            "variable": variable,
            "paired_clusters": len(pair),
            "spearman_rho": rho
        })

correlations = pd.DataFrame(records)

export(
    correlations,
    "HOM_spearman_correlations.tsv"
)

print(
    correlations.round(4)
    .to_string(index=False)
)

print("PASS : WP3.10BG")

# ============================================================
# WP3.10BH - SCIENTIFIC FIGURES
# ============================================================

section("WP3.10BH - FIGURES")

# HOM01 - Global distributions

fig, axes = plt.subplots(
    1, 3, figsize=(13, 4)
)

for ax, metric, color in zip(
    axes,
    METRICS,
    ["#4477AA", "#228833", "#AA3377"]
):

    v = eligible[metric].dropna()

    ax.hist(
        v,
        bins=np.linspace(0, 1, 31),
        color=color,
        edgecolor="white"
    )

    ax.axvline(
        v.median(),
        color="#444444",
        linestyle="--",
        label="Median"
    )

    ax.set_xlim(0, 1.02)
    ax.set_xlabel(metric)
    ax.set_ylabel("Gene clusters")
    ax.set_title(f"{metric} (n={len(v)})")
    ax.legend()

fig.tight_layout()

save(
    fig,
    "HOM01_global_distributions"
)

# HOM02 - Pangenome categories

fig, axes = plt.subplots(
    1, 3, figsize=(15, 5)
)

for ax, metric in zip(
    axes, METRICS
):

    values = [
        eligible.loc[
            eligible["pan_category"]
            .eq(category),
            metric
        ].dropna().to_numpy()
        for category in CATEGORIES
    ]

    bp = ax.boxplot(
        values,
        labels=CAT_LABELS,
        patch_artist=True,
        showfliers=False
    )

    for patch, color in zip(
        bp["boxes"], CAT_COLORS
    ):

        patch.set_facecolor(color)

    ax.set_ylim(-0.02, 1.03)
    ax.set_ylabel(metric)
    ax.tick_params(axis="x", rotation=40)
    ax.grid(axis="y", alpha=0.15)

fig.tight_layout()

save(
    fig,
    "HOM02_pangenome_categories"
)

# HOM03 - Clade-specific clusters

fig, axes = plt.subplots(
    1, 3, figsize=(15, 5)
)

for ax, metric in zip(
    axes, METRICS
):

    values = [
        eligible.loc[
            eligible["clade"].eq(clade),
            metric
        ].dropna().to_numpy()
        for clade in CLADES
    ]

    bp = ax.boxplot(
        values,
        labels=CLADES,
        patch_artist=True,
        showfliers=False
    )

    for patch, color in zip(
        bp["boxes"], CL_COLORS
    ):

        patch.set_facecolor(color)

    ax.set_ylim(-0.02, 1.03)
    ax.set_xlabel("Clade")
    ax.set_ylabel(metric)
    ax.grid(axis="y", alpha=0.15)

fig.tight_layout()

save(
    fig,
    "HOM03_clade_specific_clusters"
)

# HOM04 - GHI versus FHI

fig, ax = plt.subplots(
    figsize=(7, 6)
)

pair = eligible[[
    "GHI", "FHI"
]].dropna()

hb = ax.hexbin(
    pair["GHI"],
    pair["FHI"],
    gridsize=40,
    mincnt=1,
    cmap="viridis",
    bins="log"
)

fig.colorbar(
    hb, ax=ax,
    label="Gene clusters"
)

ax.set_xlabel("GHI")
ax.set_ylabel("FHI")
ax.set_title(
    "Geometric and functional homogeneity"
)

save(
    fig,
    "HOM04_GHI_vs_FHI"
)

# HOM05 - Prevalence and homogeneity

fig, axes = plt.subplots(
    1, 3, figsize=(15, 5)
)

for ax, metric in zip(
    axes, METRICS
):

    pair = eligible[[
        "genomes_present", metric
    ]].dropna()

    ax.scatter(
        pair["genomes_present"],
        pair[metric],
        s=5,
        alpha=0.15,
        color="#4477AA",
        rasterized=True
    )

    median = pair.groupby(
        "genomes_present"
    )[metric].median()

    ax.plot(
        median.index,
        median.values,
        color="#EE6677",
        linewidth=2,
        label="Median"
    )

    ax.set_xlabel("Genomes present")
    ax.set_ylabel(metric)
    ax.set_ylim(-0.02, 1.03)
    ax.legend()

fig.tight_layout()

save(
    fig,
    "HOM05_prevalence_relationships"
)

# HOM06 - Threshold sensitivity

fig, axes = plt.subplots(
    1, 3, figsize=(15, 5)
)

for ax, metric in zip(
    axes, METRICS
):

    for category, label, color in zip(
        CATEGORIES,
        CAT_LABELS,
        CAT_COLORS
    ):

        d = threshold_summary[
            threshold_summary["group_type"]
            .eq("Category") &
            threshold_summary["group"]
            .eq(category) &
            threshold_summary["metric"]
            .eq(metric)
        ]

        ax.plot(
            d["threshold"],
            d["below_threshold_pct"],
            marker="o",
            color=color,
            label=label
        )

    ax.set_xlabel("Screening threshold")
    ax.set_ylabel("Clusters below threshold (%)")
    ax.set_title(metric)
    ax.grid(alpha=0.15)

axes[-1].legend(fontsize=8)

fig.tight_layout()

save(
    fig,
    "HOM06_threshold_sensitivity"
)

# HOM07 - Correlation matrix

corr = correlations.pivot(
    index="metric",
    columns="variable",
    values="spearman_rho"
).reindex(METRICS)

fig, ax = plt.subplots(
    figsize=(12, 4)
)

image = ax.imshow(
    corr.to_numpy(dtype=float),
    cmap="coolwarm",
    vmin=-1,
    vmax=1,
    aspect="auto"
)

ax.set_xticks(
    np.arange(len(corr.columns))
)

ax.set_xticklabels(
    corr.columns,
    rotation=45,
    ha="right"
)

ax.set_yticks(
    np.arange(len(corr.index))
)

ax.set_yticklabels(corr.index)

for i in range(len(corr.index)):

    for j in range(len(corr.columns)):

        v = corr.iloc[i, j]

        if np.isfinite(v):

            ax.text(
                j, i,
                f"{v:.2f}",
                ha="center",
                va="center",
                fontsize=9
            )

fig.colorbar(
    image, ax=ax,
    label="Spearman rho"
)

fig.tight_layout()

save(
    fig,
    "HOM07_correlation_matrix"
)

# HOM08 - Index availability

fig, ax = plt.subplots(
    figsize=(9, 5)
)

d = audit.set_index("metric").loc[
    available
]

valid = d[
    "valid_multisequence_clusters"
]

missing = len(eligible) - valid

x = np.arange(len(d))

ax.bar(
    x, valid,
    color="#228833",
    label="Valid"
)

ax.bar(
    x, missing,
    bottom=valid,
    color="#BBBBBB",
    label="Unavailable"
)

ax.set_xticks(x)
ax.set_xticklabels(d.index)
ax.set_ylabel("Multisequence clusters")
ax.set_title("Homogeneity index availability")
ax.legend()

fig.tight_layout()

save(
    fig,
    "HOM08_index_availability"
)

# ============================================================
# FINAL AUDIT
# ============================================================

section("FINAL WP3.10B AUDIT")

assert len(data) == 9312
assert len(eligible) == 5299
assert len(exports) == 10
assert len(figures) == 8

assert checksum(PAN) == original_hash

print("Original PAN.db unchanged: PASS")

for path in exports:

    assert path.is_file()
    assert path.stat().st_size > 0

for fmt in ["PDF", "SVG", "PNG"]:

    for name in figures:

        path = (
            FIG / fmt /
            f"{name}.{fmt.lower()}"
        )

        assert path.is_file()
        assert path.stat().st_size > 0

    print(f"{fmt}: 8/8 | PASS")

print("\n========== GLOBAL SUMMARY ==========")

print(
    global_summary[
        global_summary["dataset"]
        .eq("Multisequence_only")
    ].round(4).to_string(index=False)
)

print("\n========== FINAL TOTALS ==========")

print("Total clusters:", len(data))
print("Multisequence clusters:", len(eligible))
print("True singletons excluded:", 4013)
print("Available indices:", available)
print("Low homogeneity candidates:", len(low))
print("TSV tables:", len(exports))
print("Scientific figures:", len(figures))
print("Graphic files:", len(figures) * 3)
print("Database modified: none")

print(
    "Execution time:",
    round(time.time() - START, 2),
    "seconds"
)

for stage in "ABCDEFGH":
    print(f"WP3.10B{stage}: PASS")

print("\nPASS : WP3.10B COMPLETE")
