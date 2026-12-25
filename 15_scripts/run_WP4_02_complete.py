from pathlib import Path
import hashlib
import time
import re
import warnings

import numpy as np
import pandas as pd

from scipy.stats import fisher_exact, mannwhitneyu

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

START = time.time()

# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(
    "08_functional_annotation/WP4_01_profiles"
)

ANN = Path(
    "07_pangenome/final_exports/tables/"
    "PAN_original_annotations.tsv"
)

OUT = Path(
    "08_functional_annotation/WP4_02_enrichment"
)

FIG = Path(
    "13_figures/WP4_functional_enrichment"
)

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(
        parents=True, exist_ok=True
    )

CLADES = [
    "1-a", "1-b", "2-a",
    "2-b", "3-a", "3-b"
]

COLORS = [
    "#4477AA", "#66CCEE",
    "#228833", "#CCBB44",
    "#EE6677", "#AA3377"
]

TYPES = [
    "COG_category",
    "COG_function",
    "COG_pathway",
    "KO",
    "KEGG_module",
    "KEGG_class",
    "KEGG_subclass",
    "KEGG_BRITE_category",
    "KEGG_pathway",
    "KEGG_BRITE_general"
]

EXPORTS = []
FIGURES = []

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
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
        float_format="%.8g"
    )

    assert path.stat().st_size > 0
    EXPORTS.append(path)

    print(
        f"EXPORT: {name} | {len(df)} rows",
        flush=True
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
    FIGURES.append(name)

    print(f"PASS : {name}", flush=True)

def bh(pvalues):

    p = np.asarray(pvalues, dtype=float)

    assert np.isfinite(p).all()
    assert ((p >= 0) & (p <= 1)).all()

    if len(p) == 0:
        return p

    order = np.argsort(p)
    ranked = p[order]

    adjusted = (
        ranked * len(p)
        / np.arange(1, len(p)+1)
    )

    adjusted = np.minimum.accumulate(
        adjusted[::-1]
    )[::-1]

    result = np.empty_like(adjusted)

    result[order] = np.clip(
        adjusted, 0, 1
    )

    return result

assert np.allclose(
    bh([0.01, 0.04, 0.03]),
    [0.03, 0.04, 0.04]
)

# ============================================================
# INPUT VALIDATION
# ============================================================

section("WP4.02 - INPUT VALIDATION")

paths = sorted(ROOT.glob("*.tsv")) + [ANN]

assert len(paths) == 41

hashes = {
    str(path): checksum(path)
    for path in paths
}

meta = pd.read_csv(
    ROOT / "FUNC_genome_metadata.tsv",
    sep="\t"
)

ann = pd.read_csv(
    ANN,
    sep="\t",
    low_memory=False
)

assert len(meta) == 48
assert len(ann) == 342172
assert meta["genome_name"].is_unique

for col in [
    "is_MAG",
    "pass_filtered",
    "pass_strict"
]:

    meta[col] = (
        meta[col].astype(str)
        .str.lower()
        .isin(["true", "1", "1.0"])
    )

assert meta["is_MAG"].sum() == 41

primary = meta[
    meta["is_MAG"]
    & meta["clade"].isin(CLADES)
].copy()

assert len(primary) == 41

assert (
    primary["clade"].value_counts()
    .reindex(CLADES).tolist()
    == [9, 5, 11, 4, 6, 6]
)

profiles = {}

for name in TYPES:

    d = pd.read_csv(
        ROOT /
        f"FUNC_{name}_genome_profiles.tsv",
        sep="\t"
    )

    assert not d.duplicated([
        "genome_name", "feature"
    ]).any()

    assert len(d) == (
        48 * d["feature"].nunique()
    )

    assert set(d["genome_name"]) == set(
        meta["genome_name"]
    )

    assert d["protein_count"].ge(0).all()
    assert d["per_Mbp"].ge(0).all()

    profiles[name] = d

print("48 genomes validated")
print("41 MAGs in primary analysis")
print("10 functional profile types")
print("342172 original annotation rows")

# ============================================================
# WP4.02A/B - FUNCTIONAL ENRICHMENT
# ============================================================

section("WP4.02A/B - FUNCTIONAL ENRICHMENT")

def test_profiles(
    profile,
    selected,
    feature_type,
    dataset,
    allowed=None
):

    names = selected["genome_name"].tolist()

    d = profile[
        profile["genome_name"].isin(names)
    ].copy()

    if allowed is not None:

        d = d[
            d["feature"].isin(allowed)
        ]

    counts = d.pivot(
        index="feature",
        columns="genome_name",
        values="protein_count"
    ).reindex(columns=names)

    density = d.pivot(
        index="feature",
        columns="genome_name",
        values="per_Mbp"
    ).reindex(columns=names)

    assert counts.notna().all().all()
    assert density.notna().all().all()

    presence = counts.to_numpy() > 0
    values = density.to_numpy()

    labels = selected["clade"].to_numpy()

    records = []

    for i, feature in enumerate(
        counts.index
    ):

        # Exclude very rare functions and
        # features with invariant densities.

        total_present = int(
            presence[i].sum()
        )

        if total_present < 2:
            continue

        for clade in CLADES:

            inside = labels == clade
            outside = ~inside

            n1 = int(inside.sum())
            n2 = int(outside.sum())

            if min(n1, n2) < 2:
                continue

            a = int(
                presence[i, inside].sum()
            )

            b = n1 - a

            c = int(
                presence[i, outside].sum()
            )

            d0 = n2 - c

            table = [[a, b], [c, d0]]

            _, p_fisher = fisher_exact(
                table,
                alternative="two-sided"
            )

            # Finite odds ratio for reporting.
            # Haldane-Anscombe correction.

            odds_ratio = (
                (a+0.5)*(d0+0.5)
                / ((b+0.5)*(c+0.5))
            )

            x = values[i, inside]
            y = values[i, outside]

            if np.all(
                np.concatenate([x, y])
                == x[0]
            ):

                u = n1*n2/2
                p_mw = 1.0

            else:

                u, p_mw = mannwhitneyu(
                    x, y,
                    alternative="two-sided",
                    method="asymptotic"
                )

            delta = (
                2*u/(n1*n2)-1
            )

            records.append({
                "dataset": dataset,
                "feature_type": feature_type,
                "feature": feature,
                "clade": clade,
                "n_clade": n1,
                "n_other": n2,
                "present_clade": a,
                "present_other": c,
                "prevalence_clade_pct":
                    100*a/n1,
                "prevalence_other_pct":
                    100*c/n2,
                "prevalence_difference_pp":
                    100*(a/n1-c/n2),
                "corrected_odds_ratio":
                    odds_ratio,
                "mean_density_clade":
                    x.mean(),
                "mean_density_other":
                    y.mean(),
                "median_density_clade":
                    np.median(x),
                "median_density_other":
                    np.median(y),
                "density_difference":
                    x.mean()-y.mean(),
                "cliffs_delta": delta,
                "p_fisher": p_fisher,
                "p_mannwhitney": p_mw
            })

    return pd.DataFrame(records)

results = []

for name in TYPES:

    r = test_profiles(
        profiles[name],
        primary,
        name,
        "MAG_only_41"
    )

    results.append(r)

    print(
        name,
        "comparisons:",
        len(r),
        flush=True
    )

results = pd.concat(
    results,
    ignore_index=True
)

assert not results.duplicated([
    "feature_type", "feature", "clade"
]).any()

print("PASS : WP4.02A")
print("PASS : WP4.02B")

# ============================================================
# WP4.02C - MULTIPLE TEST CORRECTION
# ============================================================

section("WP4.02C - FDR CORRECTION")

for test in [
    "fisher", "mannwhitney"
]:

    pcol = f"p_{test}"

    # FDR within each annotation family,
    # including all six clade contrasts.

    results[f"q_{test}_family"] = (
        results.groupby(
            "feature_type"
        )[pcol].transform(bh)
    )

    # More conservative correction
    # across all annotation families.

    results[f"q_{test}_global"] = bh(
        results[pcol]
    )

    assert (
        results[f"q_{test}_global"]
        .between(0, 1).all()
    )

results["prevalence_enriched"] = (
    results["q_fisher_global"].lt(0.05)
    & results["prevalence_difference_pp"].gt(0)
)

results["density_enriched"] = (
    results["q_mannwhitney_global"].lt(0.05)
    & results["cliffs_delta"].gt(0)
    & results["density_difference"].gt(0)
)

results["density_depleted"] = (
    results["q_mannwhitney_global"].lt(0.05)
    & results["cliffs_delta"].lt(0)
    & results["density_difference"].lt(0)
)

results["exploratory_candidate"] = (
    results["prevalence_enriched"]
    | results["density_enriched"]
)

# Functional descriptions

dictionary = {}

for source, feature_type in [
    ("COG24_FUNCTION", "COG_function"),
    ("KOfam", "KO"),
    ("KEGG_Module", "KEGG_module"),
    ("COG24_CATEGORY", "COG_category")
]:

    d = ann.loc[
        ann["source"].eq(source),
        ["accession", "function"]
    ].dropna().drop_duplicates()

    for row in d.itertuples(index=False):

        ids = str(row.accession).split("!!!")
        descriptions = str(row.function).split("!!!")

        if len(ids) != len(descriptions):
            continue

        for code, description in zip(
            ids, descriptions
        ):

            dictionary.setdefault(
                (feature_type, code.strip()),
                set()
            ).add(description.strip())

results["description"] = [
    " | ".join(sorted(
        dictionary.get((t, f), {f})
    ))
    for t, f in zip(
        results["feature_type"],
        results["feature"]
    )
]

export(
    results,
    "ENR_all_functional_tests.tsv"
)

for name in TYPES:

    export(
        results[
            results["feature_type"].eq(name)
        ],
        f"ENR_{name}_tests.tsv"
    )

candidates = results[
    results["exploratory_candidate"]
].copy()

export(
    candidates,
    "ENR_global_FDR_candidates.tsv"
)

summary = (
    results.groupby([
        "feature_type", "clade"
    ])
    .agg(
        comparisons=("feature", "size"),
        prevalence_enriched=(
            "prevalence_enriched", "sum"
        ),
        density_enriched=(
            "density_enriched", "sum"
        ),
        density_depleted=(
            "density_depleted", "sum"
        ),
        candidates=(
            "exploratory_candidate", "sum"
        )
    )
    .reset_index()
)

export(
    summary,
    "ENR_enrichment_summary.tsv"
)

print("Total tests per statistical method:",
      len(results))

print("Global-FDR candidate contrasts:",
      len(candidates))

print("PASS : WP4.02C")

# ============================================================
# WP4.02D/E/F - TARGETED FUNCTIONAL ANALYSIS
# ============================================================

section("WP4.02D/E/F - TARGETED FUNCTIONS")

# Separate paired BRITE annotations.

brite = ann.loc[
    ann["source"].eq("KEGG_BRITE"),
    [
        "genome_name",
        "protein_id",
        "gene_cluster_id",
        "accession",
        "function"
    ]
].copy()

for col in ["accession", "function"]:

    brite[col] = (
        brite[col].astype(str)
        .str.split("!!!")
    )

assert (
    brite["accession"].str.len()
    == brite["function"].str.len()
).all()

brite = brite.explode([
    "accession", "function"
])

brite["accession"] = (
    brite["accession"].str.strip()
)

brite["function"] = (
    brite["function"].str.strip()
)

brite = brite.drop_duplicates()

# D - Carbohydrate metabolism

carb = brite[
    brite["accession"].eq("ko00001")
    & brite["function"].str.contains(
        r"09101 Carbohydrate metabolism",
        regex=True,
        na=False
    )
].copy()

carb["target_group"] = (
    "KEGG_carbohydrate_metabolism"
)

# E - Transporters

transport = brite[
    brite["accession"].eq("ko02000")
].copy()

transport["target_group"] = (
    "KEGG_transporters"
)

# F - Peptidases

peptidases = brite[
    brite["accession"].eq("ko01002")
    & ~brite["function"].str.contains(
        r"inhibitor",
        case=False,
        regex=True,
        na=False
    )
].copy()

# The hierarchy root itself contains
# 'Peptidases and inhibitors'.
# Exclude inhibitors only BELOW the root.

pep_all = brite[
    brite["accession"].eq("ko01002")
].copy()

pep_tail = (
    pep_all["function"]
    .str.split(">>>", n=1)
    .str[-1]
)

peptidases = pep_all[
    ~pep_tail.str.contains(
        r"inhibitor",
        case=False,
        regex=True,
        na=False
    )
].copy()

peptidases["target_group"] = (
    "KEGG_peptidase_candidates"
)

# EC 3.4 enzymes are complementary
# candidates, not a MEROPS annotation.

ec_pep = brite[
    brite["accession"].eq("ko01000")
    & brite["function"].str.contains(
        r"3\.4\s+Acting on peptide bonds",
        regex=True,
        na=False
    )
].copy()

ec_pep["target_group"] = (
    "EC3_4_peptidase_candidates"
)

# COG G as a complementary broad category.

cog_g = pd.read_csv(
    ROOT /
    "FUNC_COG_category_protein_associations.tsv",
    sep="\t"
)

cog_g = cog_g[
    cog_g["feature"].eq("G")
].copy()

cog_g["target_group"] = "COG_G"

target = pd.concat(
    [
        carb,
        transport,
        peptidases,
        ec_pep,
        cog_g
    ],
    ignore_index=True,
    sort=False
)

assert len(carb) > 0
assert len(transport) > 0
assert len(peptidases) > 0

export(
    target,
    "ENR_targeted_annotation_evidence.tsv"
)

# One protein counted once per target group.

pairs = target[[
    "genome_name",
    "protein_id",
    "target_group"
]].drop_duplicates()

export(
    pairs,
    "ENR_targeted_protein_associations.tsv"
)

def make_profile(pairs):

    counts = (
        pairs.groupby([
            "genome_name",
            "target_group"
        ])["protein_id"]
        .nunique()
    )

    index = pd.MultiIndex.from_product(
        [
            meta["genome_name"],
            sorted(
                pairs["target_group"].unique()
            )
        ],
        names=[
            "genome_name",
            "target_group"
        ]
    )

    d = (
        counts.reindex(
            index,
            fill_value=0
        )
        .rename("protein_count")
        .reset_index()
        .merge(
            meta,
            on="genome_name",
            validate="many_to_one"
        )
        .rename(columns={
            "target_group": "feature"
        })
    )

    d["per_Mbp"] = (
        d["protein_count"]
        / d["genome_size_Mbp"]
    )

    d["per_1000_proteins"] = (
        1000*d["protein_count"]
        / d["total_proteins"]
    )

    assert (
        d["protein_count"]
        <= d["total_proteins"]
    ).all()

    return d

target_profile = make_profile(pairs)

export(
    target_profile,
    "ENR_targeted_genome_profiles.tsv"
)

# Distinct peptidase families in BRITE.

peptidases["family"] = (
    peptidases["function"]
    .str.extract(
        r"(Family\s+[A-Z]\d+[A-Z]?)",
        expand=False
    )
)

pep_families = peptidases.dropna(
    subset=["family"]
)[[
    "genome_name",
    "protein_id",
    "family"
]].drop_duplicates()

export(
    pep_families,
    "ENR_BRITE_peptidase_families.tsv"
)

# Distinct transporter subgroups.

transport["subgroup"] = (
    transport["function"]
    .str.split(">>>")
    .map(
        lambda x:
        " > ".join(x[1:3])
    )
)

export(
    transport[[
        "genome_name",
        "protein_id",
        "subgroup"
    ]].drop_duplicates(),
    "ENR_transporter_subgroups.tsv"
)

# Carbohydrate pathway associations.

carb["pathway"] = (
    carb["function"]
    .str.extract(
        r"\[PATH:(ko\d{5})\]",
        expand=False
    )
)

export(
    carb[[
        "genome_name",
        "protein_id",
        "pathway",
        "function"
    ]].dropna(
        subset=["pathway"]
    ).drop_duplicates(),
    "ENR_carbohydrate_pathways.tsv"
)

print(
    pairs.groupby(
        "target_group"
    )["protein_id"]
    .nunique()
    .to_string()
)

print("PASS : WP4.02D")
print("PASS : WP4.02E")
print("PASS : WP4.02F")

# ============================================================
# WP4.02G - QUALITY SENSITIVITY
# ============================================================

section("WP4.02G - QUALITY SENSITIVITY")

datasets = {
    "MAG_only_41": primary,

    "MAG_filtered_36": primary[
        primary["pass_filtered"]
    ],

    "MAG_strict_20": primary[
        primary["pass_strict"]
    ],

    "Assigned_44": meta[
        meta["clade"].isin(CLADES)
    ]
}

assert [
    len(x) for x in datasets.values()
] == [41, 36, 20, 44]

target_summary = []
target_tests = []

for dataset, selected in datasets.items():

    d = target_profile[
        target_profile["genome_name"].isin(
            selected["genome_name"]
        )
    ]

    s = (
        d.groupby([
            "clade", "feature"
        ])
        .agg(
            genomes=(
                "genome_name", "nunique"
            ),
            mean_count=(
                "protein_count", "mean"
            ),
            mean_per_Mbp=(
                "per_Mbp", "mean"
            ),
            median_per_Mbp=(
                "per_Mbp", "median"
            ),
            sd_per_Mbp=(
                "per_Mbp", "std"
            ),
            mean_per_1000=(
                "per_1000_proteins", "mean"
            )
        )
        .reset_index()
    )

    s.insert(0, "dataset", dataset)

    target_summary.append(s)

    r = test_profiles(
        target_profile,
        selected,
        "targeted_function",
        dataset
    )

    target_tests.append(r)

target_summary = pd.concat(
    target_summary,
    ignore_index=True
)

target_tests = pd.concat(
    target_tests,
    ignore_index=True
)

for test in [
    "fisher", "mannwhitney"
]:

    target_tests[f"q_{test}"] = (
        target_tests.groupby(
            "dataset"
        )[f"p_{test}"].transform(bh)
    )

export(
    target_summary,
    "ENR_targeted_clade_summary.tsv"
)

export(
    target_tests,
    "ENR_targeted_statistical_tests.tsv"
)

# Re-evaluate the primary candidates
# using the same functional definitions.

sensitivity = []

for dataset, selected in datasets.items():

    if dataset == "MAG_only_41":
        continue

    for name in TYPES:

        c = candidates[
            candidates["feature_type"].eq(name)
        ]

        if c.empty:
            continue

        r = test_profiles(
            profiles[name],
            selected,
            name,
            dataset,
            allowed=set(c["feature"])
        )

        if r.empty:
            continue

        r = r.merge(
            c[[
                "feature",
                "clade",
                "prevalence_difference_pp",
                "cliffs_delta",
                "density_difference"
            ]],
            on=["feature", "clade"],
            suffixes=("", "_primary"),
            validate="one_to_one"
        )

        r["same_prevalence_direction"] = (
            np.sign(
                r["prevalence_difference_pp"]
            )
            == np.sign(
                r["prevalence_difference_pp_primary"]
            )
        )

        r["same_density_direction"] = (
            np.sign(r["cliffs_delta"])
            == np.sign(
                r["cliffs_delta_primary"]
            )
        ) & (
            np.sign(r["density_difference"])
            == np.sign(
                r["density_difference_primary"]
            )
        )

        sensitivity.append(r)

if sensitivity:

    sensitivity = pd.concat(
        sensitivity,
        ignore_index=True
    )

else:

    sensitivity = pd.DataFrame(
        columns=[
            "dataset",
            "feature_type",
            "feature",
            "clade",
            "same_prevalence_direction",
            "same_density_direction"
        ]
    )

export(
    sensitivity,
    "ENR_candidate_quality_sensitivity.tsv"
)

print("\nPRIMARY TARGETED FUNCTIONAL RESULTS")

print(
    target_summary[
        target_summary["dataset"]
        .eq("MAG_only_41")
    ][[
        "clade",
        "feature",
        "genomes",
        "mean_count",
        "mean_per_Mbp",
        "mean_per_1000"
    ]].round(3).to_string(index=False)
)

print("PASS : WP4.02G")

# ============================================================
# WP4.02H - SCIENTIFIC FIGURES
# ============================================================

section("WP4.02H - FIGURES")

# ENR01 - Enrichment overview

matrix = (
    summary.pivot(
        index="feature_type",
        columns="clade",
        values="candidates"
    )
    .reindex(
        index=TYPES,
        columns=CLADES
    )
    .fillna(0)
)

fig, ax = plt.subplots(
    figsize=(10, 6)
)

im = ax.imshow(
    matrix,
    aspect="auto",
    cmap="Blues"
)

ax.set_xticks(range(6))
ax.set_xticklabels(CLADES)

ax.set_yticks(range(len(matrix)))
ax.set_yticklabels(matrix.index)

for i in range(len(matrix)):

    for j in range(6):

        ax.text(
            j, i,
            str(int(matrix.iloc[i, j])),
            ha="center",
            va="center",
            fontsize=8,
            color=(
                "white"
                if matrix.iloc[i, j]
                > matrix.to_numpy().max()*0.6
                else "black"
            )
        )

fig.colorbar(
    im, ax=ax,
    label="Global-FDR candidate contrasts"
)

fig.tight_layout()

save(
    fig,
    "ENR01_enrichment_overview"
)

# ENR02 - COG category effect sizes

d = results[
    results["feature_type"].eq(
        "COG_category"
    )
]

matrix = d.pivot(
    index="feature",
    columns="clade",
    values="cliffs_delta"
).reindex(columns=CLADES)

fig, ax = plt.subplots(
    figsize=(9, 9)
)

im = ax.imshow(
    matrix,
    aspect="auto",
    cmap="RdBu_r",
    vmin=-1,
    vmax=1
)

ax.set_xticks(range(6))
ax.set_xticklabels(CLADES)

ax.set_yticks(range(len(matrix)))
ax.set_yticklabels(matrix.index)

fig.colorbar(
    im, ax=ax,
    label="Cliff's delta"
)

fig.tight_layout()

save(
    fig,
    "ENR02_COG_effect_sizes"
)

# ENR03 - KO density differences

fig, axes = plt.subplots(
    2, 3,
    figsize=(13, 8)
)

for ax, clade, color in zip(
    axes.flat,
    CLADES,
    COLORS
):

    d = results[
        results["feature_type"].eq("KO")
        & results["clade"].eq(clade)
    ]

    y = -np.log10(
        d["q_mannwhitney_global"]
        .clip(lower=1e-300)
    )

    ax.scatter(
        d["cliffs_delta"],
        y,
        s=7,
        color="#BBBBBB",
        alpha=0.6
    )

    sig = d[
        d["q_mannwhitney_global"].lt(0.05)
    ]

    ax.scatter(
        sig["cliffs_delta"],
        -np.log10(
            sig["q_mannwhitney_global"]
            .clip(lower=1e-300)
        ),
        s=12,
        color=color
    )

    ax.axhline(
        -np.log10(0.05),
        linestyle="--",
        color="#555555",
        linewidth=0.8
    )

    ax.axvline(
        0,
        color="#888888",
        linewidth=0.6
    )

    ax.set_title(clade)
    ax.set_xlabel("Cliff's delta")
    ax.set_ylabel("-log10 global FDR")

fig.tight_layout()

save(
    fig,
    "ENR03_KO_density_enrichment"
)

# ENR04 - Targeted nutrient functions

targets = [
    "KEGG_carbohydrate_metabolism",
    "KEGG_transporters",
    "KEGG_peptidase_candidates",
    "EC3_4_peptidase_candidates"
]

fig, axes = plt.subplots(
    2, 2,
    figsize=(12, 9)
)

for ax, feature in zip(
    axes.flat, targets
):

    d = target_profile[
        target_profile["is_MAG"]
        & target_profile["feature"].eq(feature)
    ]

    values = [
        d.loc[
            d["clade"].eq(c),
            "per_Mbp"
        ].to_numpy()
        for c in CLADES
    ]

    bp = ax.boxplot(
        values,
        labels=CLADES,
        patch_artist=True,
        showfliers=False
    )

    for patch, color in zip(
        bp["boxes"], COLORS
    ):
        patch.set_facecolor(color)

    for i, v in enumerate(values):

        ax.scatter(
            np.full(len(v), i+1),
            v,
            color="#333333",
            s=14,
            alpha=0.7
        )

    ax.set_title(
        feature.replace("_", " ")
    )

    ax.set_ylabel("Proteins per Mbp")

fig.tight_layout()

save(
    fig,
    "ENR04_targeted_nutrient_functions"
)

# ENR05 - Peptidase family distribution

if not pep_families.empty:

    pp = pep_families.merge(
        primary[[
            "genome_name",
            "clade",
            "genome_size_Mbp"
        ]],
        on="genome_name",
        how="inner"
    )

    counts = pp.groupby([
        "family", "genome_name"
    ])["protein_id"].nunique()

    index = pd.MultiIndex.from_product(
        [
            sorted(pp["family"].unique()),
            primary["genome_name"]
        ],
        names=["family", "genome_name"]
    )

    pp = (
        counts.reindex(
            index,
            fill_value=0
        )
        .rename("count")
        .reset_index()
        .merge(
            primary[[
                "genome_name",
                "clade",
                "genome_size_Mbp"
            ]],
            on="genome_name"
        )
    )

    pp["density"] = (
        pp["count"]
        / pp["genome_size_Mbp"]
    )

    matrix = pp.pivot_table(
        index="family",
        columns="clade",
        values="density",
        aggfunc="mean"
    ).reindex(columns=CLADES)

    export(
        matrix.reset_index(),
        "ENR_peptidase_family_density.tsv"
    )

    order = (
        matrix.mean(axis=1)
        .nlargest(25)
        .index
    )

    matrix = matrix.loc[order]

    fig, ax = plt.subplots(
        figsize=(9, max(5, len(matrix)*0.35))
    )

    im = ax.imshow(
        matrix,
        cmap="viridis",
        aspect="auto"
    )

    ax.set_xticks(range(6))
    ax.set_xticklabels(CLADES)

    ax.set_yticks(range(len(matrix)))
    ax.set_yticklabels(matrix.index)

    fig.colorbar(
        im, ax=ax,
        label="Mean proteins per Mbp"
    )

    fig.tight_layout()

    save(
        fig,
        "ENR05_BRITE_peptidase_families"
    )

else:

    print(
        "WARNING: No explicit BRITE family labels."
    )

# ENR06 - Quality sensitivity

fig, axes = plt.subplots(
    2, 2,
    figsize=(12, 9)
)

for ax, feature in zip(
    axes.flat, targets
):

    for dataset, marker in [
        ("MAG_only_41", "o"),
        ("MAG_filtered_36", "s"),
        ("MAG_strict_20", "^")
    ]:

        d = target_summary[
            target_summary["dataset"].eq(dataset)
            & target_summary["feature"].eq(feature)
        ].set_index("clade").reindex(CLADES)

        ax.plot(
            CLADES,
            d["mean_per_Mbp"],
            marker=marker,
            label=dataset
        )

    ax.set_title(
        feature.replace("_", " ")
    )

    ax.set_ylabel(
        "Mean proteins per Mbp"
    )

axes[-1, -1].legend(fontsize=8)

fig.tight_layout()

save(
    fig,
    "ENR06_quality_sensitivity"
)

# ============================================================
# FINAL VALIDATION
# ============================================================

section("FINAL WP4.02 AUDIT")

for path in paths:

    assert (
        checksum(path)
        == hashes[str(path)]
    ), f"Input modified: {path}"

assert results["cliffs_delta"].between(
    -1, 1
).all()

assert results[
    "prevalence_difference_pp"
].between(-100, 100).all()

assert len(target_profile) == (
    48 * pairs["target_group"].nunique()
)

assert (
    target_profile["protein_count"].sum()
    == len(pairs)
)

for path in EXPORTS:
    assert path.stat().st_size > 0

for name in FIGURES:

    for fmt in ["PDF", "SVG", "PNG"]:

        assert (
            FIG / fmt /
            f"{name}.{fmt.lower()}"
        ).stat().st_size > 0

print("Original input files unchanged: PASS")

print("\n========== ENRICHMENT SUMMARY ==========")

print(
    summary.groupby("clade")[[
        "comparisons",
        "prevalence_enriched",
        "density_enriched",
        "density_depleted",
        "candidates"
    ]].sum().to_string()
)

print("\n========== FINAL SUMMARY ==========")

print("Primary MAGs:", len(primary))
print("Functional profile types:", len(TYPES))
print("Functional contrasts:", len(results))
print("Statistical tests:", 2*len(results))
print("Global-FDR candidate contrasts:",
      len(candidates))

print("Targeted functional groups:",
      pairs["target_group"].nunique())

print("BRITE peptidase families:",
      pep_families["family"].nunique())

print("TSV files:", len(EXPORTS))
print("Scientific figures:", len(FIGURES))
print("Graphic files:", len(FIGURES)*3)

print(
    "Execution time:",
    round(time.time()-START, 2),
    "seconds"
)

print("Statistical interpretation: EXPLORATORY")
print("Phylogenetic correction: NOT PERFORMED")
print("MEROPS annotation: NOT PERFORMED")
print("Module completeness: NOT ESTIMATED")
print("Visual inspection: PENDING")

for stage in "ABCDEFGH":
    print(f"WP4.02{stage}: PASS")

print("\nPASS : WP4.02 COMPLETE")

