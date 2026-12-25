from pathlib import Path
import hashlib
import time
import itertools

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

START = time.time()

ROOT = Path("09_cazymes")
SRC = ROOT / "WP5_03_HMM_classification"

OUT = ROOT / "WP5_04_08_analysis"
OUT.mkdir(parents=True, exist_ok=True)

FIG = Path("13_figures/WP5_CAZymes")

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]
CLASSES = ["GH", "PL", "CE", "GT", "CBM", "AA"]

COLORS = dict(zip(
    CLADES,
    ["#4477AA", "#66CCEE", "#228833",
     "#CCBB44", "#EE6677", "#AA3377"]
))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "axes.spines.top": False,
    "axes.spines.right": False
})

EXPORTS = []
FIGURES = []

def save(df, name):
    path = OUT / name
    df.to_csv(path, sep="\t", index=False)
    EXPORTS.append(path)
    print(f"EXPORT: {name} | {len(df)} rows")

def figure(fig, name):
    fig.tight_layout()
    for fmt in ["PDF", "SVG", "PNG"]:
        path = FIG / fmt / f"{name}.{fmt.lower()}"
        fig.savefig(path, dpi=600, bbox_inches="tight")
    plt.close(fig)
    FIGURES.append(name)
    print("FIGURE:", name)

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def boolcol(s):
    v = s.astype(str).str.strip().str.lower()
    d = {
        "true": True, "false": False,
        "1": True, "0": False,
        "1.0": True, "0.0": False,
        "yes": True, "no": False
    }
    assert v.isin(d).all(), "Invalid Boolean metadata"
    return v.map(d)

def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    result = np.empty(n)
    result[order] = np.minimum(q, 1)
    return result

print("=" * 60)
print("WP5.04 - INPUT VALIDATION")
print("=" * 60)

META = Path(
    "08_functional_annotation/WP4_01_profiles/"
    "FUNC_genome_metadata.tsv"
)

MASTER = Path(
    "07_pangenome/final_exports/tables/"
    "PAN_final_cluster_master.tsv"
)

ROBUST = Path(
    "07_pangenome/statistics/clade_specific/"
    "PAN_clade_robust_candidates.tsv"
)

INPUTS = [
    SRC / "CAZY_primary_HMM_associations.tsv",
    SRC / "CAZY_concordant_family_associations.tsv",
    SRC / "CAZY_all_family_associations.tsv",
    SRC / "CAZY_substrate_predictions.tsv",
    META, MASTER, ROBUST
]

hashes = {str(p): sha(p) for p in INPUTS}

meta = pd.read_csv(META, sep="\t")

primary = pd.read_csv(INPUTS[0], sep="\t")
concordant = pd.read_csv(INPUTS[1], sep="\t")
all_candidates = pd.read_csv(INPUTS[2], sep="\t")
substrates = pd.read_csv(INPUTS[3], sep="\t")

master = pd.read_csv(MASTER, sep="\t")
robust = pd.read_csv(ROBUST, sep="\t")

assert len(meta) == 48
assert meta.genome_name.is_unique
assert primary.protein_id.nunique() == 3688
assert primary.family.nunique() == 138
assert concordant.protein_id.nunique() == 3291
assert all_candidates.protein_id.nunique() == 4261

assert len(master) == 9312

for table in [primary, concordant, all_candidates]:
    assert not table.duplicated(
        ["protein_id", "family"]
    ).any()
    assert set(table.genome_name).issubset(
        set(meta.genome_name)
    )

for col in ["is_MAG", "pass_filtered", "pass_strict"]:
    meta[col] = boolcol(meta[col])

assert meta.genome_size_Mbp.gt(0).all()
assert meta.total_proteins.gt(0).all()

assigned = meta.clade.isin(CLADES)

DATASETS = {
    "Global_48": meta,
    "Assigned_44": meta[assigned],
    "MAG_41": meta[assigned & meta.is_MAG],
    "MAG_filtered_36": meta[
        assigned & meta.is_MAG & meta.pass_filtered
    ],
    "MAG_strict_20": meta[
        assigned & meta.is_MAG & meta.pass_strict
    ],
    "Filtered_43": meta[meta.pass_filtered],
    "Strict_27": meta[meta.pass_strict]
}

for name, data in DATASETS.items():
    expected = int(name.rsplit("_", 1)[1])
    assert len(data) == expected, name

EVIDENCE = {
    "Primary_HMM": primary,
    "Concordant": concordant,
    "All_candidates": all_candidates
}

print("PASS: INPUT VALIDATION")

# ======================================================
# WP5.04 - CAZyme profiles
# ======================================================

print("=" * 60)
print("WP5.04 - DENSITY AND DIVERSITY")
print("=" * 60)

profiles = []
family_profiles = []
richness_rows = []

for evidence, table in EVIDENCE.items():

    features = {
        "All_CAZymes": table,
        "GH_PL_CE": table[
            table.CAZyme_class.isin(["GH", "PL", "CE"])
        ]
    }

    for cls in CLASSES:
        features[cls] = table[
            table.CAZyme_class.eq(cls)
        ]

    for feature, sub in features.items():

        counts = sub.groupby(
            "genome_name"
        ).protein_id.nunique()

        d = meta.copy()

        d["protein_count"] = (
            d.genome_name.map(counts).fillna(0).astype(int)
        )

        d["feature"] = feature
        d["evidence"] = evidence

        d["per_Mbp"] = (
            d.protein_count / d.genome_size_Mbp
        )

        d["per_1000_proteins"] = (
            1000 * d.protein_count / d.total_proteins
        )

        profiles.append(d)

    families = sorted(table.family.unique())

    counts = (
        table.groupby(["genome_name", "family"])
        .protein_id.nunique()
        .rename("protein_count")
    )

    idx = pd.MultiIndex.from_product(
        [meta.genome_name, families],
        names=["genome_name", "family"]
    )

    fp = counts.reindex(
        idx, fill_value=0
    ).reset_index()

    fp = fp.merge(
        meta, on="genome_name", validate="many_to_one"
    )

    fp["evidence"] = evidence
    fp["present"] = fp.protein_count.gt(0)

    fp["per_Mbp"] = (
        fp.protein_count / fp.genome_size_Mbp
    )

    fp["per_1000_proteins"] = (
        1000 * fp.protein_count / fp.total_proteins
    )

    family_profiles.append(fp)

    for genome, sub in fp.groupby("genome_name"):

        x = sub.protein_count.to_numpy()
        x = x[x > 0]

        p = x / x.sum() if len(x) else np.array([])

        shannon = (
            -np.sum(p * np.log(p)) if len(p) else 0
        )

        richness_rows.append({
            "genome_name": genome,
            "evidence": evidence,
            "family_richness": len(x),
            "shannon": shannon,
            "simpson": 1 - np.sum(p ** 2) if len(p) else 0
        })

profiles = pd.concat(profiles, ignore_index=True)
family_profiles = pd.concat(
    family_profiles, ignore_index=True
)

richness = pd.DataFrame(richness_rows).merge(
    meta, on="genome_name", validate="many_to_one"
)

save(profiles, "CAZY_class_genome_profiles.tsv")
save(family_profiles, "CAZY_family_genome_profiles.tsv")
save(richness, "CAZY_genome_diversity.tsv")

summaries = []
family_summaries = []

for dataset, genomes in DATASETS.items():

    ids = set(genomes.genome_name)

    for source, target, feature in [
        (profiles, summaries, "feature"),
        (family_profiles, family_summaries, "family")
    ]:

        sub = source[
            source.genome_name.isin(ids)
            & source.clade.isin(CLADES)
        ]

        summary = (
            sub.groupby(["evidence", "clade", feature])
            .agg(
                genomes=("genome_name", "nunique"),
                genomes_present=(
                    "protein_count", lambda x: (x > 0).sum()
                ),
                mean_count=("protein_count", "mean"),
                mean_per_Mbp=("per_Mbp", "mean"),
                median_per_Mbp=("per_Mbp", "median"),
                sd_per_Mbp=("per_Mbp", "std"),
                mean_per_1000=("per_1000_proteins", "mean")
            )
            .reset_index()
        )

        summary["prevalence_pct"] = (
            100 * summary.genomes_present / summary.genomes
        )

        summary["dataset"] = dataset
        target.append(summary)

class_summary = pd.concat(summaries, ignore_index=True)

family_summary = pd.concat(
    family_summaries, ignore_index=True
)

save(class_summary, "CAZY_class_clade_summary.tsv")
save(family_summary, "CAZY_family_clade_summary.tsv")

print("PASS: WP5.04")

# ======================================================
# WP5.05 - Statistical enrichment
# ======================================================

print("=" * 60)
print("WP5.05 - STATISTICAL ENRICHMENT")
print("=" * 60)

def test_features(data, feature_col, dataset, evidence):

    genomes = DATASETS[dataset]

    d = data[
        data.genome_name.isin(genomes.genome_name)
        & data.clade.isin(CLADES)
        & data.evidence.eq(evidence)
    ]

    rows = []

    for feature, sub in d.groupby(feature_col):

        if sub.protein_count.gt(0).sum() < 2:
            continue

        for clade in CLADES:

            a = sub[sub.clade.eq(clade)]
            b = sub[~sub.clade.eq(clade)]

            n1, n2 = len(a), len(b)

            if n1 < 2 or n2 < 2:
                continue

            a1 = int(a.protein_count.gt(0).sum())
            b1 = int(b.protein_count.gt(0).sum())

            _, pf = fisher_exact([
                [a1, n1-a1],
                [b1, n2-b1]
            ], alternative="two-sided")

            odds = (
                (a1+0.5)*(n2-b1+0.5)
                / ((n1-a1+0.5)*(b1+0.5))
            )

            x = a.per_Mbp.to_numpy()
            y = b.per_Mbp.to_numpy()

            u, pm = mannwhitneyu(
                x, y,
                alternative="two-sided",
                method="asymptotic"
            )

            rows.append({
                "dataset": dataset,
                "evidence": evidence,
                "feature": feature,
                "clade": clade,
                "n_clade": n1,
                "n_other": n2,
                "present_clade": a1,
                "present_other": b1,
                "prevalence_clade": a1/n1,
                "prevalence_other": b1/n2,
                "prevalence_difference": a1/n1-b1/n2,
                "odds_ratio_corrected": odds,
                "mean_density_clade": x.mean(),
                "mean_density_other": y.mean(),
                "density_difference": x.mean()-y.mean(),
                "cliff_delta": 2*u/(n1*n2)-1,
                "p_fisher": pf,
                "p_mannwhitney": pm
            })

    result = pd.DataFrame(rows)

    if result.empty:
        return result

    result["q_fisher"] = bh(result.p_fisher)
    result["q_mannwhitney"] = bh(
        result.p_mannwhitney
    )

    result["prevalence_enriched"] = (
        result.q_fisher.lt(0.05)
        & result.prevalence_difference.gt(0)
    )

    result["density_enriched"] = (
        result.q_mannwhitney.lt(0.05)
        & result.cliff_delta.gt(0)
        & result.density_difference.gt(0)
    )

    result["density_depleted"] = (
        result.q_mannwhitney.lt(0.05)
        & result.cliff_delta.lt(0)
        & result.density_difference.lt(0)
    )

    return result

class_tests = []
family_tests = []

for dataset in [
    "MAG_41",
    "MAG_filtered_36",
    "MAG_strict_20",
    "Assigned_44"
]:

    for evidence in EVIDENCE:

        class_tests.append(
            test_features(
                profiles, "feature", dataset, evidence
            )
        )

        family_tests.append(
            test_features(
                family_profiles, "family",
                dataset, evidence
            )
        )

class_tests = pd.concat(class_tests, ignore_index=True)
family_tests = pd.concat(family_tests, ignore_index=True)

save(class_tests, "CAZY_class_statistical_tests.tsv")
save(family_tests, "CAZY_family_statistical_tests.tsv")

main_tests = family_tests[
    family_tests.dataset.eq("MAG_41")
    & family_tests.evidence.eq("Primary_HMM")
].copy()

enriched = main_tests[
    main_tests.prevalence_enriched
    | main_tests.density_enriched
].copy()

save(enriched, "CAZY_primary_enriched_families.tsv")

print("Primary family contrasts:", len(main_tests))
print("Enriched contrasts:", len(enriched))

print("PASS: WP5.05")

# ======================================================
# WP5.06 - Pangenome integration
# ======================================================

print("=" * 60)
print("WP5.06 - PANGENOME AND SENSITIVITY")
print("=" * 60)

assert "gene_cluster_id" in primary.columns
assert "gene_cluster_id" in master.columns
assert "gene_cluster_id" in robust.columns
assert "clade" in robust.columns

assert master.gene_cluster_id.is_unique

clustered = primary[
    primary.gene_cluster_id.notna()
    & primary.gene_cluster_id.astype(str).isin(
        master.gene_cluster_id.astype(str)
    )
].copy()

cluster_assoc = (
    clustered.groupby([
        "gene_cluster_id", "family", "CAZyme_class"
    ])
    .agg(
        supporting_proteins=("protein_id", "nunique"),
        supporting_genomes=("genome_name", "nunique")
    )
    .reset_index()
)

cluster_assoc = cluster_assoc.merge(
    master,
    on="gene_cluster_id",
    validate="many_to_one"
)

save(
    cluster_assoc,
    "CAZY_pangenome_cluster_associations.tsv"
)

robust_cazy = robust.merge(
    cluster_assoc,
    on="gene_cluster_id",
    how="inner",
    suffixes=("", "_master")
)

save(
    robust_cazy,
    "CAZY_robust_clade_cluster_associations.tsv"
)

robust_summary = (
    robust_cazy.groupby(["clade", "CAZyme_class"])
    .agg(
        clusters=("gene_cluster_id", "nunique"),
        families=("family", "nunique")
    )
    .reset_index()
)

save(
    robust_summary,
    "CAZY_robust_clade_cluster_summary.tsv"
)

keys = enriched[["clade", "feature"]].drop_duplicates()

sensitivity = family_tests.merge(
    keys,
    on=["clade", "feature"],
    how="inner",
    validate="many_to_one"
)

save(
    sensitivity,
    "CAZY_enrichment_sensitivity.tsv"
)

print("CAZyme-associated clusters:",
      cluster_assoc.gene_cluster_id.nunique())

print("Robust CAZyme-associated clusters:",
      robust_cazy.gene_cluster_id.nunique())

print("PASS: WP5.06")

# ======================================================
# WP5.07 - Literature comparison
# ======================================================

print("=" * 60)
print("WP5.07 - LITERATURE COMPARISON")
print("=" * 60)

# Literature expectations used as targeted comparisons.
# Family presence alone cannot establish substrate use.

TARGETS = {
    "Laminarin_related": [
        "GH3", "GH5", "GH16", "GH17", "GH30"
    ],
    "Alpha_glucan_related": [
        "GH13", "GH31", "GH65"
    ],
    "Mannan_related": [
        "GH92", "GH130", "GH99"
    ],
    "Xylan_related": [
        "GH10"
    ],
    "GH128_related": [
        "GH128"
    ],
    "GH2_related": [
        "GH2"
    ]
}

target_rows = []

for target, families in TARGETS.items():

    d = primary[primary.family.isin(families)]

    counts = d.groupby(
        "genome_name"
    ).protein_id.nunique()

    for _, genome in meta.iterrows():

        count = int(counts.get(genome.genome_name, 0))

        target_rows.append({
            "target": target,
            "target_families": ";".join(families),
            "genome_name": genome.genome_name,
            "clade": genome.clade,
            "is_MAG": genome.is_MAG,
            "protein_count": count,
            "per_Mbp": count/genome.genome_size_Mbp
        })

target_profiles = pd.DataFrame(target_rows)

save(
    target_profiles,
    "CAZY_literature_target_profiles.tsv"
)

target_summary = (
    target_profiles[
        target_profiles.is_MAG
        & target_profiles.clade.isin(CLADES)
    ]
    .groupby(["target", "clade"])
    .agg(
        genomes=("genome_name", "nunique"),
        genomes_present=(
            "protein_count", lambda x: (x > 0).sum()
        ),
        mean_per_Mbp=("per_Mbp", "mean"),
        mean_count=("protein_count", "mean")
    )
    .reset_index()
)

save(
    target_summary,
    "CAZY_literature_target_summary.tsv"
)

# Targeted family-level comparisons for Avci et al.
# These are literature-guided, not independent validation.

expectations = [
    ("1-a", "GH92"),
    ("1-a", "GH2"),
    ("3-a", "GH92"),
    ("3-b", "GH10"),
    ("3-b", "GH128")
]

expected = pd.DataFrame(
    expectations, columns=["clade", "family"]
)

comparison = expected.merge(
    family_summary[
        family_summary.dataset.eq("MAG_41")
        & family_summary.evidence.eq("Primary_HMM")
    ],
    on=["clade", "family"],
    how="left"
)

comparison = comparison.merge(
    main_tests[[
        "clade", "feature",
        "cliff_delta",
        "q_fisher",
        "q_mannwhitney",
        "density_enriched",
        "prevalence_enriched"
    ]],
    left_on=["clade", "family"],
    right_on=["clade", "feature"],
    how="left"
)

save(
    comparison,
    "CAZY_Avci2020_targeted_comparison.tsv"
)

print("PASS: WP5.07")

# ======================================================
# WP5.08 - Scientific figures
# ======================================================

print("=" * 60)
print("WP5.08 - FIGURES AND FINAL AUDIT")
print("=" * 60)

mag_ids = set(DATASETS["MAG_41"].genome_name)

p = profiles[
    profiles.genome_name.isin(mag_ids)
    & profiles.evidence.eq("Primary_HMM")
]

def clade_boxplot(ax, data, column, ylabel):

    values = [
        data.loc[data.clade.eq(c), column].to_numpy()
        for c in CLADES
    ]

    bp = ax.boxplot(
        values,
        labels=CLADES,
        patch_artist=True,
        showfliers=False
    )

    rng = np.random.default_rng(42)

    for i, (box, c, vals) in enumerate(
        zip(bp["boxes"], CLADES, values), 1
    ):
        box.set_facecolor(COLORS[c])
        box.set_alpha(0.55)

        ax.scatter(
            i+rng.uniform(-0.09, 0.09, len(vals)),
            vals, s=17,
            color=COLORS[c],
            edgecolor="black",
            linewidth=0.3,
            zorder=3
        )

    ax.set_xlabel("Polaribacter clade")
    ax.set_ylabel(ylabel)

# Figure 1: total CAZyme density

fig, ax = plt.subplots(figsize=(7, 5))

clade_boxplot(
    ax,
    p[p.feature.eq("All_CAZymes")],
    "per_Mbp",
    "CAZyme proteins per Mbp"
)

figure(fig, "WP5_F01_total_CAZyme_density")

# Figure 2: degradative CAZyme density

fig, ax = plt.subplots(figsize=(7, 5))

clade_boxplot(
    ax,
    p[p.feature.eq("GH_PL_CE")],
    "per_Mbp",
    "GH + PL + CE proteins per Mbp"
)

figure(fig, "WP5_F02_degradative_CAZyme_density")

# Figure 3: class composition

s = class_summary[
    class_summary.dataset.eq("MAG_41")
    & class_summary.evidence.eq("Primary_HMM")
    & class_summary.feature.isin(CLASSES)
]

mat = s.pivot(
    index="feature", columns="clade",
    values="mean_per_Mbp"
).reindex(index=CLASSES, columns=CLADES)

fig, ax = plt.subplots(figsize=(8, 5))

im = ax.imshow(mat, aspect="auto", cmap="viridis")

ax.set_xticks(range(len(CLADES)))
ax.set_xticklabels(CLADES)

ax.set_yticks(range(len(CLASSES)))
ax.set_yticklabels(CLASSES)

for i in range(len(CLASSES)):
    for j in range(len(CLADES)):
        value = mat.iloc[i, j]
        if np.isfinite(value):
            ax.text(
                j, i, f"{value:.1f}",
                ha="center", va="center",
                color="white" if value < mat.max().max()/2
                else "black",
                fontsize=8
            )

fig.colorbar(im, ax=ax, label="Mean proteins per Mbp")

figure(fig, "WP5_F03_CAZyme_class_heatmap")

# Figure 4: family richness

r = richness[
    richness.genome_name.isin(mag_ids)
    & richness.evidence.eq("Primary_HMM")
]

fig, ax = plt.subplots(figsize=(7, 5))

clade_boxplot(
    ax, r, "family_richness",
    "Number of CAZyme families"
)

figure(fig, "WP5_F04_family_richness")

# Figure 5: Shannon diversity

fig, ax = plt.subplots(figsize=(7, 5))

clade_boxplot(
    ax, r, "shannon",
    "Shannon diversity of CAZyme families"
)

figure(fig, "WP5_F05_family_Shannon_diversity")

# Figure 6: variable families

fs = family_summary[
    family_summary.dataset.eq("MAG_41")
    & family_summary.evidence.eq("Primary_HMM")
]

fm = fs.pivot(
    index="family", columns="clade",
    values="mean_per_Mbp"
).reindex(columns=CLADES).fillna(0)

top = fm.var(axis=1).nlargest(35).index
fm = fm.loc[top]

fig, ax = plt.subplots(figsize=(8, 12))

im = ax.imshow(fm, aspect="auto", cmap="viridis")

ax.set_xticks(range(len(CLADES)))
ax.set_xticklabels(CLADES)

ax.set_yticks(range(len(fm)))
ax.set_yticklabels(fm.index, fontsize=8)

fig.colorbar(im, ax=ax, label="Mean proteins per Mbp")

figure(fig, "WP5_F06_variable_CAZyme_families")

# Figure 7: significant enrichment

if len(enriched):

    em = enriched.pivot(
        index="feature",
        columns="clade",
        values="cliff_delta"
    ).reindex(columns=CLADES)

    order = em.abs().max(axis=1).nlargest(40).index
    em = em.loc[order]

    fig, ax = plt.subplots(
        figsize=(8, max(4, len(em)*0.28))
    )

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#eeeeee")

    im = ax.imshow(
        np.ma.masked_invalid(em.to_numpy()),
        aspect="auto",
        cmap=cmap,
        vmin=-1, vmax=1
    )

    ax.set_xticks(range(len(CLADES)))
    ax.set_xticklabels(CLADES)

    ax.set_yticks(range(len(em)))
    ax.set_yticklabels(em.index, fontsize=8)

    fig.colorbar(im, ax=ax, label="Cliff's delta")

    figure(fig, "WP5_F07_enriched_CAZyme_families")

# Figure 8: literature-guided family groups

tm = target_summary.pivot(
    index="target",
    columns="clade",
    values="mean_per_Mbp"
).reindex(columns=CLADES)

fig, ax = plt.subplots(figsize=(9, 5))

im = ax.imshow(tm, aspect="auto", cmap="viridis")

ax.set_xticks(range(len(CLADES)))
ax.set_xticklabels(CLADES)

ax.set_yticks(range(len(tm)))
ax.set_yticklabels(tm.index)

fig.colorbar(im, ax=ax, label="Mean proteins per Mbp")

figure(fig, "WP5_F08_literature_target_groups")

# Figure 9: evidence sensitivity

es = class_summary[
    class_summary.dataset.eq("MAG_41")
    & class_summary.feature.eq("GH_PL_CE")
].pivot(
    index="clade",
    columns="evidence",
    values="mean_per_Mbp"
).reindex(CLADES)

fig, ax = plt.subplots(figsize=(9, 5))

x = np.arange(len(CLADES))
width = 0.25

for i, evidence in enumerate(EVIDENCE):

    ax.bar(
        x+(i-1)*width,
        es[evidence],
        width=width,
        label=evidence
    )

ax.set_xticks(x)
ax.set_xticklabels(CLADES)
ax.set_ylabel("GH + PL + CE proteins per Mbp")
ax.legend(frameon=False)

figure(fig, "WP5_F09_annotation_sensitivity")

# ======================================================
# WP6 input preparation
# ======================================================

WP6 = Path("10_puls/WP6_inputs")
WP6.mkdir(parents=True, exist_ok=True)

primary.to_csv(
    WP6 / "PUL_CAZyme_primary_evidence.tsv",
    sep="\t", index=False
)

concordant.to_csv(
    WP6 / "PUL_CAZyme_concordant_evidence.tsv",
    sep="\t", index=False
)

substrates.to_csv(
    WP6 / "PUL_dbCANsub_substrate_predictions.tsv",
    sep="\t", index=False
)

# Final audit

for path, checksum in hashes.items():
    assert sha(path) == checksum, f"Input modified: {path}"

manifest = pd.DataFrame([
    {"path": p, "sha256": h}
    for p, h in hashes.items()
])

save(manifest, "CAZY_input_manifest.tsv")

audit = pd.DataFrame([
    ["Genomes", len(meta)],
    ["Primary_CAZyme_proteins",
     primary.protein_id.nunique()],
    ["Primary_CAZyme_families",
     primary.family.nunique()],
    ["Concordant_proteins",
     concordant.protein_id.nunique()],
    ["Primary_degradative_proteins",
     primary.loc[
         primary.CAZyme_class.isin(["GH", "PL", "CE"]),
         "protein_id"
     ].nunique()],
    ["CAZyme_associated_clusters",
     cluster_assoc.gene_cluster_id.nunique()],
    ["Robust_CAZyme_clusters",
     robust_cazy.gene_cluster_id.nunique()],
    ["Primary_family_tests", len(main_tests)],
    ["Primary_enriched_contrasts", len(enriched)],
    ["Figures", len(FIGURES)],
    ["Figure_files", 3*len(FIGURES)],
    ["DIAMOND", "NOT_PERFORMED"],
    ["Input_integrity", "PASS"],
    ["Visual_inspection", "PENDING"],
    ["Phylogenetic_correction", "NOT_PERFORMED"],
    ["Literature_comparison", "TARGETED_DESCRIPTIVE"],
    ["WP6_inputs", "READY"]
], columns=["metric", "value"])

save(audit, "CAZY_WP5_final_audit.tsv")

print("\n=== PRIMARY CLADE DENSITIES ===")

print(class_summary[
    class_summary.dataset.eq("MAG_41")
    & class_summary.evidence.eq("Primary_HMM")
    & class_summary.feature.isin([
        "All_CAZymes", "GH_PL_CE"
    ])
][[
    "clade", "feature", "genomes",
    "mean_per_Mbp", "median_per_Mbp"
]].to_string(index=False))

print("\n=== ENRICHED FAMILIES ===")

print(enriched[[
    "clade", "feature", "cliff_delta",
    "q_fisher", "q_mannwhitney"
]].sort_values(
    ["clade", "q_mannwhitney"]
).to_string(index=False))

print("\n=== LITERATURE COMPARISON ===")
print(comparison.to_string(index=False))

print("\n=== FINAL AUDIT ===")
print(audit.to_string(index=False))

print("TSV exports:", len(EXPORTS))
print("Execution seconds:", round(time.time()-START, 2))

print("PASS: WP5.08")
print("PASS: WP5.04-08 COMPLETE")

