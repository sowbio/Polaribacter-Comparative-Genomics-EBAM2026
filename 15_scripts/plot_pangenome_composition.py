from pathlib import Path
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd
import numpy as np

# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path("07_pangenome")
COMP = ROOT / "statistics/composition"
SCG = ROOT / "statistics/single_copy_core"
COPY = ROOT / "statistics/gene_copies"
SENS = ROOT / "sensitivity/core_genome"

OUT = Path("13_figures/WP3_pangenome")

for fmt in ["PDF", "SVG", "PNG"]:
    (OUT / fmt).mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 12,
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

rng = np.random.default_rng(42)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

CLADE_COLORS = {
    "1-a": "#4477AA",
    "1-b": "#66CCEE",
    "2-a": "#228833",
    "2-b": "#CCBB44",
    "3-a": "#EE6677",
    "3-b": "#AA3377",
    "unassigned": "#888888"
}

CATEGORIES = [
    "Core_strict",
    "Soft_core_exclusive",
    "Shell",
    "Cloud_exclusive",
    "Genome_specific"
]

CAT_LABELS = [
    "Strict core",
    "Exclusive soft core",
    "Shell",
    "Exclusive cloud",
    "Genome-specific"
]

CAT_COLORS = [
    "#4477AA",
    "#66CCEE",
    "#228833",
    "#CCBB44",
    "#AA3377"
]

generated = []

def read(directory, filename):
    path = directory / filename
    assert path.is_file(), path
    df = pd.read_csv(path, sep="\t")
    assert not df.empty, path
    return df

def save(fig, name):
    for fmt in ["PDF", "SVG", "PNG"]:
        path = OUT / fmt / f"{name}.{fmt.lower()}"
        fig.savefig(
            path,
            bbox_inches="tight",
            pad_inches=0.15,
            dpi=600
        )
        assert path.stat().st_size > 0

    plt.close(fig)
    generated.append(name)
    print(f"PASS : {name}", flush=True)

def grid(ax):
    ax.grid(axis="y", alpha=0.18)

def bool_values(series):
    values = series.astype(str).str.lower()
    assert values.isin(["true", "false"]).all()
    return values.eq("true")

def category_legend(ax, **kwargs):
    handles = [
        Patch(facecolor=c, label=l)
        for c, l in zip(CAT_COLORS, CAT_LABELS)
    ]
    ax.legend(handles=handles, **kwargs)

# ============================================================
# LOAD AND VALIDATE INPUTS
# ============================================================

print("========== LOADING FIGURE INPUTS ==========")

composition = read(COMP, "PAN_composition_summary.tsv")
composition = composition.set_index("pan_category").loc[CATEGORIES]

prevalence = read(COMP, "PAN_prevalence_distribution.tsv")
genomes = read(COMP, "PAN_genome_composition.tsv")
clade_comp = read(COMP, "PAN_clade_composition_summary.tsv")

coverage = read(SCG, "PAN_SCG_annotation_coverage.tsv")
quality = read(SCG, "PAN_SCG_protein_quality.tsv")

distribution = read(COPY, "PAN_copy_number_distribution.tsv")
category_copy = read(COPY, "PAN_copy_number_by_category.tsv")
category_copy = category_copy.set_index("pan_category").loc[CATEGORIES]

genome_copy = read(COPY, "PAN_copy_number_by_genome.tsv")
clade_copy = read(COPY, "PAN_copy_number_by_MAG_clade.tsv")

sensitivity = read(SENS, "PAN_core_sensitivity_summary.tsv")
random_iterations = read(SENS, "PAN_core_random_iterations.tsv")
random_summary = read(SENS, "PAN_core_random_summary.tsv")
loo = read(SENS, "PAN_core_leave_one_out.tsv")
interclade = read(SENS, "PAN_interclade_cluster_matrix.tsv")
inter_dist = read(SENS, "PAN_interclade_distribution.tsv")

assert composition["gene_clusters"].sum() == 9312
assert composition["gene_copies"].sum() == 106539
assert prevalence["gene_clusters"].sum() == 9312
assert len(genomes) == 48
assert len(quality) == 76
assert len(random_iterations) == 8000
assert len(random_summary) == 8
assert len(loo) == 48
assert len(interclade) == 9312
assert distribution["extra_copies"].sum() == 4775
assert category_copy["multicopy_clusters"].sum() == 1779

assert bool_values(interclade["interclade_core"]).sum() == 1273
assert bool_values(interclade["strict_core_44"]).sum() == 285
assert bool_values(interclade["strict_core_48"]).sum() == 270

print("Figure input validation: PASS")

# ============================================================
# PAN01 — GLOBAL PANGENOME COMPOSITION
# ============================================================

fig, ax = plt.subplots(figsize=(10, 5))

x = np.arange(5)
w = 0.36

b1 = ax.bar(
    x - w/2, composition["cluster_percent"],
    width=w, color="#4477AA", label="Gene clusters"
)

b2 = ax.bar(
    x + w/2, composition["gene_copy_percent"],
    width=w, color="#CCBB44", label="Gene copies"
)

ax.bar_label(b1, fmt="%.1f", padding=3, fontsize=9)
ax.bar_label(b2, fmt="%.1f", padding=3, fontsize=9)

ax.set_xticks(x)
ax.set_xticklabels(CAT_LABELS, rotation=20, ha="right")
ax.set_ylabel("Proportion (%)")
ax.set_ylim(0, 60)
ax.set_title("Global pangenome composition")
ax.legend()
grid(ax)

save(fig, "PAN01_global_pangenome_composition")

# ============================================================
# PAN02 — CLUSTER PREVALENCE
# ============================================================

fig, ax = plt.subplots(figsize=(11, 5))

p = prevalence.sort_values("genomes_present")
n = p["genomes_present"].to_numpy()

colors = [
    CAT_COLORS[0] if v == 48
    else CAT_COLORS[1] if v >= 46
    else CAT_COLORS[2] if v >= 8
    else CAT_COLORS[3] if v >= 2
    else CAT_COLORS[4]
    for v in n
]

ax.bar(n, p["gene_clusters"], color=colors, width=0.85)

ax.set_yscale("log")
ax.set_xlabel("Number of genomes containing a gene cluster")
ax.set_ylabel("Gene clusters (log scale)")
ax.set_title("Gene cluster prevalence across 48 genomes")
ax.set_xticks([1, 8, 16, 24, 32, 40, 46, 48])

category_legend(ax, loc="upper center", ncol=2)
grid(ax)

save(fig, "PAN02_gene_cluster_prevalence")

# ============================================================
# PAN03 — INDIVIDUAL GENOME COMPOSITION
# ============================================================

g = genomes.copy()

g["clade"] = g["clade"].fillna("unassigned")
g["clade"] = g["clade"].astype(str).str.lower()

g["clade_order"] = g["clade"].map({
    c: i for i, c in enumerate(CLADES + ["unassigned"])
})

assert g["clade_order"].notna().all()

g = g.sort_values(
    ["clade_order", "genome_type", "total_clusters"],
    ascending=[True, True, False]
).reset_index(drop=True)

fig, ax = plt.subplots(figsize=(17, 7))

x = np.arange(len(g))
bottom = np.zeros(len(g))

for cat, label, color in zip(
    CATEGORIES, CAT_LABELS, CAT_COLORS
):
    values = g[f"{cat}_clusters"].to_numpy()

    ax.bar(
        x, values, bottom=bottom,
        color=color, width=0.82, label=label
    )

    bottom += values

assert np.array_equal(bottom, g["total_clusters"])

labels = [
    str(row.genome_id) +
    ("*" if str(row.genome_type).lower() == "isolate" else "")
    for row in g.itertuples()
]

ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=90, fontsize=7)

for tick, clade in zip(ax.get_xticklabels(), g["clade"]):
    tick.set_color(CLADE_COLORS[clade])

for clade, group in g.groupby("clade", sort=False):
    first = group.index.min()
    last = group.index.max()

    ax.text(
        (first + last) / 2, 1.02, clade,
        transform=ax.get_xaxis_transform(),
        ha="center",
        color=CLADE_COLORS[clade],
        fontweight="bold"
    )

    if first > 0:
        ax.axvline(first - 0.5, color="grey", lw=0.6)

ax.set_ylabel("Distinct gene clusters")
ax.set_title(
    "Individual genome composition (* cultured isolates)",
    pad=35
)

ax.legend(
    loc="upper center",
    bbox_to_anchor=(0.5, -0.34),
    ncol=5
)

grid(ax)

save(fig, "PAN03_individual_genome_composition")

# ============================================================
# PAN04 — CLADE COMPOSITION AND QUALITY SENSITIVITY
# ============================================================

datasets = [
    "MAG_only_41",
    "MAG_filtered_36",
    "MAG_strict_20"
]

titles = [
    "All MAGs (n = 41)",
    "Filtered MAGs (n = 36)",
    "Strict MAGs (n = 20)"
]

fig, axes = plt.subplots(
    1, 3, figsize=(15, 5.5), sharey=True
)

for ax, dataset, title in zip(axes, datasets, titles):

    d = clade_comp[
        clade_comp["dataset"] == dataset
    ].set_index("clade").loc[CLADES]

    x = np.arange(6)
    bottom = np.zeros(6)

    for cat, color in zip(CATEGORIES, CAT_COLORS):
        values = d[f"{cat}_mean_cluster_pct"].to_numpy()
        ax.bar(x, values, bottom=bottom, color=color)
        bottom += values

    assert np.allclose(bottom, 100, atol=0.001)

    ax.set_xticks(x)
    ax.set_xticklabels([
        f"{c}\n(n={int(d.loc[c, 'genomes'])})"
        for c in CLADES
    ])

    ax.set_title(title)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Clade")

axes[0].set_ylabel("Mean genome composition (%)")

category_legend(
    axes[1], loc="upper center",
    bbox_to_anchor=(0.5, -0.18), ncol=5
)

save(fig, "PAN04_clade_composition_sensitivity")

# ============================================================
# PAN05 — SINGLE-COPY AND MULTICOPY CORE
# ============================================================

fig, ax = plt.subplots(figsize=(7, 5))

ax.pie(
    [76, 194],
    labels=["Single-copy core", "Multicopy core"],
    colors=["#228833", "#4477AA"],
    autopct=lambda p: f"{p:.1f}%",
    startangle=90,
    wedgeprops={"width": 0.38, "edgecolor": "white"}
)

ax.text(
    0, 0.05, "270",
    ha="center", va="center",
    fontsize=25, fontweight="bold"
)

ax.text(0, -0.13, "Strict core clusters", ha="center")
ax.set_title("Copy number structure of the strict core")

save(fig, "PAN05_strict_core_copy_structure")

# ============================================================
# PAN06 — SCG FUNCTIONAL ANNOTATION COVERAGE
# ============================================================

d = coverage.set_index("source").loc[
    ["COG24_FUNCTION", "COG24_CATEGORY", "KOfam"]
]

fig, ax = plt.subplots(figsize=(8, 5))

x = np.arange(3)
w = 0.35

b1 = ax.bar(
    x-w/2, d["protein_coverage_pct"],
    width=w, color="#4477AA", label="Protein coverage"
)

b2 = ax.bar(
    x+w/2, d["cluster_coverage_pct"],
    width=w, color="#228833", label="Cluster coverage"
)

ax.bar_label(b1, fmt="%.1f", padding=3)
ax.bar_label(b2, fmt="%.1f", padding=3)

ax.set_xticks(x)
ax.set_xticklabels(["COG function", "COG category", "KEGG KOfam"])
ax.set_ylabel("Annotation coverage (%)")
ax.set_ylim(0, 110)
ax.set_title("Functional annotation coverage of 76 SCGs")
ax.legend()
grid(ax)

save(fig, "PAN06_SCG_annotation_coverage")

# ============================================================
# PAN07 — SCG PROTEIN QUALITY
# ============================================================

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

passed = bool_values(quality["passes_preliminary_quality"])
no_partial = bool_values(quality["no_partial_genes"])
ratio_pass = bool_values(quality["length_ratio_ge_80pct"])

ax = axes[0]

ax.scatter(
    quality.loc[~passed, "min_max_length_ratio"],
    quality.loc[~passed, "length_cv_pct"],
    color="#999999", alpha=0.75,
    label="Other SCGs"
)

ax.scatter(
    quality.loc[passed, "min_max_length_ratio"],
    quality.loc[passed, "length_cv_pct"],
    color="#228833", alpha=0.85,
    label="Passing both criteria"
)

ax.axvline(0.8, color="#AA3377", linestyle="--")
ax.set_xlabel("Minimum / maximum protein length")
ax.set_ylabel("Protein length CV (%)")
ax.set_title("A. Protein length heterogeneity")
ax.legend()

ax = axes[1]

labels = [
    "All SCGs",
    "No partial genes",
    "Length ratio >= 0.8",
    "Both criteria"
]

values = [
    len(quality),
    no_partial.sum(),
    ratio_pass.sum(),
    passed.sum()
]

bars = ax.barh(
    labels, values,
    color=["#4477AA", "#66CCEE", "#CCBB44", "#228833"]
)

ax.bar_label(bars, padding=3)
ax.invert_yaxis()
ax.set_xlim(0, 85)
ax.set_xlabel("Gene clusters")
ax.set_title("B. Exploratory quality screening")

fig.tight_layout()

save(fig, "PAN07_SCG_protein_quality")

# ============================================================
# PAN08 — COPY NUMBER DISTRIBUTION
# ============================================================

fig, ax = plt.subplots(figsize=(8, 5))

d = distribution.sort_values("copy_number")

ax.bar(
    d["copy_number"],
    d["occupied_pairs"],
    color="#4477AA"
)

ax.set_yscale("log")
ax.set_xticks(d["copy_number"])
ax.set_xlabel("Copies per occupied cluster-genome pair")
ax.set_ylabel("Occupied pairs (log scale)")
ax.set_title("Gene copy number distribution")
grid(ax)

save(fig, "PAN08_copy_number_distribution")

# ============================================================
# PAN09 — MULTIPLICITY BY PANGENOME CATEGORY
# ============================================================

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

for ax, metric, title, xlabel in [
    (
        axes[0],
        "multicopy_cluster_pct",
        "A. Multicopy clusters",
        "Multicopy clusters within category (%)"
    ),
    (
        axes[1],
        "extra_copy_pct",
        "B. Additional copies",
        "Additional copies / total copies (%)"
    )
]:

    bars = ax.barh(
        CAT_LABELS, category_copy[metric],
        color=CAT_COLORS
    )

    ax.bar_label(bars, fmt="%.2f", padding=3)
    ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.set_xlim(0, category_copy[metric].max() * 1.25)

fig.tight_layout()

save(fig, "PAN09_multiplicity_by_category")

# ============================================================
# PAN10 — ADDITIONAL COPIES BY MAG CLADE
# ============================================================

mags = genome_copy[
    genome_copy["genome_type"].astype(str).str.lower() == "mag"
]

assert len(mags) == 41

fig, ax = plt.subplots(figsize=(9, 5.5))

values = [
    mags.loc[mags["clade"] == c, "extra_copy_pct"].to_numpy()
    for c in CLADES
]

bp = ax.boxplot(
    values,
    positions=np.arange(1, 7),
    widths=0.5,
    patch_artist=True,
    showfliers=False,
    medianprops={"color": "black"}
)

for patch, clade in zip(bp["boxes"], CLADES):
    patch.set_facecolor(CLADE_COLORS[clade])
    patch.set_alpha(0.35)

for i, (clade, vals) in enumerate(zip(CLADES, values), 1):
    jitter = rng.uniform(-0.13, 0.13, len(vals))

    ax.scatter(
        i + jitter, vals,
        color=CLADE_COLORS[clade],
        edgecolor="black", linewidth=0.4,
        s=38, zorder=3
    )

    ax.scatter(
        i, vals.mean(),
        marker="D", color="black", s=30, zorder=4
    )

ax.set_xticks(np.arange(1, 7))
ax.set_xticklabels([
    f"{c}\n(n={len(v)})"
    for c, v in zip(CLADES, values)
])

ax.set_xlabel("Clade")
ax.set_ylabel("Additional gene copies (%)")
ax.set_title("Additional gene copies across MAG clades")
grid(ax)

save(fig, "PAN10_additional_copies_by_MAG_clade")

# ============================================================
# PAN11 — CORE GENOME SENSITIVITY
# ============================================================

order = [
    "Global_48",
    "Filtered_43",
    "Strict_27",
    "MAG_only_41",
    "MAG_filtered_36",
    "MAG_strict_20",
    "Assigned_clades_44"
]

d = sensitivity.set_index("dataset").loc[order]

labels = [
    "All genomes (48)",
    "Filtered (43)",
    "Strict (27)",
    "All MAGs (41)",
    "Filtered MAGs (36)",
    "Strict MAGs (20)",
    "Assigned genomes (44)"
]

fig, ax = plt.subplots(figsize=(10, 6))

ax.barh(
    labels, d["single_copy_core"],
    color="#228833", label="Single-copy core"
)

ax.barh(
    labels, d["multicopy_core"],
    left=d["single_copy_core"],
    color="#4477AA", label="Multicopy core"
)

for i, val in enumerate(d["core_strict"]):
    ax.text(val + 15, i, str(int(val)), va="center")

ax.invert_yaxis()
ax.set_xlim(0, d["core_strict"].max() * 1.18)
ax.set_xlabel("Strict core gene clusters")
ax.set_title("Sensitivity of core size to genome selection")
ax.legend(loc="lower right")

save(fig, "PAN11_core_genome_sensitivity")

# ============================================================
# PAN12 — RANDOM AND STRATIFIED SAMPLING
# ============================================================

fig, axes = plt.subplots(2, 2, figsize=(12, 9))

datasets = [
    "Filtered_43",
    "Strict_27",
    "MAG_filtered_36",
    "MAG_strict_20"
]

for ax, dataset in zip(axes.flat, datasets):

    d = random_iterations[
        random_iterations["dataset"] == dataset
    ]

    s = random_summary[
        random_summary["dataset"] == dataset
    ]

    modes = sorted(d["sampling_mode"].unique())
    assert len(modes) == 2

    arrays = [
        d.loc[d["sampling_mode"] == mode, "core_strict"].to_numpy()
        for mode in modes
    ]

    assert all(len(a) == 1000 for a in arrays)

    observed = s["observed_core"].unique()
    assert len(observed) == 1

    bins = np.histogram_bin_edges(
        np.concatenate(arrays), bins=30
    )

    for vals, mode, color in zip(
        arrays, modes, ["#4477AA", "#CCBB44"]
    ):
        ax.hist(
            vals, bins=bins, alpha=0.55,
            color=color, label=mode
        )

    ax.axvline(
        observed[0], color="#AA3377",
        linestyle="--", linewidth=2,
        label=f"Observed: {observed[0]}"
    )

    ax.set_title(dataset.replace("_", " "))
    ax.set_xlabel("Strict core gene clusters")
    ax.set_ylabel("Simulations")
    ax.legend(fontsize=8)

fig.tight_layout()

save(fig, "PAN12_core_random_sampling")

# ============================================================
# PAN13 — LEAVE-ONE-OUT ANALYSIS
# ============================================================

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

top = loo.sort_values(
    ["core_gain", "genome_id"],
    ascending=[False, True]
).head(15)

colors = [
    CLADE_COLORS.get(str(c).lower(), "#888888")
    for c in top["clade"]
]

ax = axes[0]

bars = ax.barh(
    top["genome_id"], top["core_gain"],
    color=colors
)

ax.bar_label(bars, padding=3)
ax.invert_yaxis()
ax.set_xlim(0, top["core_gain"].max() * 1.2)
ax.set_xlabel("Additional strict core clusters")
ax.set_title("A. Most influential genomes")

ax = axes[1]

for clade, group in loo.groupby("clade", dropna=False):

    color = CLADE_COLORS.get(str(clade).lower(), "#888888")

    ax.scatter(
        group["completeness"],
        group["core_gain"],
        color=color, label=str(clade),
        edgecolor="black", linewidth=0.4,
        s=45, alpha=0.85
    )

ax.set_xlabel("Genome completeness (%)")
ax.set_ylabel("Strict core gain after exclusion")
ax.set_title("B. Completeness and core gain")
ax.legend(ncol=2, fontsize=8)
grid(ax)

fig.tight_layout()

save(fig, "PAN13_core_leave_one_out")

# ============================================================
# PAN14 — STRICT CORE AND INTERCLADE CORE
# ============================================================

fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))

ax = axes[0]

labels = [
    "Strict core\n48 genomes",
    "Strict core\n44 assigned genomes",
    "Interclade core\n6 clades"
]

values = [
    bool_values(interclade["strict_core_48"]).sum(),
    bool_values(interclade["strict_core_44"]).sum(),
    bool_values(interclade["interclade_core"]).sum()
]

bars = ax.bar(
    np.arange(3), values,
    color=["#4477AA", "#66CCEE", "#228833"]
)

ax.bar_label(bars, padding=4)
ax.set_xticks(np.arange(3))
ax.set_xticklabels(labels, fontsize=9)
ax.set_ylim(0, 1500)
ax.set_ylabel("Gene clusters")
ax.set_title("A. Alternative core definitions")
grid(ax)

ax = axes[1]

d = inter_dist.sort_values("clades_present")

ax.bar(
    d["clades_present"], d["gene_clusters"],
    color=[
        "#888888" if n == 0
        else "#228833" if n == 6
        else "#4477AA"
        for n in d["clades_present"]
    ]
)

ax.set_xticks(np.arange(7))
ax.set_xlabel("Number of assigned clades containing a cluster")
ax.set_ylabel("Gene clusters")
ax.set_title("B. Interclade prevalence")
grid(ax)

fig.tight_layout()

save(fig, "PAN14_interclade_core_comparison")

# ============================================================
# FINAL VALIDATION
# ============================================================

print("\n========== FINAL VALIDATION ==========")

assert len(generated) == 14
assert len(set(generated)) == 14

for fmt in ["PDF", "SVG", "PNG"]:

    paths = [
        OUT / fmt / f"{name}.{fmt.lower()}"
        for name in generated
    ]

    assert all(
        p.is_file() and p.stat().st_size > 0
        for p in paths
    )

    print(f"{fmt}: {len(paths)}/14 | PASS")

print("Scientific figures: 14/14")
print("Graphic files: 42/42")
print("Database modifications: none")
print("\nPASS : WP3.06 PANGENOME FIGURES")
