from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

# ==================================================
# 1. INPUT AND OUTPUT
# ==================================================

INPUT = Path(
    "04_quality_control/genome_QC_taxonomy_master.tsv"
)

OUTPUT = Path("13_figures/WP1_QC")

for fmt in ["PDF", "SVG", "PNG"]:
    (OUTPUT / fmt).mkdir(
        parents=True,
        exist_ok=True
    )

df = pd.read_csv(INPUT, sep="\t")

assert len(df) == 48
assert df["genome_id"].is_unique

mags = df[df["genome_type"] == "MAG"].copy()
isolates = df[df["genome_type"] == "isolate"].copy()

assert len(mags) == 41
assert len(isolates) == 7

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

COLORS = {
    "1-a": "#4477AA",
    "1-b": "#66CCEE",
    "2-a": "#228833",
    "2-b": "#CCBB44",
    "3-a": "#EE6677",
    "3-b": "#AA3377",
    "isolate": "#888888"
}

rng = np.random.default_rng(42)

# ==================================================
# 2. GRAPHICAL PARAMETERS
# ==================================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 12,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "svg.fonttype": "none"
})

# ==================================================
# 3. DERIVED VARIABLES
# ==================================================

df["N50_kb"] = df["N50_bp"] / 1000

df["gene_density_exact"] = (
    df["num_genes"] /
    (df["genome_size_bp"] / 1e6)
)

df["assembly_Mbp"] = (
    df["genome_size_bp"] / 1e6
)

mags = df[df["genome_type"] == "MAG"].copy()
isolates = df[df["genome_type"] == "isolate"].copy()

# ==================================================
# 4. EXPORT FUNCTION
# ==================================================

def save_figure(fig, name):

    fig.tight_layout()

    for fmt in ["PDF", "SVG", "PNG"]:

        extension = fmt.lower()

        path = OUTPUT / fmt / f"{name}.{extension}"

        fig.savefig(
            path,
            dpi=600,
            bbox_inches="tight"
        )

    plt.close(fig)

    print(f"[OK] {name}", flush=True)

# ==================================================
# 5. BOXPLOT FUNCTION
# ==================================================

def clade_boxplot(ax, column, ylabel, log=False):

    values = [
        mags.loc[
            mags["clade"] == clade,
            column
        ].dropna().to_numpy()
        for clade in CLADES
    ]

    assert all(len(v) > 0 for v in values)

    positions = np.arange(1, len(CLADES) + 1)

    boxes = ax.boxplot(
        values,
        positions=positions,
        widths=0.55,
        patch_artist=True,
        showfliers=False,
        medianprops={
            "color": "black",
            "linewidth": 1.5
        }
    )

    for patch, clade in zip(
        boxes["boxes"], CLADES
    ):
        patch.set_facecolor(COLORS[clade])
        patch.set_alpha(0.35)

    for position, clade, data in zip(
        positions, CLADES, values
    ):

        jitter = rng.uniform(
            -0.15, 0.15, len(data)
        )

        ax.scatter(
            position + jitter,
            data,
            color=COLORS[clade],
            edgecolor="black",
            linewidth=0.35,
            s=27,
            alpha=0.85,
            zorder=3
        )

    ax.set_xticks(positions)

    ax.set_xticklabels([
        f"{c}\n(n={len(v)})"
        for c, v in zip(CLADES, values)
    ])

    ax.set_xlabel("Polaribacter clade")
    ax.set_ylabel(ylabel)

    if log:
        ax.set_yscale("log")

    ax.grid(
        axis="y",
        alpha=0.2,
        linewidth=0.5
    )

    ax.set_axisbelow(True)

# ==================================================
# 6. INDIVIDUAL QC FIGURES
# ==================================================

metrics = [
    (
        "QC01_completeness",
        "completeness",
        "Completeness (%)",
        False
    ),
    (
        "QC02_redundancy",
        "redundancy",
        "Redundancy (%)",
        False
    ),
    (
        "QC03_assembly_size",
        "assembly_Mbp",
        "Assembly size (Mbp)",
        False
    ),
    (
        "QC04_estimated_genome_size",
        "estimated_genome_size_Mbp",
        "Estimated genome size (Mbp)",
        False
    ),
    (
        "QC05_N50",
        "N50_kb",
        "N50 (kb)",
        True
    ),
    (
        "QC06_contig_count",
        "num_contigs",
        "Number of contigs",
        True
    ),
    (
        "QC07_GC_content",
        "GC_percent",
        "GC content (%)",
        False
    ),
    (
        "QC08_gene_count",
        "num_genes",
        "Predicted protein-coding genes",
        False
    ),
    (
        "QC09_gene_density",
        "gene_density_exact",
        "Genes per Mbp",
        False
    )
]

for name, column, ylabel, log in metrics:

    assert mags[column].notna().all()

    fig, ax = plt.subplots(figsize=(7, 4.5))

    clade_boxplot(
        ax,
        column,
        ylabel,
        log
    )

    if column == "completeness":

        ax.axhline(
            69,
            color="grey",
            linestyle="--",
            label="69% threshold"
        )

        ax.axhline(
            90,
            color="black",
            linestyle=":",
            label="90% threshold"
        )

        ax.set_ylim(0, 105)
        ax.legend(frameon=False)

    if column == "redundancy":

        ax.axhline(
            5,
            color="black",
            linestyle="--",
            label="5% threshold"
        )

        ax.legend(frameon=False)

    save_figure(fig, name)

# ==================================================
# 7. COMPLETENESS VS REDUNDANCY
# ==================================================

fig, ax = plt.subplots(figsize=(7, 5))

for clade in CLADES:

    subset = mags[mags["clade"] == clade]

    ax.scatter(
        subset["completeness"],
        subset["redundancy"],
        color=COLORS[clade],
        edgecolor="black",
        linewidth=0.5,
        s=55,
        label=clade,
        alpha=0.85
    )

ax.scatter(
    isolates["completeness"],
    isolates["redundancy"],
    marker="^",
    color=COLORS["isolate"],
    edgecolor="black",
    s=65,
    label="Isolates"
)

ax.axvline(69, color="grey", linestyle="--")
ax.axvline(90, color="black", linestyle=":")
ax.axhline(5, color="black", linestyle="--")

ax.set_xlabel("Completeness (%)")
ax.set_ylabel("Redundancy (%)")
ax.set_xlim(40, 102)
ax.set_ylim(-0.2, 6)

ax.legend(
    frameon=False,
    ncol=2
)

save_figure(
    fig,
    "QC10_completeness_vs_redundancy"
)

# ==================================================
# 8. TAXONOMIC RESOLUTION
# ==================================================

def taxonomy_plot(ax):

    confirmed = []
    unresolved = []
    counts = []

    for clade in CLADES:

        subset = mags[mags["clade"] == clade]

        n = len(subset)

        k = subset["t_genus"].eq(
            "Polaribacter"
        ).sum()

        confirmed.append(100 * k / n)
        unresolved.append(100 * (n-k) / n)
        counts.append((k, n))

    x = np.arange(len(CLADES))

    ax.bar(
        x,
        confirmed,
        color="#228833",
        label="Polaribacter"
    )

    ax.bar(
        x,
        unresolved,
        bottom=confirmed,
        color="#CCBB44",
        label="Unresolved genus"
    )

    for i, (k, n) in enumerate(counts):

        ax.text(
            i, 103,
            f"{k}/{n}",
            ha="center",
            fontsize=9
        )

    ax.set_xticks(x)
    ax.set_xticklabels(CLADES)

    ax.set_ylim(0, 115)
    ax.set_xlabel("Polaribacter clade")
    ax.set_ylabel("Genomes (%)")

    ax.legend(
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0, 1.04),
        ncol=2
    )

fig, ax = plt.subplots(figsize=(7, 5))

taxonomy_plot(ax)

save_figure(
    fig,
    "QC11_taxonomic_resolution"
)

# ==================================================
# 9. QUALITY FILTERS
# ==================================================

fig, ax = plt.subplots(figsize=(8, 4.8))

groups = [
    mags[mags["clade"] == c]
    for c in CLADES
] + [isolates]

labels = CLADES + ["Isolates"]

total = [len(g) for g in groups]

filtered = [
    (
        (g["completeness"] > 69) &
        (g["redundancy"] < 5)
    ).sum()
    for g in groups
]

strict = [
    (
        (g["completeness"] >= 90) &
        (g["redundancy"] < 5)
    ).sum()
    for g in groups
]

x = np.arange(len(labels))
width = 0.25

ax.bar(
    x-width,
    total,
    width,
    color="#BBBBBB",
    label="All genomes"
)

ax.bar(
    x,
    filtered,
    width,
    color="#4477AA",
    label="Filtered"
)

ax.bar(
    x+width,
    strict,
    width,
    color="#228833",
    label="Strict"
)

ax.set_xticks(x)
ax.set_xticklabels(labels)

ax.set_ylabel("Number of genomes")

ax.legend(frameon=False)

save_figure(
    fig,
    "QC12_quality_filtering"
)

# ==================================================
# 10. MAG VS ISOLATE COMPARISON
# ==================================================

fig, axes = plt.subplots(
    2, 3,
    figsize=(12, 8)
)

comparison = [
    ("assembly_Mbp", "Assembly size (Mbp)"),
    ("completeness", "Completeness (%)"),
    ("N50_kb", "N50 (kb)"),
    ("num_contigs", "Number of contigs"),
    ("GC_percent", "GC content (%)"),
    ("num_genes", "Protein-coding genes")
]

for i, (ax, metric) in enumerate(
    zip(axes.flat, comparison)
):

    column, ylabel = metric

    values = [
        mags[column].to_numpy(),
        isolates[column].to_numpy()
    ]

    bp = ax.boxplot(
        values,
        patch_artist=True,
        showfliers=False,
        widths=0.5
    )

    colors = ["#4477AA", "#888888"]

    for patch, color in zip(
        bp["boxes"], colors
    ):
        patch.set_facecolor(color)
        patch.set_alpha(0.35)

    for j, data in enumerate(values):

        jitter = rng.uniform(
            -0.13, 0.13, len(data)
        )

        ax.scatter(
            j+1+jitter,
            data,
            color=colors[j],
            s=20,
            edgecolor="black",
            linewidth=0.3,
            alpha=0.75
        )

    ax.set_xticks([1, 2])

    ax.set_xticklabels([
        "MAGs\n(n=41)",
        "Isolates\n(n=7)"
    ])

    ax.set_ylabel(ylabel)

    ax.set_title(
        chr(65+i),
        loc="left",
        fontweight="bold"
    )

    if column in ["N50_kb", "num_contigs"]:
        ax.set_yscale("log")

save_figure(
    fig,
    "QC13_MAGs_vs_isolates"
)

# ==================================================
# 11. TAXONOMIC SUPPORT
# ==================================================

fig, ax = plt.subplots(figsize=(7, 4.5))

clade_boxplot(
    ax,
    "taxonomic_support_percent",
    "Consensus-supporting SCGs (%)"
)

ax.set_ylim(0, 105)

save_figure(
    fig,
    "QC14_taxonomic_support"
)

# ==================================================
# 12. COMPOSITE FIGURE
# ==================================================

fig, axes = plt.subplots(
    2, 3,
    figsize=(14, 8)
)

composite = [
    ("completeness", "Completeness (%)", False),
    ("redundancy", "Redundancy (%)", False),
    ("assembly_Mbp", "Assembly size (Mbp)", False),
    ("N50_kb", "N50 (kb)", True),
    ("GC_percent", "GC content (%)", False)
]

for i, (column, ylabel, log) in enumerate(
    composite
):

    ax = axes.flat[i]

    clade_boxplot(
        ax,
        column,
        ylabel,
        log
    )

    ax.set_title(
        chr(65+i),
        loc="left",
        fontweight="bold"
    )

    if column == "completeness":
        ax.axhline(69, color="grey", linestyle="--")
        ax.axhline(90, color="black", linestyle=":")
        ax.set_ylim(0, 105)

    if column == "redundancy":
        ax.axhline(5, color="black", linestyle="--")

taxonomy_plot(axes.flat[5])

axes.flat[5].set_title(
    "F",
    loc="left",
    fontweight="bold"
)

save_figure(
    fig,
    "QC15_composite_figure"
)

# ==================================================
# 13. FINAL VALIDATION
# ==================================================

print("\n=== DATASET SUMMARY ===")
print("Total genomes:", len(df))
print("MAGs:", len(mags))
print("Isolates:", len(isolates))

print("\n=== QUALITY FILTERS ===")
print("All:", sum(total))
print("Filtered:", sum(filtered))
print("Strict:", sum(strict))

print("\n=== GENERATED FILES ===")

for fmt in ["PDF", "SVG", "PNG"]:

    files = list(
        (OUTPUT / fmt).glob(
            f"QC*.{fmt.lower()}"
        )
    )

    print(f"{fmt}: {len(files)}")

print("\nQC figures completed.")
