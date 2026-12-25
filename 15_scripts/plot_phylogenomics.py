from pathlib import Path
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np
from Bio import Phylo

# ==================================================
# 1. CONFIGURATION
# ==================================================

p = Path("05_phylogenomics/metadata")
trees = Path("05_phylogenomics/trees")
out = Path("13_figures/WP2_phylogenomics")

for fmt in ["PDF", "SVG", "PNG"]:
    (out / fmt).mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.dpi": 600,
    "savefig.facecolor": "white"
})

colors = {
    "1-a": "#4477AA",
    "1-b": "#66CCEE",
    "2-a": "#228833",
    "2-b": "#CCBB44",
    "3-a": "#EE6677",
    "3-b": "#AA3377",
    "unassigned": "#888888"
}

clades = list(colors)

meta = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

meta["genome"] = "G" + meta["genome_id"].astype(str)
meta = meta.set_index("genome")

assert len(meta) == 48
assert meta.index.is_unique
assert set(meta["clade"]).issubset(colors)

order = sorted(
    meta.index,
    key=lambda g: (
        clades.index(meta.loc[g, "clade"]),
        g
    )
)

def save(fig, name):
    for fmt in ["PDF", "SVG", "PNG"]:
        fig.savefig(
            out / fmt / f"{name}.{fmt.lower()}",
            bbox_inches="tight",
            dpi=600
        )
    plt.close(fig)
    print("Saved:", name)

def boundaries(ax):
    groups = meta.loc[order, "clade"].tolist()
    for i in range(1, len(groups)):
        if groups[i] != groups[i-1]:
            ax.axhline(
                i-0.5,
                color="black",
                linewidth=0.6
            )

# ==================================================
# PHY01 - COPY NUMBER HEATMAP
# ==================================================

copies = pd.read_csv(
    p / "Bacteria71_copy_number.tsv",
    sep="\t"
).set_index("genome")

assert copies.shape == (48, 71)
assert set(copies.index) == set(meta.index)

copies = copies.loc[order]

fig, ax = plt.subplots(figsize=(19, 13))

cmap = ListedColormap([
    "#EEEEEE",
    "#4477AA",
    "#CC6677"
])

norm = BoundaryNorm(
    [-0.5, 0.5, 1.5, 2.5],
    cmap.N
)

ax.imshow(
    copies.clip(upper=2),
    aspect="auto",
    cmap=cmap,
    norm=norm,
    interpolation="nearest"
)

ax.set_xticks(range(71))
ax.set_xticklabels(
    copies.columns,
    rotation=90,
    fontsize=7
)

ax.set_yticks(range(48))
ax.set_yticklabels(
    meta.loc[order, "genome_id"],
    fontsize=7
)

for label, g in zip(ax.get_yticklabels(), order):
    label.set_color(colors[meta.loc[g, "clade"]])

boundaries(ax)

ax.set_xlabel("Bacteria_71 marker genes")
ax.set_ylabel("Genomes")
ax.set_title("Copy number of bacterial marker genes")

ax.legend(
    handles=[
        Patch(color="#EEEEEE", label="Absent"),
        Patch(color="#4477AA", label="Single copy"),
        Patch(color="#CC6677", label="Multiple copies")
    ],
    loc="upper center",
    bbox_to_anchor=(0.5, -0.15),
    ncol=3,
    frameon=False
)

save(fig, "PHY01_Bacteria71_copy_number")

# ==================================================
# PHY02 - MARKER PREVALENCE
# ==================================================

markers = pd.read_csv(
    p / "Bacteria71_marker_summary.tsv",
    sep="\t"
).sort_values(
    ["prevalence_percent", "marker"]
)

fig, ax = plt.subplots(figsize=(9, 15))

y = np.arange(len(markers))

ax.barh(
    y,
    markers["genomes_single_copy"],
    color="#4477AA",
    label="Single copy"
)

ax.barh(
    y,
    markers["genomes_multi_copy"],
    left=markers["genomes_single_copy"],
    color="#CC6677",
    label="Multiple copies"
)

ax.barh(
    y,
    markers["genomes_absent"],
    left=markers["genomes_present"],
    color="#EEEEEE",
    label="Absent"
)

ax.set_yticks(y)
ax.set_yticklabels(markers["marker"], fontsize=8)
ax.set_xlim(0, 48)

ax.axvline(39, color="#555555", linestyle="--")
ax.axvline(44, color="#555555", linestyle=":")

ax.set_xlabel("Number of genomes")
ax.set_title("Prevalence of bacterial marker genes")
ax.legend(frameon=False, loc="lower right")

save(fig, "PHY02_marker_prevalence")

# ==================================================
# PHY03 - SELECTION THRESHOLDS
# ==================================================

threshold = pd.read_csv(
    p / "Bacteria71_threshold_comparison.tsv",
    sep="\t"
).sort_values("threshold_percent")

fig, ax = plt.subplots(figsize=(7, 5))

x = np.arange(len(threshold))
w = 0.35

b1 = ax.bar(
    x-w/2,
    threshold["prevalent_markers"],
    w,
    color="#BBBBBB",
    label="Prevalent markers"
)

b2 = ax.bar(
    x+w/2,
    threshold["single_copy_markers"],
    w,
    color="#4477AA",
    label="Selected single-copy markers"
)

ax.bar_label(b1, padding=3)
ax.bar_label(b2, padding=3)

ax.set_xticks(x)
ax.set_xticklabels(
    threshold["threshold_percent"].astype(str) + "%"
)

ax.set_ylim(0, 71)
ax.set_xlabel("Minimum marker prevalence")
ax.set_ylabel("Number of markers")
ax.set_title("Selection of phylogenomic markers")
ax.legend(frameon=False)

save(fig, "PHY03_marker_selection_thresholds")

# ==================================================
# PHY04 - GENOME MARKER COVERAGE
# ==================================================

coverage = pd.read_csv(
    p / "Bacteria71_selected_genome_coverage.tsv",
    sep="\t"
).set_index("genome").loc[order]

fig, axes = plt.subplots(
    1, 2,
    figsize=(12, 12),
    sharey=True
)

for ax, threshold_value, n in [
    (axes[0], 80, 32),
    (axes[1], 90, 16)
]:
    ax.barh(
        np.arange(48),
        coverage[f"coverage_{threshold_value}_percent"],
        color=[
            colors[meta.loc[g, "clade"]]
            for g in order
        ]
    )

    ax.set_xlim(0, 105)
    ax.set_xlabel("Marker coverage (%)")
    ax.set_title(f"{n} selected markers")
    ax.axvline(100, color="black", linewidth=0.5)
    boundaries(ax)

axes[0].set_yticks(range(48))
axes[0].set_yticklabels(
    meta.loc[order, "genome_id"],
    fontsize=7
)
axes[0].invert_yaxis()

fig.suptitle("Phylogenomic marker coverage per genome")

save(fig, "PHY04_selected_marker_coverage")

# ==================================================
# PHY05 - ALIGNMENT MISSING DATA
# ==================================================

q32 = pd.read_csv(
    p / "Bacteria71_32SCG_clean_alignment_QC.tsv",
    sep="\t"
).set_index("genome").loc[order]

q16 = pd.read_csv(
    p / "Bacteria71_16SCG_clean_alignment_QC.tsv",
    sep="\t"
).set_index("genome").loc[order]

fig, axes = plt.subplots(
    1, 2,
    figsize=(12, 12),
    sharey=True
)

for ax, qc, n in [
    (axes[0], q32, 32),
    (axes[1], q16, 16)
]:
    ax.barh(
        np.arange(48),
        qc["missing_percent"],
        color=[
            colors[meta.loc[g, "clade"]]
            for g in order
        ]
    )

    mean = qc["missing_percent"].mean()

    ax.axvline(
        mean,
        color="black",
        linestyle="--",
        label=f"Mean: {mean:.2f}%"
    )

    ax.set_xlim(0, 52)
    ax.set_xlabel("Missing alignment sites (%)")
    ax.set_title(f"{n} SCGs")
    ax.legend(frameon=False)
    boundaries(ax)

axes[0].set_yticks(range(48))
axes[0].set_yticklabels(
    meta.loc[order, "genome_id"],
    fontsize=7
)
axes[0].invert_yaxis()

fig.suptitle("Missing data in concatenated alignments")

save(fig, "PHY05_alignment_missing_data")

# ==================================================
# PHY06 - ANNOTATED PHYLOGENOMIC TREE
# ==================================================

tree = Phylo.read(
    trees / "Polaribacter_48genomes_32SCG.treefile",
    "newick"
)

assert len(tree.get_terminals()) == 48

assert {
    t.name for t in tree.get_terminals()
} == set(meta.index)

# Preserve the original Newick orientation.
# The displayed tree does not imply a biological root.

tree.ladderize()

def label_func(node):
    if node.is_terminal():
        g = node.name
        suffix = (
            " [isolate]"
            if meta.loc[g, "genome_type"].lower() != "mag"
            else ""
        )
        return meta.loc[g, "genome_id"] + suffix
    return None

label_colors = {
    label_func(t): colors[meta.loc[t.name, "clade"]]
    for t in tree.get_terminals()
}

def support_label(node):
    if node.is_terminal() or node is tree.root:
        return None

    value = str(node.name or "")

    try:
        a, b = map(float, value.split("/"))
        if a >= 80 and b >= 95:
            return value
    except ValueError:
        pass

    return None

fig, ax = plt.subplots(figsize=(13, 16))

Phylo.draw(
    tree,
    axes=ax,
    do_show=False,
    label_func=label_func,
    label_colors=label_colors,
    branch_labels=support_label,
    show_confidence=False
)

ax.set_title(
    "Maximum-likelihood phylogeny of Polaribacter\n"
    "32 single-copy markers; 4,807 amino-acid sites"
)

ax.set_xlabel("Substitutions per site")
ax.set_ylabel("")
ax.set_yticks([])

ax.legend(
    handles=[
        Patch(color=colors[c], label=c)
        for c in clades
    ],
    loc="lower left",
    frameon=False
)

fig.text(
    0.5, 0.015,
    "Unrooted inference shown in rectangular layout. "
    "Branch labels: SH-aLRT / UFBoot (>=80 / >=95).",
    ha="center",
    fontsize=9
)

save(fig, "PHY06_phylogenomic_tree_32SCG")

# ==================================================
# PHY07 - PHYLOGENOMIC SENSITIVITY
# ==================================================

sens = pd.read_csv(
    p / "phylogenomic_sensitivity_clades.tsv",
    sep="\t"
)

rf = pd.read_csv(
    p / "phylogenomic_RF_comparison.tsv",
    sep="\t"
)

def parse_support(series):
    return np.array([
        [float(v) for v in str(s).split("/")]
        for s in series
    ])

s32 = parse_support(sens["support_32SCG"])
s16 = parse_support(sens["support_16SCG"])

fig, axes = plt.subplots(
    1, 2,
    figsize=(12, 5)
)

x = np.arange(len(sens))
w = 0.35

for ax, k, title, cutoff in [
    (axes[0], 0, "SH-aLRT support", 80),
    (axes[1], 1, "Ultrafast bootstrap support", 95)
]:
    ax.bar(
        x-w/2, s32[:, k], w,
        color="#4477AA", label="32 SCGs"
    )

    ax.bar(
        x+w/2, s16[:, k], w,
        color="#CCBB44", label="16 SCGs"
    )

    ax.axhline(
        cutoff,
        color="#CC6677",
        linestyle="--"
    )

    ax.set_xticks(x)
    ax.set_xticklabels(
        sens["clade"],
        rotation=30
    )

    ax.set_ylim(0, 108)
    ax.set_ylabel("Branch support (%)")
    ax.set_title(title)
    ax.legend(frameon=False)

r = rf.loc[
    rf["comparison"] == "All_internal_splits"
].iloc[0]

fig.suptitle(
    "Sensitivity of clade recovery to marker selection"
)

fig.text(
    0.5, -0.04,
    f"Shared internal splits: {r['shared_splits']:.0f}; "
    f"RF distance: {r['RF_distance']:.0f}; "
    f"normalized RF: {r['RF_normalized']:.2f}.",
    ha="center"
)

save(fig, "PHY07_phylogenomic_sensitivity")

print("\nAll seven phylogenomic figures generated.")
