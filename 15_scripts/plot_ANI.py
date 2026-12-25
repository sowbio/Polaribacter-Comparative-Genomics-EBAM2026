from pathlib import Path
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd
import numpy as np
import seaborn as sns

# ==================================================
# 1. CONFIGURATION
# ==================================================

mat = Path("06_ani/matrix")
stat = Path("06_ani/statistics")
out = Path("13_figures/WP2_ANI")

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

clades = list(colors)[:6]

meta = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
).set_index("genome_id")

order = sorted(
    meta.index,
    key=lambda g: (
        list(colors).index(meta.loc[g, "clade"]),
        g
    )
)

ani = pd.read_csv(
    mat / "ANI_symmetric_mean_matrix.tsv",
    sep="\t",
    index_col=0
).loc[order, order]

af = pd.read_csv(
    mat / "AF_symmetric_min_matrix.tsv",
    sep="\t",
    index_col=0
).loc[order, order]

pairs = pd.read_csv(
    stat / "ANI_unique_genome_pairs.tsv",
    sep="\t"
)

assert ani.shape == (48, 48)
assert af.shape == (48, 48)
assert len(pairs) == 1128
assert np.allclose(ani, ani.T)
assert np.allclose(af, af.T)

rng = np.random.default_rng(42)

def save(fig, name):
    for fmt in ["PDF", "SVG", "PNG"]:
        fig.savefig(
            out / fmt / f"{name}.{fmt.lower()}",
            bbox_inches="tight",
            dpi=600
        )
    plt.close(fig)
    print("Saved:", name)

def annotate_heatmap(ax):

    for label, genome in zip(
        ax.get_xticklabels(), order
    ):
        label.set_color(
            colors[meta.loc[genome, "clade"]]
        )

    for label, genome in zip(
        ax.get_yticklabels(), order
    ):
        label.set_color(
            colors[meta.loc[genome, "clade"]]
        )

    groups = meta.loc[order, "clade"].tolist()

    for i in range(1, len(groups)):
        if groups[i] != groups[i-1]:
            ax.axhline(i, color="black", lw=0.8)
            ax.axvline(i, color="black", lw=0.8)

    ax.legend(
        handles=[
            Patch(color=colors[c], label=c)
            for c in colors
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=4,
        frameon=False
    )

# ==================================================
# ANI01 - FULL ANI HEATMAP
# ==================================================

fig, ax = plt.subplots(figsize=(15, 13))

sns.heatmap(
    ani,
    cmap="viridis",
    vmin=75,
    vmax=100,
    square=True,
    xticklabels=True,
    yticklabels=True,
    cbar_kws={"label": "Mean reciprocal ANI (%)"},
    ax=ax
)

ax.tick_params(axis="both", labelsize=7)
ax.set_xticklabels(ax.get_xticklabels(), rotation=90)
ax.set_yticklabels(ax.get_yticklabels(), rotation=0)

annotate_heatmap(ax)

ax.set_xlabel("")
ax.set_ylabel("")
ax.set_title(
    "Average nucleotide identity among 48 genomes"
)

save(fig, "ANI01_genome_ANI_heatmap")

# ==================================================
# ANI02 - INTRA AND INTER CLADE DISTRIBUTIONS
# ==================================================

fig, axes = plt.subplots(
    1, 2,
    figsize=(13, 5),
    gridspec_kw={"width_ratios": [2, 1]}
)

intra = pairs[
    pairs["clade_comparison"] == "Intra-clade"
]

for i, c in enumerate(clades):

    values = intra.loc[
        intra["clade_A"] == c,
        "ANI_mean"
    ].values

    bp = axes[0].boxplot(
        values,
        positions=[i],
        widths=0.5,
        patch_artist=True,
        showfliers=False
    )

    bp["boxes"][0].set_facecolor(colors[c])
    bp["boxes"][0].set_alpha(0.5)

    axes[0].scatter(
        i + rng.uniform(-0.15, 0.15, len(values)),
        values,
        color=colors[c],
        s=15,
        alpha=0.8
    )

axes[0].set_xticks(range(6))
axes[0].set_xticklabels(clades)
axes[0].set_ylim(94, 100.3)
axes[0].set_title("Within-clade ANI")
axes[0].set_ylabel("ANI (%)")
axes[0].axhline(95, color="#CC3344", ls="--")

categories = [
    "Intra-clade",
    "Inter-clade",
    "Unassigned"
]

data = [
    pairs.loc[
        pairs["clade_comparison"] == c,
        "ANI_mean"
    ].values
    for c in categories
]

bp = axes[1].boxplot(
    data,
    patch_artist=True,
    showfliers=False
)

for patch, color in zip(
    bp["boxes"],
    ["#228833", "#4477AA", "#888888"]
):
    patch.set_facecolor(color)
    patch.set_alpha(0.6)

for i, values in enumerate(data, start=1):
    axes[1].scatter(
        i + rng.uniform(-0.15, 0.15, len(values)),
        values,
        s=7,
        color="#444444",
        alpha=0.25
    )

axes[1].set_xticks([1, 2, 3])
axes[1].set_xticklabels(
    categories, rotation=25
)
axes[1].axhline(95, color="#CC3344", ls="--")
axes[1].set_ylim(75, 101)
axes[1].set_ylabel("ANI (%)")
axes[1].set_title("All pair categories")

fig.tight_layout()

save(fig, "ANI02_intra_inter_clade_distribution")

# ==================================================
# ANI03 - ALIGNMENT FRACTION HEATMAP
# ==================================================

fig, ax = plt.subplots(figsize=(15, 13))

sns.heatmap(
    af,
    cmap="viridis",
    vmin=0,
    vmax=100,
    square=True,
    xticklabels=True,
    yticklabels=True,
    cbar_kws={"label": "Minimum reciprocal AF (%)"},
    ax=ax
)

ax.tick_params(axis="both", labelsize=7)
ax.set_xticklabels(ax.get_xticklabels(), rotation=90)
ax.set_yticklabels(ax.get_yticklabels(), rotation=0)

annotate_heatmap(ax)

ax.set_xlabel("")
ax.set_ylabel("")
ax.set_title("Reciprocal alignment fraction")

save(fig, "ANI03_alignment_fraction_heatmap")

# ==================================================
# ANI04 - ANI VERSUS ALIGNMENT FRACTION
# ==================================================

fig, ax = plt.subplots(figsize=(9, 6))

focus = (
    (pairs["clade_A"] == "2-a")
    & (pairs["clade_B"] == "2-b")
)

groups = [
    (
        pairs[
            (pairs["clade_comparison"] == "Inter-clade")
            & ~focus
        ],
        "#4477AA",
        "Other inter-clade pairs"
    ),
    (
        pairs[
            pairs["clade_comparison"] == "Unassigned"
        ],
        "#888888",
        "Pairs involving unassigned isolates"
    ),
    (
        pairs[focus],
        "#CCBB44",
        "2-a versus 2-b"
    ),
    (
        intra,
        "#228833",
        "Intra-clade pairs"
    )
]

for subset, color, label in groups:

    ax.scatter(
        subset["ANI_mean"],
        subset["AF_min"],
        color=color,
        alpha=0.65,
        s=22,
        edgecolors="none",
        label=f"{label} (n={len(subset)})"
    )

ax.axvline(
    95,
    color="#CC3344",
    linestyle="--",
    label="95% ANI"
)

ax.set_xlim(75, 101)
ax.set_ylim(0, 103)
ax.set_xlabel("Mean reciprocal ANI (%)")
ax.set_ylabel("Minimum reciprocal AF (%)")
ax.set_title("Relationship between ANI and alignment fraction")
ax.legend(frameon=False, loc="upper left", fontsize=8)

save(fig, "ANI04_ANI_vs_alignment_fraction")

# ==================================================
# ANI05 - QUALITY SENSITIVITY
# ==================================================

fig, axes = plt.subplots(
    1, 2,
    figsize=(11, 5)
)

subsets = [
    ("All 48", set(meta.index)),
    ("Filtered 43", set(
        meta.index[meta["pass_filtered"]]
    )),
    ("Strict 27", set(
        meta.index[meta["pass_strict"]]
    ))
]

for i, (label, genomes) in enumerate(subsets):

    subset = pairs[
        focus
        & pairs["genome_A"].isin(genomes)
        & pairs["genome_B"].isin(genomes)
    ]

    for ax, column in [
        (axes[0], "ANI_mean"),
        (axes[1], "AF_min")
    ]:

        values = subset[column].values

        ax.scatter(
            i + rng.uniform(-0.12, 0.12, len(values)),
            values,
            color="#4477AA",
            alpha=0.5,
            s=18
        )

        ax.errorbar(
            i,
            values.mean(),
            yerr=[
                [values.mean()-values.min()],
                [values.max()-values.mean()]
            ],
            fmt="o",
            color="black",
            capsize=5,
            zorder=5
        )

        ax.set_xticks(range(3))
        ax.set_xticklabels(
            ["All 48", "Filtered 43", "Strict 27"]
        )

axes[0].axhline(95, color="#CC3344", ls="--")
axes[0].set_ylim(89.5, 96)
axes[0].set_ylabel("ANI (%)")
axes[0].set_title("Nucleotide identity")

axes[1].set_ylim(50, 100)
axes[1].set_ylabel("Minimum reciprocal AF (%)")
axes[1].set_title("Alignment fraction")

fig.suptitle(
    "Quality sensitivity of 2-a versus 2-b comparisons"
)

fig.text(
    0.5, -0.03,
    "Black points: means; bars: observed ranges. "
    "Subsets contain 44, 32 and 18 genome pairs.",
    ha="center",
    fontsize=9
)

fig.tight_layout()

save(fig, "ANI05_genome_quality_sensitivity")

# ==================================================
# ANI06 - CLADE LEVEL ANI MATRIX
# ==================================================

matrix = pd.DataFrame(
    np.nan,
    index=clades,
    columns=clades
)

assigned = pairs[
    pairs["clade_comparison"] != "Unassigned"
]

for (a, b), group in assigned.groupby(
    ["clade_A", "clade_B"]
):

    value = group["ANI_mean"].mean()

    matrix.loc[a, b] = value
    matrix.loc[b, a] = value

assert not matrix.isna().any().any()

matrix.to_csv(
    stat / "ANI_clade_mean_matrix.tsv",
    sep="\t"
)

fig, ax = plt.subplots(figsize=(7, 6))

sns.heatmap(
    matrix,
    annot=True,
    fmt=".2f",
    cmap="viridis",
    vmin=75,
    vmax=100,
    square=True,
    linewidths=0.7,
    linecolor="white",
    cbar_kws={"label": "Mean ANI (%)"},
    ax=ax
)

for label in ax.get_xticklabels():
    label.set_color(colors[label.get_text()])

for label in ax.get_yticklabels():
    label.set_color(colors[label.get_text()])

ax.set_yticklabels(ax.get_yticklabels(), rotation=0)

ax.set_title("Genomic similarity within and between clades")

fig.text(
    0.5, -0.02,
    "Diagonal: within-clade means, excluding self comparisons.",
    ha="center",
    fontsize=9
)

save(fig, "ANI06_clade_mean_ANI_matrix")

print("\nAll six ANI figures generated.")
