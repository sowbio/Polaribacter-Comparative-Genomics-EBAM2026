from pathlib import Path
from math import comb
import sqlite3
import hashlib
import time
import numpy as np
import pandas as pd
from scipy.stats import linregress

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path("07_pangenome")
OUT = ROOT / "statistics/rarefaction"
FIG = Path("13_figures/WP3_rarefaction")

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

ITERATIONS = 1000
SEED = 42

rng = np.random.default_rng(SEED)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

CL_COLORS = dict(zip(
    CLADES,
    ["#4477AA", "#66CCEE", "#228833",
     "#CCBB44", "#EE6677", "#AA3377"]
))

GLOBAL_DATASETS = [
    "Global_48",
    "Filtered_43",
    "Strict_27",
    "MAG_only_41",
    "MAG_filtered_36",
    "MAG_strict_20",
    "Assigned_clades_44"
]

GLOBAL_COLORS = dict(zip(
    GLOBAL_DATASETS,
    ["#4477AA", "#66CCEE", "#228833",
     "#CCBB44", "#EE6677", "#AA3377",
     "#666666"]
))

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

START = time.time()

exports = []
figures = []
database_hashes = {}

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

    print(f"EXPORT: {name} | {len(df)} rows")

def save(fig, name):
    for fmt in ["PDF", "SVG", "PNG"]:

        path = FIG / fmt / f"{name}.{fmt.lower()}"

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

def load_pan(path):

    assert path.is_file(), path

    database_hashes[path] = checksum(path)

    with sqlite3.connect(
        path.resolve().as_uri() + "?mode=ro",
        uri=True
    ) as con:

        assert con.execute(
            "PRAGMA integrity_check"
        ).fetchone()[0] == "ok"

        members = pd.read_sql_query(
            """
            SELECT gene_cluster_id,
                   genome_name,
                   gene_caller_id
            FROM gene_clusters
            """,
            con
        )

    assert not members.empty

    assert not members.duplicated([
        "genome_name", "gene_caller_id"
    ]).any()

    matrix = pd.crosstab(
        members["gene_cluster_id"],
        members["genome_name"]
    )

    assert matrix.to_numpy().sum() == len(members)

    return matrix.gt(0)

# ============================================================
# WP3.09A - INPUT VALIDATION
# ============================================================

section("WP3.09A - INPUT VALIDATION")

global_matrix = load_pan(
    ROOT / "global/Polaribacter_48/"
    "Polaribacter_48-PAN.db"
)

assert global_matrix.shape == (9312, 48)

assert global_matrix.to_numpy().sum() == 101764

assert global_matrix.all(axis=1).sum() == 270

membership = pd.read_csv(
    ROOT / "sensitivity/core_genome/"
    "PAN_core_sensitivity_genomes.tsv",
    sep="\t"
)

global_baseline = pd.read_csv(
    ROOT / "sensitivity/core_genome/"
    "PAN_core_sensitivity_summary.tsv",
    sep="\t"
).set_index("dataset")

local_baseline = pd.read_csv(
    ROOT / "clade_pangenomes/statistics/"
    "PAN_independent_clade_summary.tsv",
    sep="\t"
).set_index("clade")

datasets = {}
dataset_records = []

for name in GLOBAL_DATASETS:

    genomes = membership.loc[
        membership["dataset"].eq(name),
        "genome_name"
    ].tolist()

    assert len(genomes) == len(set(genomes))
    assert set(genomes) <= set(global_matrix.columns)

    matrix = global_matrix[genomes].copy()

    matrix = matrix.loc[matrix.any(axis=1)]

    expected = global_baseline.loc[name]

    assert matrix.shape[1] == expected["genomes"]

    assert matrix.shape[0] == expected[
        "pangenome_clusters"
    ]

    assert matrix.all(axis=1).sum() == expected[
        "core_strict"
    ]

    datasets[name] = matrix

    dataset_records.append({
        "dataset": name,
        "clustering": "Global",
        "genomes": matrix.shape[1],
        "pangenome_clusters": matrix.shape[0],
        "core_strict": int(
            matrix.all(axis=1).sum()
        )
    })

for clade in CLADES:

    project = "Polaribacter_" + clade.replace("-", "_")

    path = (
        ROOT / "clade_pangenomes" /
        f"Clade_{clade}" / "PAN" /
        f"{project}-PAN.db"
    )

    matrix = load_pan(path)

    expected = local_baseline.loc[clade]

    assert matrix.shape[1] == expected["genomes"]

    assert matrix.shape[0] == expected[
        "independent_pangenome"
    ]

    assert matrix.all(axis=1).sum() == expected[
        "independent_core"
    ]

    name = f"Clade_{clade}"

    datasets[name] = matrix

    dataset_records.append({
        "dataset": name,
        "clustering": "Independent",
        "genomes": matrix.shape[1],
        "pangenome_clusters": matrix.shape[0],
        "core_strict": int(
            matrix.all(axis=1).sum()
        )
    })

assert len(datasets) == 13

dataset_summary = pd.DataFrame(dataset_records)

print(dataset_summary.to_string(index=False))

export(
    dataset_summary,
    "RARE_dataset_inventory.tsv"
)

print("PASS : WP3.09A")

# ============================================================
# EXACT COMBINATORIAL EXPECTATIONS
# ============================================================

def choose(n, k):
    if k < 0 or n < k:
        return 0
    return comb(int(n), int(k))

def exact_curves(matrix):

    total_clusters, N = matrix.shape

    frequencies = matrix.sum(axis=1).to_numpy()

    histogram = np.bincount(
        frequencies.astype(int),
        minlength=N + 1
    )

    pan = []
    core = []

    for n in range(1, N + 1):

        denominator = choose(N, n)

        expected_pan = 0.0
        expected_core = 0.0

        for f in range(1, N + 1):

            if histogram[f] == 0:
                continue

            absent_probability = (
                choose(N - f, n) /
                denominator
            )

            core_probability = (
                choose(f, n) /
                denominator
            )

            expected_pan += histogram[f] * (
                1 - absent_probability
            )

            expected_core += (
                histogram[f] * core_probability
            )

        pan.append(expected_pan)
        core.append(expected_core)

    pan = np.asarray(pan)
    core = np.asarray(core)

    new = np.diff(
        np.concatenate(([0.0], pan))
    )

    assert np.isclose(pan[-1], total_clusters)

    assert np.isclose(
        core[-1],
        matrix.all(axis=1).sum()
    )

    assert np.isclose(
        pan[0],
        matrix.sum(axis=0).mean()
    )

    assert np.isclose(pan[0], core[0])

    assert np.all(np.diff(pan) >= -1e-8)
    assert np.all(np.diff(core) <= 1e-8)

    return pan, core, new

# ============================================================
# WP3.09B/C/D - RANDOM ACCUMULATION CURVES
# ============================================================

section("WP3.09B/C/D - RAREFACTION")

curve_records = []
raw_records = []
exact_results = {}

for name, matrix in datasets.items():

    arr = matrix.to_numpy(dtype=bool)

    G, N = arr.shape

    pan_runs = np.zeros(
        (ITERATIONS, N), dtype=np.int32
    )

    core_runs = np.zeros_like(pan_runs)

    for i in range(ITERATIONS):

        order = rng.permutation(N)

        union = np.zeros(G, dtype=bool)

        intersection = np.ones(
            G, dtype=bool
        )

        for j, genome in enumerate(order):

            union |= arr[:, genome]

            intersection &= arr[:, genome]

            pan_runs[i, j] = union.sum()

            core_runs[i, j] = intersection.sum()

    new_runs = np.diff(
        pan_runs,
        axis=1,
        prepend=0
    )

    assert np.all(pan_runs[:, -1] == G)

    assert np.all(
        core_runs[:, -1] ==
        matrix.all(axis=1).sum()
    )

    assert np.all(new_runs >= 0)

    assert np.all(
        np.diff(core_runs, axis=1) <= 0
    )

    assert np.array_equal(
        pan_runs[:, 0],
        core_runs[:, 0]
    )

    exact_pan, exact_core, exact_new = (
        exact_curves(matrix)
    )

    exact_results[name] = {
        "pan": exact_pan,
        "core": exact_core,
        "new": exact_new
    }

    for metric, runs, exact in [
        ("Pangenome", pan_runs, exact_pan),
        ("Core", core_runs, exact_core),
        ("New_clusters", new_runs, exact_new)
    ]:

        for j in range(N):

            values = runs[:, j]

            sd = values.std(ddof=1)

            mean = values.mean()

            mc_se = sd / np.sqrt(ITERATIONS)

            deviation = abs(mean - exact[j])

            # Diagnostic of Monte Carlo agreement
            # with exact combinatorial expectation.

            assert deviation <= (
                6 * mc_se + 1e-7
            ), (name, metric, j + 1)

            curve_records.append({
                "dataset": name,
                "metric": metric,
                "genomes_added": j + 1,
                "iterations": ITERATIONS,
                "exact_expectation": exact[j],
                "mean": mean,
                "sd": sd,
                "median": np.median(values),
                "minimum": values.min(),
                "maximum": values.max(),
                "q025": np.quantile(values, 0.025),
                "q975": np.quantile(values, 0.975),
                "monte_carlo_se": mc_se
            })

    raw_records.append(pd.DataFrame({
        "dataset": name,
        "iteration": np.repeat(
            np.arange(1, ITERATIONS + 1), N
        ),
        "genomes_added": np.tile(
            np.arange(1, N + 1), ITERATIONS
        ),
        "pangenome_clusters": pan_runs.ravel(),
        "core_clusters": core_runs.ravel(),
        "new_clusters": new_runs.ravel()
    }))

    print(
        f"{name}: {N} genomes | "
        f"{G} clusters | "
        f"{ITERATIONS} permutations | PASS"
    )

curves = pd.DataFrame(curve_records)

raw = pd.concat(
    raw_records, ignore_index=True
)

assert len(raw) == (
    ITERATIONS *
    dataset_summary["genomes"].sum()
)

export(
    curves,
    "RARE_curve_summary.tsv"
)

export(
    raw,
    "RARE_permutation_results.tsv"
)

print("PASS : WP3.09B")
print("PASS : WP3.09C")
print("PASS : WP3.09D")

# ============================================================
# WP3.09E - HEAPS LAW AND POWER-LAW FITS
# ============================================================

section("WP3.09E - HEAPS LAW")

def power_fit(x, y):

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)

    valid = (
        np.isfinite(x) &
        np.isfinite(y) &
        (x > 0) &
        (y > 0)
    )

    x = x[valid]
    y = y[valid]

    if len(x) < 3:

        return {
            "coefficient": np.nan,
            "exponent": np.nan,
            "r2_log": np.nan,
            "rmse_original": np.nan,
            "points": len(x)
        }

    fit = linregress(
        np.log(x),
        np.log(y)
    )

    coefficient = np.exp(fit.intercept)

    predicted = coefficient * x ** fit.slope

    return {
        "coefficient": coefficient,
        "exponent": fit.slope,
        "r2_log": fit.rvalue ** 2,
        "rmse_original": np.sqrt(
            np.mean((y - predicted) ** 2)
        ),
        "points": len(x)
    }

fit_records = []
prediction_records = []
growth_records = []

for name, values in exact_results.items():

    N = len(values["pan"])

    n = np.arange(1, N + 1)

    # Exclude first genome from marginal Heaps fit:
    # its complete repertoire is not a typical increment.

    for minimum_n in [2, 3, 5]:

        mask = n >= minimum_n

        fit = power_fit(
            n[mask],
            values["new"][mask]
        )

        alpha = -fit["exponent"]

        if not np.isfinite(alpha):

            interpretation = "Insufficient_points"

        elif alpha <= 1:

            interpretation = "Open_model_compatible"

        else:

            interpretation = "Closed_model_compatible"

        fit_records.append({
            "dataset": name,
            "model": "Marginal_Heaps",
            "minimum_genomes": minimum_n,
            "coefficient": fit["coefficient"],
            "alpha": alpha,
            "gamma": np.nan,
            "r2_log": fit["r2_log"],
            "rmse_original": fit["rmse_original"],
            "points": fit["points"],
            "interpretation": interpretation,
            "small_sample_warning": N < 12
        })

        if minimum_n == 2 and np.isfinite(alpha):

            predicted = (
                fit["coefficient"] *
                n[mask].astype(float) ** (-alpha)
            )

            for k, value in zip(
                n[mask], predicted
            ):

                prediction_records.append({
                    "dataset": name,
                    "model": "Marginal_Heaps",
                    "genomes_added": k,
                    "predicted_clusters": value
                })

    cumulative = power_fit(
        n,
        values["pan"]
    )

    gamma = cumulative["exponent"]

    fit_records.append({
        "dataset": name,
        "model": "Cumulative_power",
        "minimum_genomes": 1,
        "coefficient": cumulative["coefficient"],
        "alpha": np.nan,
        "gamma": gamma,
        "r2_log": cumulative["r2_log"],
        "rmse_original": cumulative["rmse_original"],
        "points": cumulative["points"],
        "interpretation": "Descriptive_growth",
        "small_sample_warning": N < 12
    })

    predicted = (
        cumulative["coefficient"] *
        n.astype(float) ** gamma
    )

    for k, value in zip(n, predicted):

        prediction_records.append({
            "dataset": name,
            "model": "Cumulative_power",
            "genomes_added": k,
            "predicted_clusters": value
        })

    growth_records.append({
        "dataset": name,
        "genomes": N,
        "first_genome_mean_clusters":
            values["pan"][0],
        "final_pangenome":
            values["pan"][-1],
        "final_core":
            values["core"][-1],
        "last_genome_expected_new_clusters":
            values["new"][-1],
        "mean_last_three_increments":
            values["new"][-3:].mean(),
        "last_increment_pct_of_pangenome":
            100 * values["new"][-1] /
            values["pan"][-1],
        "core_retention_pct":
            100 * values["core"][-1] /
            values["core"][0]
    })

fits = pd.DataFrame(fit_records)

predictions = pd.DataFrame(
    prediction_records
)

growth = pd.DataFrame(growth_records)

assert len(fits) == 52
assert len(growth) == 13

export(
    fits,
    "RARE_heaps_model_fits.tsv"
)

export(
    predictions,
    "RARE_model_predictions.tsv"
)

export(
    growth,
    "RARE_growth_summary.tsv"
)

primary = fits[
    fits["model"].eq("Marginal_Heaps") &
    fits["minimum_genomes"].eq(2)
].copy()

print(primary[[
    "dataset",
    "coefficient",
    "alpha",
    "r2_log",
    "points",
    "interpretation"
]].round(4).to_string(index=False))

print("PASS : WP3.09E")

# ============================================================
# WP3.09F - QUALITY SENSITIVITY
# ============================================================

section("WP3.09F - QUALITY SENSITIVITY")

sensitivity = growth.merge(
    primary[[
        "dataset",
        "alpha",
        "r2_log",
        "interpretation"
    ]],
    on="dataset",
    validate="one_to_one"
)

sensitivity = sensitivity[
    sensitivity["dataset"].isin(
        GLOBAL_DATASETS
    )
].copy()

# Compare at equal sampling depth.
# All seven global subsets contain >=20 genomes.

depth_records = []

for name in GLOBAL_DATASETS:

    values = exact_results[name]

    for n in [5, 10, 15, 20]:

        depth_records.append({
            "dataset": name,
            "sampling_depth": n,
            "expected_pangenome":
                values["pan"][n - 1],
            "expected_core":
                values["core"][n - 1],
            "expected_new_clusters":
                values["new"][n - 1]
        })

equal_depth = pd.DataFrame(depth_records)

assert len(equal_depth) == 28

export(
    sensitivity,
    "RARE_quality_sensitivity.tsv"
)

export(
    equal_depth,
    "RARE_equal_sampling_depth.tsv"
)

print(
    sensitivity.round(4)
    .to_string(index=False)
)

print("PASS : WP3.09F")

# ============================================================
# WP3.09G - FINAL VALIDATION
# ============================================================

section("WP3.09G - VALIDATION")

for name, matrix in datasets.items():

    N = matrix.shape[1]
    G = matrix.shape[0]

    values = exact_results[name]

    # Independent analytical endpoint:
    # expected new families in the final genome
    # = genome-specific families / number of genomes.

    unique_clusters = int(
        matrix.sum(axis=1).eq(1).sum()
    )

    assert np.isclose(
        values["new"][-1],
        unique_clusters / N
    )

    assert np.isclose(
        values["new"].sum(),
        G
    )

    assert np.isclose(
        values["pan"][-1],
        G
    )

    assert np.isclose(
        values["core"][-1],
        matrix.all(axis=1).sum()
    )

    print(
        f"{name}: analytical endpoints PASS"
    )

for path, original in database_hashes.items():

    assert checksum(path) == original

    print("Database unchanged:", path)

print("PASS : WP3.09G")

# ============================================================
# WP3.09H - FIGURES
# ============================================================

section("WP3.09H - SCIENTIFIC FIGURES")

def draw_curve(
    ax, name, metric, color,
    label=None, interval=True
):

    d = curves[
        curves["dataset"].eq(name) &
        curves["metric"].eq(metric)
    ].sort_values("genomes_added")

    x = d["genomes_added"].to_numpy(
        dtype=float
    )

    y = d["exact_expectation"].to_numpy(
        dtype=float
    )

    ax.plot(
        x, y,
        color=color,
        linewidth=2,
        label=label or name
    )

    if interval:

        ax.fill_between(
            x,
            d["q025"].to_numpy(dtype=float),
            d["q975"].to_numpy(dtype=float),
            color=color,
            alpha=0.12
        )

    ax.set_xlabel("Genomes sampled")
    ax.grid(alpha=0.15)

# ------------------------------------------------------------
# RAR01 - Global accumulation
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(9, 6))

draw_curve(
    ax, "Global_48",
    "Pangenome", "#4477AA",
    "Pangenome"
)

draw_curve(
    ax, "Global_48",
    "Core", "#EE6677",
    "Strict core"
)

ax.set_ylabel("Gene clusters")
ax.set_title("Global Polaribacter rarefaction")
ax.legend()

save(fig, "RAR01_global_rarefaction")

# ------------------------------------------------------------
# RAR02 - Global new gene clusters
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(9, 6))

draw_curve(
    ax, "Global_48",
    "New_clusters", "#228833",
    "Expected new clusters"
)

d = predictions[
    predictions["dataset"].eq("Global_48") &
    predictions["model"].eq("Marginal_Heaps")
]

ax.plot(
    d["genomes_added"],
    d["predicted_clusters"],
    color="#AA3377",
    linestyle="--",
    label="Heaps model"
)

ax.set_yscale("log")
ax.set_ylabel("New gene clusters (log scale)")
ax.set_title("Discovery of new gene families")
ax.legend()

save(fig, "RAR02_global_new_clusters")

# ------------------------------------------------------------
# RAR03 - Global quality sensitivity
# ------------------------------------------------------------

fig, axes = plt.subplots(
    1, 2, figsize=(15, 6)
)

for ax, metric in zip(
    axes, ["Pangenome", "Core"]
):

    for name in GLOBAL_DATASETS:

        draw_curve(
            ax, name, metric,
            GLOBAL_COLORS[name],
            interval=False
        )

    ax.set_ylabel("Gene clusters")
    ax.set_title(metric)

axes[1].legend(fontsize=8)

fig.tight_layout()

save(fig, "RAR03_quality_sensitivity")

# ------------------------------------------------------------
# RAR04 - Independent clade rarefaction
# ------------------------------------------------------------

fig, axes = plt.subplots(
    2, 3, figsize=(14, 9)
)

for ax, clade in zip(axes.flat, CLADES):

    name = f"Clade_{clade}"

    draw_curve(
        ax, name, "Pangenome",
        CL_COLORS[clade],
        "Pangenome"
    )

    draw_curve(
        ax, name, "Core",
        "#444444",
        "Strict core"
    )

    ax.set_title(
        f"Clade {clade} "
        f"(n={datasets[name].shape[1]})"
    )

    ax.set_ylabel("Gene clusters")

    ax.set_xticks(
        np.arange(
            1, datasets[name].shape[1] + 1
        )
    )

axes[0, 0].legend(fontsize=8)

fig.tight_layout()

save(fig, "RAR04_clade_rarefaction")

# ------------------------------------------------------------
# RAR05 - New clusters by clade
# ------------------------------------------------------------

fig, axes = plt.subplots(
    2, 3, figsize=(14, 9)
)

for ax, clade in zip(axes.flat, CLADES):

    name = f"Clade_{clade}"

    draw_curve(
        ax, name, "New_clusters",
        CL_COLORS[clade],
        "Expected new clusters"
    )

    d = predictions[
        predictions["dataset"].eq(name) &
        predictions["model"].eq(
            "Marginal_Heaps"
        )
    ]

    ax.plot(
        d["genomes_added"],
        d["predicted_clusters"],
        color="#444444",
        linestyle="--",
        label="Heaps fit"
    )

    ax.set_title(f"Clade {clade}")
    ax.set_ylabel("New gene clusters")

axes[0, 0].legend(fontsize=8)

fig.tight_layout()

save(fig, "RAR05_clade_new_clusters")

# ------------------------------------------------------------
# RAR06 - Heaps alpha estimates
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(12, 6))

p = primary.set_index("dataset").loc[
    list(datasets)
]

x = np.arange(len(p))

colors = [
    GLOBAL_COLORS.get(
        name,
        CL_COLORS.get(
            name.replace("Clade_", ""),
            "#888888"
        )
    )
    for name in p.index
]

ax.bar(x, p["alpha"], color=colors)

ax.axhline(
    1, color="#444444",
    linestyle="--",
    label="Model boundary: alpha = 1"
)

ax.set_xticks(x)

ax.set_xticklabels(
    p.index,
    rotation=45,
    ha="right"
)

ax.set_ylabel("Heaps exponent alpha")
ax.set_title("Descriptive Heaps model estimates")
ax.legend()
ax.grid(axis="y", alpha=0.15)

fig.tight_layout()

save(fig, "RAR06_heaps_alpha")

# ------------------------------------------------------------
# RAR07 - Equal sampling depth
# ------------------------------------------------------------

fig, axes = plt.subplots(
    1, 2, figsize=(14, 6)
)

for ax, metric in [
    (axes[0], "expected_pangenome"),
    (axes[1], "expected_core")
]:

    for name in GLOBAL_DATASETS:

        d = equal_depth[
            equal_depth["dataset"].eq(name)
        ]

        ax.plot(
            d["sampling_depth"],
            d[metric],
            marker="o",
            color=GLOBAL_COLORS[name],
            label=name
        )

    ax.set_xlabel("Equal sampling depth")
    ax.set_ylabel("Expected gene clusters")
    ax.set_title(metric.replace("_", " "))
    ax.grid(alpha=0.15)

axes[1].legend(fontsize=8)

fig.tight_layout()

save(fig, "RAR07_equal_sampling_depth")

# ------------------------------------------------------------
# RAR08 - Last genome contribution
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(12, 6))

d = growth.set_index("dataset").loc[
    list(datasets)
]

ax.bar(
    np.arange(len(d)),
    d["last_genome_expected_new_clusters"],
    color=colors
)

ax.set_xticks(np.arange(len(d)))

ax.set_xticklabels(
    d.index,
    rotation=45,
    ha="right"
)

ax.set_ylabel("Expected new gene clusters")
ax.set_title("Contribution of the final sampled genome")
ax.grid(axis="y", alpha=0.15)

fig.tight_layout()

save(fig, "RAR08_final_genome_contribution")

# ============================================================
# FINAL AUDIT
# ============================================================

section("FINAL WP3.09 AUDIT")

assert len(exports) == 8
assert len(figures) == 8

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

print("\n========== SCIENTIFIC SUMMARY ==========")

print(
    growth.round(4).to_string(index=False)
)

print("\n========== HEAPS PRIMARY FITS ==========")

print(primary[[
    "dataset",
    "alpha",
    "r2_log",
    "points",
    "interpretation"
]].round(4).to_string(index=False))

print("\n========== FINAL TOTALS ==========")

print("Datasets:", len(datasets))
print("Permutations per dataset:", ITERATIONS)
print("Total permutations:", ITERATIONS * len(datasets))
print("Random seed:", SEED)
print("TSV tables:", len(exports))
print("Scientific figures:", len(figures))
print("Graphic files:", len(figures) * 3)
print("Databases modified: none")

print(
    "Execution time:",
    round(time.time() - START, 2),
    "seconds"
)

for stage in "ABCDEFGH":
    print(f"WP3.09{stage}: PASS")

print("\nPASS : WP3.09 COMPLETE")
