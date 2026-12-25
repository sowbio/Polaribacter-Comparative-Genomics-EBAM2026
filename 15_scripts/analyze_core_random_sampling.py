from pathlib import Path
import pandas as pd
import numpy as np

root = Path("07_pangenome")
outdir = root / "sensitivity/core_genome"

N_ITER = 1000
SEED = 42

rng = np.random.default_rng(SEED)

print("========== LOADING DATA ==========")

qc = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

mapping = pd.read_csv(
    root / "metadata/pan_genome_ID_mapping.tsv",
    sep="\t"
)

qc = qc.merge(
    mapping[["genome_id", "name"]],
    on="genome_id",
    validate="one_to_one"
)

copies = pd.read_csv(
    root / "statistics/composition"
    / "PAN_cluster_genome_copy_numbers.tsv",
    sep="\t"
)

matrix = copies.pivot(
    index="gene_cluster_id",
    columns="genome_name",
    values="copy_number"
).fillna(0).astype(int)

assert matrix.shape == (9312, 48)
assert matrix.to_numpy().sum() == 106539
assert set(matrix.columns) == set(qc["name"])
assert len(qc) == 48

presence = matrix.to_numpy() > 0

column_index = {
    name: i
    for i, name in enumerate(matrix.columns)
}

assert presence.all(axis=1).sum() == 270

for col in ["pass_filtered", "pass_strict"]:

    values = qc[col].astype(str).str.lower()

    assert values.isin(["true", "false"]).all()

    qc[col] = values == "true"

assert qc["pass_filtered"].sum() == 43
assert qc["pass_strict"].sum() == 27

qc["genome_type"] = (
    qc["genome_type"].str.lower()
)

qc["stratum"] = (
    qc["clade"].fillna("unassigned")
    + "|" + qc["genome_type"]
)

mag = qc["genome_type"] == "mag"

assert mag.sum() == 41

print("Input validation: PASS")

print("\n========== SAMPLING DESIGN ==========")

designs = [
    (
        "Filtered_43",
        qc,
        qc[qc["pass_filtered"]],
        415
    ),
    (
        "Strict_27",
        qc,
        qc[qc["pass_strict"]],
        916
    ),
    (
        "MAG_filtered_36",
        qc[mag],
        qc[mag & qc["pass_filtered"]],
        431
    ),
    (
        "MAG_strict_20",
        qc[mag],
        qc[mag & qc["pass_strict"]],
        950
    )
]

def get_indices(data):

    return np.array([
        column_index[name]
        for name in data["name"]
    ], dtype=int)


def core_size(indices):

    return int(
        presence[:, indices].all(axis=1).sum()
    )


records = []
summaries = []

for label, population, target, expected in designs:

    n = len(target)

    observed = core_size(
        get_indices(target)
    )

    assert observed == expected

    pool = get_indices(population)

    strata = []

    for group, selected in target.groupby("stratum"):

        candidates = population[
            population["stratum"] == group
        ]

        assert len(candidates) >= len(selected)

        strata.append((
            get_indices(candidates),
            len(selected)
        ))

    print(
        f"\n{label} | "
        f"population={len(population)} | "
        f"sample={n} | "
        f"observed={observed}"
    )

    for mode in ["Random", "Stratified"]:

        values = []

        for iteration in range(1, N_ITER + 1):

            if mode == "Random":

                selected = rng.choice(
                    pool,
                    size=n,
                    replace=False
                )

            else:

                selected = np.concatenate([
                    rng.choice(
                        candidates,
                        size=count,
                        replace=False
                    )
                    for candidates, count in strata
                ])

            assert len(selected) == n
            assert len(np.unique(selected)) == n

            value = core_size(selected)

            assert value >= 270

            values.append(value)

            records.append({
                "dataset": label,
                "sampling_mode": mode,
                "iteration": iteration,
                "sample_size": n,
                "core_strict": value
            })

        values = np.array(values)

        mean = values.mean()

        exceedances = int(
            (values >= observed).sum()
        )

        summaries.append({
            "dataset": label,
            "sampling_mode": mode,
            "population_size": len(population),
            "sample_size": n,
            "iterations": N_ITER,
            "observed_core": observed,
            "random_mean": mean,
            "random_median": np.median(values),
            "random_sd": values.std(ddof=1),
            "random_min": values.min(),
            "random_max": values.max(),
            "random_q025": np.quantile(values, 0.025),
            "random_q975": np.quantile(values, 0.975),
            "observed_minus_mean": observed - mean,
            "observed_to_mean_ratio": observed / mean,
            "exceedances": exceedances,
            "empirical_upper_tail": (
                (exceedances + 1) / (N_ITER + 1)
            )
        })

        print(
            f"{mode} | "
            f"mean={mean:.2f} | "
            f"median={np.median(values):.2f} | "
            f"min={values.min()} | "
            f"max={values.max()} | "
            f"observed={observed}"
        )

results = pd.DataFrame(records)
summary = pd.DataFrame(summaries)

assert len(results) == 8000
assert len(summary) == 8

assert not results.duplicated([
    "dataset",
    "sampling_mode",
    "iteration"
]).any()

print("\n========== SUMMARY ==========")

print(summary.round(4).to_string(index=False))

print("\n========== EXPORT ==========")

results.to_csv(
    outdir / "PAN_core_random_iterations.tsv",
    sep="\t",
    index=False
)

summary.to_csv(
    outdir / "PAN_core_random_summary.tsv",
    sep="\t",
    index=False,
    float_format="%.8f"
)

print("\n========== FINAL VALIDATION ==========")
print("Sampling designs: 4")
print("Sampling modes: 2")
print("Total iterations: 8000")
print("Observed core reference: PASS")
print("Sampling without replacement: PASS")
print("Random seed:", SEED)
print("Exported TSV files: 2")

print("\nPASS : CORE RANDOM SAMPLING")
