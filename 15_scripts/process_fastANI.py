from pathlib import Path
from itertools import combinations
import pandas as pd
import numpy as np

raw = Path("06_ani/raw")
mat = Path("06_ani/matrix")
stat = Path("06_ani/statistics")

# 1. Load FastANI results

df = pd.read_csv(
    raw / "Polaribacter_48genomes_fastANI.tsv",
    sep=r"\s+",
    header=None,
    names=[
        "query_path",
        "reference_path",
        "ANI",
        "mapped_fragments",
        "total_fragments"
    ]
)

df["query"] = df["query_path"].map(
    lambda x: Path(x).stem
)

df["reference"] = df["reference_path"].map(
    lambda x: Path(x).stem
)

# 2. Load metadata

meta = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
).set_index("genome_id")

assert len(meta) == 48
assert meta.index.is_unique

order = sorted(
    meta.index,
    key=lambda g: (
        str(meta.loc[g, "clade"]),
        g
    )
)

# 3. Quality control

assert len(df) == 2304

assert not df.duplicated(
    ["query", "reference"]
).any()

assert set(df["query"]) == set(meta.index)
assert set(df["reference"]) == set(meta.index)

assert df["ANI"].between(0, 100).all()

assert (df["total_fragments"] > 0).all()

assert (df["mapped_fragments"] > 0).all()

assert (
    df["mapped_fragments"] <= df["total_fragments"]
).all()

# 4. Alignment fraction

df["AF_percent"] = (
    100 * df["mapped_fragments"]
    / df["total_fragments"]
)

df["query_clade"] = df["query"].map(
    meta["clade"]
)

df["reference_clade"] = df["reference"].map(
    meta["clade"]
)

df.to_csv(
    stat / "fastANI_directional_results.tsv",
    sep="\t",
    index=False
)

# 5. Directional matrices

ani = df.pivot(
    index="query",
    columns="reference",
    values="ANI"
).reindex(index=order, columns=order)

af = df.pivot(
    index="query",
    columns="reference",
    values="AF_percent"
).reindex(index=order, columns=order)

assert ani.shape == (48, 48)
assert af.shape == (48, 48)

assert not ani.isna().any().any()
assert not af.isna().any().any()

ani.to_csv(
    mat / "ANI_directional_matrix.tsv",
    sep="\t"
)

af.to_csv(
    mat / "AF_directional_matrix.tsv",
    sep="\t"
)

# 6. Symmetric matrices

ani_mean = (ani + ani.T) / 2

af_min = pd.DataFrame(
    np.minimum(af.values, af.T.values),
    index=order,
    columns=order
)

ani_mean.to_csv(
    mat / "ANI_symmetric_mean_matrix.tsv",
    sep="\t"
)

af_min.to_csv(
    mat / "AF_symmetric_min_matrix.tsv",
    sep="\t"
)

# 7. Unique genome pairs

rows = []

for a, b in combinations(order, 2):

    ca = meta.loc[a, "clade"]
    cb = meta.loc[b, "clade"]

    rows.append({
        "genome_A": a,
        "genome_B": b,
        "clade_A": ca,
        "clade_B": cb,
        "type_A": meta.loc[a, "genome_type"],
        "type_B": meta.loc[b, "genome_type"],
        "completeness_A": meta.loc[a, "completeness"],
        "completeness_B": meta.loc[b, "completeness"],
        "ANI_A_to_B": ani.loc[a, b],
        "ANI_B_to_A": ani.loc[b, a],
        "ANI_mean": ani_mean.loc[a, b],
        "ANI_difference": abs(
            ani.loc[a, b] - ani.loc[b, a]
        ),
        "AF_A_to_B": af.loc[a, b],
        "AF_B_to_A": af.loc[b, a],
        "AF_min": af_min.loc[a, b],
        "AF_max": max(
            af.loc[a, b], af.loc[b, a]
        ),
        "clade_comparison": (
            "Unassigned"
            if ca == "unassigned" or cb == "unassigned"
            else "Intra-clade"
            if ca == cb
            else "Inter-clade"
        )
    })

pairs = pd.DataFrame(rows)

assert len(pairs) == 1128

pairs.to_csv(
    stat / "ANI_unique_genome_pairs.tsv",
    sep="\t",
    index=False
)

# 8. Global statistics

print("=== FASTANI VALIDATION ===")
print("Genomes:", len(meta))
print("Directional results:", len(df))
print("Unique pairs:", len(pairs))
print("Missing comparisons:", ani.isna().sum().sum())

print("\n=== SELF COMPARISONS ===")
print("Minimum self ANI:", np.diag(ani).min())
print("Maximum self ANI:", np.diag(ani).max())
print("Minimum self AF:", np.diag(af).min())

print("\n=== ANI STATISTICS ===")
print(pairs["ANI_mean"].describe())

print("\n=== AF STATISTICS ===")
print(pairs["AF_min"].describe())

print("\n=== DIRECTIONAL ANI DIFFERENCES ===")
print(pairs["ANI_difference"].describe())

print("\n=== PAIR CATEGORIES ===")
print(pairs["clade_comparison"].value_counts())

# 9. Intra-clade statistics

intra = pairs[
    pairs["clade_comparison"] == "Intra-clade"
]

summary = intra.groupby("clade_A").agg(
    pairs=("ANI_mean", "size"),
    ANI_min=("ANI_mean", "min"),
    ANI_mean=("ANI_mean", "mean"),
    ANI_median=("ANI_mean", "median"),
    ANI_max=("ANI_mean", "max"),
    AF_min=("AF_min", "min"),
    AF_median=("AF_min", "median")
)

summary.to_csv(
    stat / "ANI_intra_clade_summary.tsv",
    sep="\t"
)

print("\n=== INTRA-CLADE STATISTICS ===")
print(summary.round(4).to_string())

# 10. Inter-clade statistics

inter = pairs[
    pairs["clade_comparison"] == "Inter-clade"
]

summary_inter = inter.groupby(
    ["clade_A", "clade_B"]
).agg(
    pairs=("ANI_mean", "size"),
    ANI_min=("ANI_mean", "min"),
    ANI_mean=("ANI_mean", "mean"),
    ANI_median=("ANI_mean", "median"),
    ANI_max=("ANI_mean", "max"),
    AF_min=("AF_min", "min"),
    AF_median=("AF_min", "median")
)

summary_inter.to_csv(
    stat / "ANI_inter_clade_summary.tsv",
    sep="\t"
)

print("\n=== INTER-CLADE STATISTICS ===")
print(summary_inter.round(4).to_string())

# 11. Focus on 2-a and 2-b

focus = pairs[
    (
        (pairs["clade_A"] == "2-a")
        & (pairs["clade_B"] == "2-b")
    )
    |
    (
        (pairs["clade_A"] == "2-b")
        & (pairs["clade_B"] == "2-a")
    )
]

assert len(focus) == 44

focus.to_csv(
    stat / "ANI_clade_2a_vs_2b.tsv",
    sep="\t",
    index=False
)

print("\n=== FOCUS: 2-a VS 2-b ===")

print(
    focus[["ANI_mean", "AF_min", "AF_max"]]
    .describe().round(4).to_string()
)

print("\nFastANI processing completed.")
