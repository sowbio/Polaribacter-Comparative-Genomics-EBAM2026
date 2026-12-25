from pathlib import Path
import pandas as pd

p = Path("06_ani/statistics")

df = pd.read_csv(
    p / "ANI_unique_genome_pairs.tsv",
    sep="\t"
)

meta = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
).set_index("genome_id")

assert len(df) == 1128

cols = [
    "genome_A",
    "genome_B",
    "clade_A",
    "clade_B",
    "completeness_A",
    "completeness_B",
    "ANI_mean",
    "AF_min"
]

# 1. Intra-clade ANI below 95%

low = df[
    (df["clade_comparison"] == "Intra-clade")
    & (df["ANI_mean"] < 95)
].sort_values("ANI_mean")

print("=== INTRA-CLADE ANI BELOW 95% ===")
print(low[cols].round(4).to_string(index=False))

low.to_csv(
    p / "ANI_intra_clade_below_95.tsv",
    sep="\t",
    index=False
)

# 2. Inter-clade ANI >= 95%

high = df[
    (df["clade_comparison"] == "Inter-clade")
    & (df["ANI_mean"] >= 95)
]

print("\n=== INTER-CLADE ANI >= 95% ===")
print("Pairs:", len(high))
print(high[cols].round(4).to_string(index=False))

# 3. Potentially redundant genomes

near = df[
    df["ANI_mean"] >= 99
].copy()

near["AF_min_ge_80"] = near["AF_min"] >= 80
near["AF_min_ge_90"] = near["AF_min"] >= 90

near.to_csv(
    p / "ANI_high_identity_pairs.tsv",
    sep="\t",
    index=False
)

print("\n=== HIGH IDENTITY PAIRS ===")
print("ANI >= 99%:", len(near))
print("ANI >= 99% and AF >= 80%:",
      near["AF_min_ge_80"].sum())
print("ANI >= 99% and AF >= 90%:",
      near["AF_min_ge_90"].sum())

print("\n=== HIGH IDENTITY BY CLADE ===")
print(
    near.groupby(
        ["clade_A", "clade_B"]
    ).size().to_string()
)

# 4. Sensitivity to genome quality

rows = []

for label, genomes in [
    ("All_48", set(meta.index)),
    ("Filtered_43", set(
        meta.index[meta["pass_filtered"]]
    )),
    ("Strict_27", set(
        meta.index[meta["pass_strict"]]
    ))
]:

    subset = df[
        df["genome_A"].isin(genomes)
        & df["genome_B"].isin(genomes)
    ]

    print("\n=== QUALITY SUBSET:", label, "===")
    print("Genomes:", len(genomes))
    print("Pairs:", len(subset))

    focus = subset[
        (subset["clade_A"] == "2-a")
        & (subset["clade_B"] == "2-b")
    ]

    print("\n2-a vs 2-b:")
    print(
        focus[["ANI_mean", "AF_min"]]
        .describe().round(4).to_string()
    )

    for (a, b), group in subset.groupby(
        ["clade_A", "clade_B"]
    ):

        rows.append({
            "dataset": label,
            "clade_A": a,
            "clade_B": b,
            "pairs": len(group),
            "ANI_min": group["ANI_mean"].min(),
            "ANI_mean": group["ANI_mean"].mean(),
            "ANI_median": group["ANI_mean"].median(),
            "ANI_max": group["ANI_mean"].max(),
            "AF_median": group["AF_min"].median()
        })

pd.DataFrame(rows).to_csv(
    p / "ANI_quality_sensitivity.tsv",
    sep="\t",
    index=False
)

# 5. Largest directional differences

print("\n=== TOP 10 ANI ASYMMETRIES ===")

print(
    df.nlargest(10, "ANI_difference")[
        cols + [
            "ANI_A_to_B",
            "ANI_B_to_A",
            "ANI_difference"
        ]
    ].round(4).to_string(index=False)
)

print("\nANI audit completed.")
