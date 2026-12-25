import pandas as pd

meta = pd.read_csv(
    "00_metadata/polaribacter_all_genomes.tsv",
    sep="\t"
)

stats = pd.read_csv(
    "04_quality_control/genome_statistics.tsv",
    sep="\t"
)

genes = pd.read_csv(
    "04_quality_control/gene_calling_statistics.tsv",
    sep="\t"
)

qc = pd.read_csv(
    "04_quality_control/genome_completeness.tsv",
    sep="\t"
)

qc = qc.rename(columns={
    "genome name": "genome_id",
    "% completion": "completeness",
    "% redundancy": "redundancy",
    "total length": "qc_total_length",
    "confidence": "domain_confidence"
})

qc["genome_id"] = qc["genome_id"].str[1:]

df = meta.merge(
    stats.drop(columns=[
        "accession", "clade", "genome_type"
    ]),
    on="genome_id",
    validate="one_to_one"
)

df = df.merge(
    genes[[
        "genome_id",
        "num_genes",
        "genes_per_Mbp",
        "database_integrity"
    ]],
    on="genome_id",
    validate="one_to_one"
)

df = df.merge(
    qc,
    on="genome_id",
    validate="one_to_one"
)

assert len(df) == 48
assert df["genome_id"].is_unique

assert (
    df["genome_size_bp"] == df["qc_total_length"]
).all()

df["estimated_genome_size_Mbp"] = (
    df["genome_size_bp"] / 1e6 /
    (df["completeness"] / 100)
).round(3)

df["pass_filtered"] = (
    (df["completeness"] > 69) &
    (df["redundancy"] < 5)
)

df["pass_strict"] = (
    (df["completeness"] >= 90) &
    (df["redundancy"] < 5)
)

df.to_csv(
    "04_quality_control/genome_QC_master.tsv",
    sep="\t",
    index=False
)

print("Total genomes:", len(df))
print("Filtered dataset:", df["pass_filtered"].sum())
print("Strict dataset:", df["pass_strict"].sum())

print("\nSummary by clade:")

mags = df[df["genome_type"] == "MAG"]

summary = mags.groupby("clade").agg(
    n=("genome_id", "count"),
    mean_completeness=("completeness", "mean"),
    mean_redundancy=("redundancy", "mean"),
    mean_assembly_Mbp=("genome_size_Mbp", "mean"),
    mean_estimated_Mbp=("estimated_genome_size_Mbp", "mean"),
    mean_genes=("num_genes", "mean"),
    n_filtered=("pass_filtered", "sum"),
    n_strict=("pass_strict", "sum")
).round(3)

summary.to_csv(
    "04_quality_control/QC_summary_by_clade.tsv",
    sep="\t"
)

print(summary.to_string())

external = pd.read_csv(
    "00_metadata/external-genomes.tsv",
    sep="\t"
)

assert set(external["name"]) == set("G" + df["genome_id"])

for label, criterion in [
    ("filtered", "pass_filtered"),
    ("strict", "pass_strict")
]:
    names = "G" + df.loc[df[criterion], "genome_id"]

    subset = external[
        external["name"].isin(names)
    ]

    subset.to_csv(
        f"00_metadata/external-genomes_{label}.tsv",
        sep="\t",
        index=False
    )

    print(f"\nDataset {label}: {len(subset)} genomes")

print("\nQC integration completed.")
