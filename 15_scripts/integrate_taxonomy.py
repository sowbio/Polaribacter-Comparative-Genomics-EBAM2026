import pandas as pd

qc = pd.read_csv(
    "04_quality_control/genome_QC_master.tsv",
    sep="\t"
)

tax = pd.read_csv(
    "04_quality_control/genome_taxonomy.tsv",
    sep="\t",
    na_values=["None"]
)

assert len(tax) == 48
assert tax["name"].is_unique
assert tax["name"].str.startswith("G").all()

tax["genome_id"] = tax["name"].str[1:]

assert set(qc["genome_id"]) == set(tax["genome_id"])

tax["taxonomic_support_percent"] = (
    100 * tax["supporting_scgs"] /
    tax["total_scgs"]
).round(2)

tax["genus_confirmed"] = (
    tax["t_genus"].eq("Polaribacter")
)

tax["species_resolved"] = (
    tax["t_species"].notna()
)

df = qc.merge(
    tax.drop(columns="name"),
    on="genome_id",
    validate="one_to_one"
)

assert len(df) == 48

df.to_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t",
    index=False,
    na_rep="NA"
)

summary = df.groupby(
    ["genome_type", "clade"]
).agg(
    n_genomes=("genome_id", "count"),
    genus_confirmed=("genus_confirmed", "sum"),
    species_resolved=("species_resolved", "sum"),
    mean_scgs=("total_scgs", "mean"),
    mean_support=("taxonomic_support_percent", "mean")
).round(2)

summary.to_csv(
    "04_quality_control/taxonomy_summary.tsv",
    sep="\t"
)

unresolved = df.loc[
    ~df["genus_confirmed"],
    [
        "genome_id",
        "clade",
        "completeness",
        "redundancy",
        "total_scgs",
        "supporting_scgs",
        "t_class",
        "t_order",
        "t_family",
        "t_genus"
    ]
]

unresolved.to_csv(
    "04_quality_control/taxonomy_unresolved.tsv",
    sep="\t",
    index=False,
    na_rep="NA"
)

print("Total genomes:", len(df))
print("Polaribacter:", df["genus_confirmed"].sum())
print("Unresolved genus:", len(unresolved))
print("Resolved species:", df["species_resolved"].sum())

print("\nTaxonomic summary:")
print(summary.to_string())

print("\nUnresolved genomes:")
print(unresolved.to_string(index=False))

print("\nTaxonomy integration completed.")
