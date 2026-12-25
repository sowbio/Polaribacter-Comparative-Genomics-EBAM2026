from pathlib import Path
import pandas as pd

root = Path("07_pangenome")
indir = root / "statistics/composition"
outdir = root / "statistics/gene_copies"

outdir.mkdir(parents=True, exist_ok=True)

print("========== LOADING DATA ==========")

copies = pd.read_csv(
    indir / "PAN_cluster_genome_copy_numbers.tsv",
    sep="\t"
)

classification = pd.read_csv(
    indir / "PAN_cluster_classification.tsv",
    sep="\t"
)

mapping = pd.read_csv(
    root / "metadata/pan_genome_ID_mapping.tsv",
    sep="\t"
)

qc = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

assert len(copies) == 101764
assert copies["copy_number"].sum() == 106539
assert copies["copy_number"].ge(1).all()
assert len(classification) == 9312

assert not copies.duplicated([
    "gene_cluster_id", "genome_name"
]).any()

metadata = mapping.merge(
    qc[[
        "genome_id",
        "clade",
        "genome_type",
        "completeness",
        "redundancy"
    ]],
    on="genome_id",
    validate="one_to_one"
).rename(columns={"name": "genome_name"})

assert len(metadata) == 48

data = copies.merge(
    classification[[
        "gene_cluster_id",
        "pan_category"
    ]],
    on="gene_cluster_id",
    validate="many_to_one"
)

data = data.merge(
    metadata[[
        "genome_name",
        "clade",
        "genome_type",
        "completeness",
        "redundancy"
    ]],
    on="genome_name",
    validate="many_to_one"
)

assert len(data) == 101764

data["extra_copies"] = data["copy_number"] - 1
data["multicopy_pair"] = data["copy_number"] > 1

assert data["extra_copies"].sum() == 4775

print("Input validation: PASS")

print("\n========== COPY NUMBER DISTRIBUTION ==========")

distribution = data.groupby(
    "copy_number"
).agg(
    occupied_pairs=("gene_cluster_id", "size"),
    gene_copies=("copy_number", "sum"),
    extra_copies=("extra_copies", "sum")
).reset_index()

distribution["occupied_pair_pct"] = (
    100 * distribution["occupied_pairs"] / len(data)
)

print(distribution.round(4).to_string(index=False))

print("\n========== MULTICOPY CLUSTERS ==========")

clusters = data.groupby([
    "gene_cluster_id",
    "pan_category"
]).agg(
    genomes_present=("genome_name", "nunique"),
    total_gene_copies=("copy_number", "sum"),
    multicopy_genomes=("multicopy_pair", "sum"),
    max_copies_per_genome=("copy_number", "max"),
    extra_copies=("extra_copies", "sum")
).reset_index()

clusters["is_multicopy"] = (
    clusters["multicopy_genomes"] > 0
)

assert len(clusters) == 9312
assert clusters["is_multicopy"].sum() == 1779

multicopy = clusters[
    clusters["is_multicopy"]
].copy()

print("Multicopy clusters:", len(multicopy))

print("\n========== CATEGORY SUMMARY ==========")

category = clusters.groupby(
    "pan_category"
).agg(
    gene_clusters=("gene_cluster_id", "size"),
    multicopy_clusters=("is_multicopy", "sum"),
    gene_copies=("total_gene_copies", "sum"),
    extra_copies=("extra_copies", "sum")
).reset_index()

category["multicopy_cluster_pct"] = (
    100 * category["multicopy_clusters"]
    / category["gene_clusters"]
)

category["extra_copy_pct"] = (
    100 * category["extra_copies"]
    / category["gene_copies"]
)

category["share_of_all_extra_copies_pct"] = (
    100 * category["extra_copies"] / 4775
)

print(category.round(3).to_string(index=False))

print("\n========== PER-GENOME SUMMARY ==========")

genomes = data.groupby(
    "genome_name"
).agg(
    gene_clusters=("gene_cluster_id", "size"),
    gene_copies=("copy_number", "sum"),
    multicopy_clusters=("multicopy_pair", "sum"),
    extra_copies=("extra_copies", "sum"),
    max_copy_number=("copy_number", "max")
).reset_index()

genomes = genomes.merge(
    metadata,
    on="genome_name",
    validate="one_to_one"
)

genomes["multicopy_cluster_pct"] = (
    100 * genomes["multicopy_clusters"]
    / genomes["gene_clusters"]
)

genomes["extra_copy_pct"] = (
    100 * genomes["extra_copies"]
    / genomes["gene_copies"]
)

print(
    genomes[[
        "genome_name",
        "clade",
        "genome_type",
        "completeness",
        "gene_clusters",
        "multicopy_clusters",
        "extra_copies",
        "extra_copy_pct"
    ]].sort_values(
        "extra_copy_pct",
        ascending=False
    ).round(3).to_string(index=False)
)

print("\n========== MAG CLADE SUMMARY ==========")

mags = genomes[
    genomes["genome_type"].astype(str)
    .str.lower().eq("mag")
].copy()

assert len(mags) == 41

clades = mags.groupby(
    "clade"
).agg(
    genomes=("genome_name", "size"),
    mean_completeness=("completeness", "mean"),
    mean_redundancy=("redundancy", "mean"),
    mean_multicopy_clusters=("multicopy_clusters", "mean"),
    mean_extra_copies=("extra_copies", "mean"),
    mean_extra_copy_pct=("extra_copy_pct", "mean"),
    sd_extra_copy_pct=("extra_copy_pct", "std"),
    median_extra_copy_pct=("extra_copy_pct", "median")
).reset_index()

assert len(clades) == 6

print(clades.round(3).to_string(index=False))

print("\n========== TOP 20 MULTICOPY CLUSTERS ==========")

top = multicopy.sort_values(
    ["extra_copies", "gene_cluster_id"],
    ascending=[False, True]
).head(20)

print(top.to_string(index=False))

print("\n========== FINAL VALIDATION ==========")

assert distribution["occupied_pairs"].sum() == 101764
assert distribution["gene_copies"].sum() == 106539
assert distribution["extra_copies"].sum() == 4775

assert category["gene_clusters"].sum() == 9312
assert category["multicopy_clusters"].sum() == 1779
assert category["extra_copies"].sum() == 4775

assert len(genomes) == 48
assert genomes["gene_clusters"].sum() == 101764
assert genomes["gene_copies"].sum() == 106539
assert genomes["extra_copies"].sum() == 4775

assert clades["genomes"].sum() == 41

assert multicopy[
    multicopy["pan_category"] == "Core_strict"
].shape[0] == 194

assert multicopy[
    multicopy["pan_category"] == "Genome_specific"
].shape[0] == 97

print("Copy number consistency: PASS")
print("Category consistency: PASS")
print("Genome consistency: PASS")
print("MAG clade consistency: PASS")

print("\n========== EXPORT ==========")

outputs = {
    "PAN_copy_number_distribution.tsv": distribution,
    "PAN_multicopy_clusters.tsv": multicopy,
    "PAN_copy_number_by_category.tsv": category,
    "PAN_copy_number_by_genome.tsv": genomes,
    "PAN_copy_number_by_MAG_clade.tsv": clades,
    "PAN_top20_multicopy_clusters.tsv": top
}

for filename, frame in outputs.items():
    frame.to_csv(
        outdir / filename,
        sep="\t",
        index=False,
        float_format="%.6f"
    )
    print(f"{filename}: {len(frame)} rows")

print("Exported TSV files: 6")

print("\nPASS : PAN GENE COPY ANALYSIS")
