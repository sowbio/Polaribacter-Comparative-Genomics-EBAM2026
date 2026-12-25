from pathlib import Path
import pandas as pd
import sqlite3

root = Path("07_pangenome")
outdir = root / "statistics/single_copy_core"

storage_db = (
    root / "genomes_storage"
    / "Polaribacter_48-GENOMES.db"
)

sources = [
    "COG24_FUNCTION",
    "COG24_CATEGORY",
    "KOfam"
]

print("========== LOADING SCG DATA ==========")

members = pd.read_csv(
    outdir / "PAN_single_copy_core_members.tsv",
    sep="\t"
)

summary = pd.read_csv(
    outdir / "PAN_single_copy_core_summary.tsv",
    sep="\t"
)

assert len(members) == 3648
assert len(summary) == 76

assert members["gene_cluster_id"].nunique() == 76
assert members["genome_name"].nunique() == 48

assert not members.duplicated([
    "genome_name",
    "gene_caller_id"
]).any()

assert members.groupby(
    "gene_cluster_id"
).size().eq(48).all()

assert members["partial"].sum() == 86

print("SCG input validation: PASS")

print("\n========== FUNCTION EXTRACTION ==========")

with sqlite3.connect(
    storage_db.resolve().as_uri() + "?mode=ro",
    uri=True
) as con:

    annotations = pd.read_sql_query(
        """
        SELECT genome_name,
               gene_callers_id AS gene_caller_id,
               source,
               accession,
               function,
               e_value
        FROM gene_function_calls
        WHERE source IN (
            'COG24_FUNCTION',
            'COG24_CATEGORY',
            'KOfam'
        )
        """,
        con
    )

assert set(annotations["source"]) == set(sources)

assert not annotations.duplicated([
    "genome_name",
    "gene_caller_id",
    "source"
]).any()

scg_annotations = members.merge(
    annotations,
    on=["genome_name", "gene_caller_id"],
    how="inner",
    validate="one_to_many"
)

assert not scg_annotations.duplicated([
    "genome_name",
    "gene_caller_id",
    "source"
]).any()

assert len(scg_annotations) <= 3648 * 3

assert scg_annotations["accession"].notna().all()
assert scg_annotations["function"].notna().all()

print("Annotation extraction: PASS")
print("Annotation rows:", len(scg_annotations))

print("\n========== ANNOTATION COVERAGE ==========")

coverage_records = []

for source in sources:

    sub = scg_annotations[
        scg_annotations["source"] == source
    ]

    annotated = len(sub)

    clusters = sub["gene_cluster_id"].nunique()

    coverage_records.append({
        "source": source,
        "total_proteins": 3648,
        "annotated_proteins": annotated,
        "unannotated_proteins": 3648 - annotated,
        "protein_coverage_pct": 100 * annotated / 3648,
        "total_clusters": 76,
        "annotated_clusters": clusters,
        "cluster_coverage_pct": 100 * clusters / 76
    })

coverage = pd.DataFrame(coverage_records)

print(coverage.round(2).to_string(index=False))

print("\n========== FUNCTIONAL CONSENSUS ==========")

records = []
alternative_records = []

for cluster_id in sorted(
    members["gene_cluster_id"].unique()
):

    for source in sources:

        sub = scg_annotations[
            (scg_annotations["gene_cluster_id"] == cluster_id)
            & (scg_annotations["source"] == source)
        ]

        n = len(sub)

        record = {
            "gene_cluster_id": cluster_id,
            "source": source,
            "total_proteins": 48,
            "annotated_proteins": n,
            "annotation_coverage_pct": 100 * n / 48,
            "distinct_accessions": 0,
            "consensus_accession": "",
            "consensus_function": "",
            "consensus_support": 0,
            "agreement_annotated_pct": float("nan"),
            "support_all_proteins_pct": 0.0,
            "consensus_status": "Unannotated"
        }

        if n > 0:

            counts = sub["accession"].value_counts()

            max_count = int(counts.max())

            winners = sorted(
                counts[counts == max_count].index.tolist()
            )

            functions = sorted(
                sub.loc[
                    sub["accession"].isin(winners),
                    "function"
                ].unique().tolist()
            )

            record.update({
                "distinct_accessions": len(counts),
                "consensus_accession": " | ".join(winners),
                "consensus_function": " | ".join(functions),
                "consensus_support": max_count,
                "agreement_annotated_pct": 100 * max_count / n,
                "support_all_proteins_pct": 100 * max_count / 48,
                "consensus_status": (
                    "Tie" if len(winners) > 1
                    else "Unanimous" if len(counts) == 1
                    else "Majority" if max_count > n / 2
                    else "Plurality"
                )
            })

            for accession, group in sub.groupby("accession"):

                alternative_records.append({
                    "gene_cluster_id": cluster_id,
                    "source": source,
                    "accession": accession,
                    "function": " | ".join(
                        sorted(group["function"].unique())
                    ),
                    "support": len(group),
                    "support_annotated_pct": (
                        100 * len(group) / n
                    ),
                    "support_all_proteins_pct": (
                        100 * len(group) / 48
                    )
                })

        records.append(record)

consensus = pd.DataFrame(records)
alternatives = pd.DataFrame(alternative_records)

assert len(consensus) == 76 * 3

assert not consensus.duplicated([
    "gene_cluster_id", "source"
]).any()

assert consensus["annotated_proteins"].sum() == len(
    scg_annotations
)

assert alternatives["support"].sum() == len(
    scg_annotations
)

print("\n========== CONSENSUS STATUS ==========")

status = pd.crosstab(
    consensus["source"],
    consensus["consensus_status"]
)

assert status.sum(axis=1).eq(76).all()

print(status.to_string())

print("\n========== COG FUNCTION CONSENSUS ==========")

cols = [
    "gene_cluster_id",
    "consensus_accession",
    "consensus_function",
    "annotated_proteins",
    "agreement_annotated_pct",
    "consensus_status"
]

print(
    consensus.loc[
        consensus["source"] == "COG24_FUNCTION",
        cols
    ].round(2).to_string(index=False)
)

print("\n========== KEGG FUNCTION CONSENSUS ==========")

print(
    consensus.loc[
        consensus["source"] == "KOfam",
        cols
    ].round(2).to_string(index=False)
)

print("\n========== PROTEIN QUALITY ==========")

quality = summary.copy()

quality["length_cv_pct"] = (
    100 * quality["sd_protein_length"]
    / quality["mean_protein_length"]
)

quality["min_max_length_ratio"] = (
    quality["min_protein_length"]
    / quality["max_protein_length"]
)

quality["no_partial_genes"] = (
    quality["partial_genes"] == 0
)

# Exploratory quality criterion, not a universal standard.
quality["length_ratio_ge_80pct"] = (
    quality["min_max_length_ratio"] >= 0.80
)

quality["passes_preliminary_quality"] = (
    quality["no_partial_genes"]
    & quality["length_ratio_ge_80pct"]
)

print(
    "SCGs without partial genes:",
    quality["no_partial_genes"].sum()
)

print(
    "SCGs containing partial genes:",
    (~quality["no_partial_genes"]).sum()
)

print(
    "SCGs with min/max length ratio >= 0.80:",
    quality["length_ratio_ge_80pct"].sum()
)

print(
    "SCGs passing preliminary quality:",
    quality["passes_preliminary_quality"].sum()
)

print("\n========== EXPORT ==========")

outputs = {
    "PAN_SCG_functional_annotations.tsv": scg_annotations,
    "PAN_SCG_annotation_coverage.tsv": coverage,
    "PAN_SCG_functional_consensus.tsv": consensus,
    "PAN_SCG_functional_alternatives.tsv": alternatives,
    "PAN_SCG_protein_quality.tsv": quality
}

for filename, frame in outputs.items():

    frame.to_csv(
        outdir / filename,
        sep="\t",
        index=False,
        float_format="%.6f"
    )

    print(f"{filename}: {len(frame)} rows")

print("\n========== FINAL VALIDATION ==========")

print("SCG clusters: 76")
print("SCG proteins: 3648")
print("Annotation sources: 3")
print("Cluster-source combinations: 228")
print("Annotation count consistency: PASS")
print("Consensus count consistency: PASS")
print("Exported TSV files: 5")

print("\nPASS : SCG FUNCTIONAL CHARACTERIZATION")
