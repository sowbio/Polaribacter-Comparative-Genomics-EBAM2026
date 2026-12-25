from pathlib import Path
import pandas as pd
import re

ROOT = Path("09_cazymes")
RAW = ROOT / "WP5_02_HMM_annotation"
OUT = ROOT / "WP5_03_HMM_classification"

def save(df, name):
    df.to_csv(OUT / name, sep="\t", index=False)
    print(f"EXPORT: {name} | {len(df)} rows")

mapping = pd.read_csv(
    "07_pangenome/final_exports/tables/"
    "PAN_final_protein_mapping.tsv",
    sep="\t"
)

meta = pd.read_csv(
    "08_functional_annotation/WP4_01_profiles/"
    "FUNC_genome_metadata.tsv",
    sep="\t"
)

assert mapping.protein_id.is_unique
assert meta.genome_name.is_unique
assert len(mapping) == 106541
assert len(meta) == 48

pattern = re.compile(
    r"(?<![A-Za-z0-9])"
    r"(GH|PL|CE|GT|CBM|AA)([0-9]+)"
)

evidence = []
substrates = []
unparsed = []

for method, column in [
    ("hmm", "dbCAN_hmm"),
    ("dbCANsub", "dbCAN_sub")
]:

    df = pd.read_csv(
        RAW / method / "overview.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

    df.columns = df.columns.str.strip()

    print(method, "columns:", df.columns.tolist())

    assert "Gene ID" in df.columns
    assert column in df.columns
    assert df["Gene ID"].is_unique

    assert set(df["Gene ID"]).issubset(
        set(mapping.protein_id)
    )

    for _, row in df.iterrows():

        pid = row["Gene ID"]
        value = row[column].strip()

        if value.lower() in {
            "", "-", "na", "nan", "none"
        }:
            continue

        families = {
            m.group(1) + m.group(2)
            for m in pattern.finditer(value)
        }

        if not families:
            unparsed.append({
                "protein_id": pid,
                "method": method,
                "raw_annotation": value
            })

        for family in sorted(families):
            evidence.append({
                "protein_id": pid,
                "method": method,
                "family": family,
                "raw_annotation": value
            })

        if method == "dbCANsub":
            substrates.append({
                "protein_id": pid,
                "subfamily_annotation": value,
                "substrate_prediction": row.get(
                    "Substrate", "-"
                )
            })

save(
    pd.DataFrame(
        unparsed,
        columns=[
            "protein_id",
            "method",
            "raw_annotation"
        ]
    ),
    "CAZY_unparsed_annotations.tsv"
)

assert not unparsed, "Unexpected annotation format"
assert evidence, "No annotation extracted"

ev = pd.DataFrame(evidence).drop_duplicates()

save(ev, "CAZY_method_evidence.tsv")

fam = (
    ev.groupby(["protein_id", "family"])
    .agg(
        n_methods=("method", "nunique"),
        methods=(
            "method",
            lambda x: ";".join(sorted(set(x)))
        )
    )
    .reset_index()
)

fam["CAZyme_class"] = (
    fam.family.str.extract(r"^([A-Z]+)")
)

fam["HMM_supported"] = fam.methods.str.contains(
    r"(?:^|;)hmm(?:;|$)",
    regex=True
)

fam["dbCANsub_supported"] = fam.methods.str.contains(
    "dbCANsub", regex=False
)

fam["family_concordant"] = (
    fam.HMM_supported & fam.dbCANsub_supported
)

fam["degradative_class"] = (
    fam.CAZyme_class.isin(["GH", "PL", "CE"])
)

fam["evidence_status"] = "dbCANsub_only"

fam.loc[
    fam.HMM_supported,
    "evidence_status"
] = "HMM_only"

fam.loc[
    fam.family_concordant,
    "evidence_status"
] = "HMM_and_dbCANsub"

fam = fam.merge(
    mapping,
    on="protein_id",
    validate="many_to_one"
)

fam = fam.merge(
    meta,
    on="genome_name",
    validate="many_to_one",
    suffixes=("", "_metadata")
)

save(fam, "CAZY_all_family_associations.tsv")

primary = fam[fam.HMM_supported].copy()

consensus = fam[fam.family_concordant].copy()

assert len(primary) > 0

save(
    primary,
    "CAZY_primary_HMM_associations.tsv"
)

save(
    consensus,
    "CAZY_concordant_family_associations.tsv"
)

save(
    fam[fam.evidence_status.eq("dbCANsub_only")],
    "CAZY_dbCANsub_only_associations.tsv"
)

save(
    pd.DataFrame(
        substrates,
        columns=[
            "protein_id",
            "subfamily_annotation",
            "substrate_prediction"
        ]
    ),
    "CAZY_substrate_predictions.tsv"
)

rows = []

for dataset, table in [
    ("Primary_HMM", primary),
    ("Concordant", consensus),
    ("All_candidates", fam)
]:

    for cls in ["GH", "PL", "CE", "GT", "CBM", "AA"]:

        d = table[table.CAZyme_class.eq(cls)]

        rows.append({
            "dataset": dataset,
            "CAZyme_class": cls,
            "unique_proteins": d.protein_id.nunique(),
            "unique_families": d.family.nunique(),
            "protein_family_pairs": len(d)
        })

summary = pd.DataFrame(rows)

save(summary, "CAZY_class_summary.tsv")

print(summary.to_string(index=False))

family_inventory = (
    primary.groupby(["CAZyme_class", "family"])
    .agg(
        unique_proteins=("protein_id", "nunique"),
        genomes_present=("genome_name", "nunique")
    )
    .reset_index()
)

save(
    family_inventory,
    "CAZY_family_inventory.tsv"
)

counts = (
    primary.groupby("genome_name")
    .protein_id.nunique()
    .rename("CAZyme_proteins")
    .reset_index()
)

genomes = meta.merge(
    counts,
    on="genome_name",
    how="left",
    validate="one_to_one"
)

genomes["CAZyme_proteins"] = (
    genomes.CAZyme_proteins.fillna(0).astype(int)
)

assert len(genomes) == 48

save(genomes, "CAZY_genome_inventory.tsv")

audit = pd.DataFrame([
    ["Input_proteins", 106541],
    ["Input_genomes", 48],
    ["Primary_HMM_proteins",
     primary.protein_id.nunique()],
    ["Primary_HMM_families",
     primary.family.nunique()],
    ["Concordant_proteins",
     consensus.protein_id.nunique()],
    ["Concordant_families",
     consensus.family.nunique()],
    ["All_candidate_proteins",
     fam.protein_id.nunique()],
    ["Degradative_GH_PL_CE_proteins",
     primary.loc[
         primary.degradative_class,
         "protein_id"
     ].nunique()],
    ["DIAMOND", "NOT_PERFORMED"],
    ["Unparsed_annotations", len(unparsed)]
], columns=["metric", "value"])

save(audit, "CAZY_classification_audit.tsv")

print(audit.to_string(index=False))

print("PASS: WP5.03 CLASSIFICATION")
