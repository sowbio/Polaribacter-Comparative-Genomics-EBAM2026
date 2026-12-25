from pathlib import Path
from collections import defaultdict
import re
import pandas as pd

ROOT = Path("09_cazymes")
RAW = ROOT / "WP5_02_annotation"
OUT = ROOT / "WP5_03_classification"

OUT.mkdir(parents=True, exist_ok=True)

def save(df, name):
    df.to_csv(OUT / name, sep="\t", index=False)
    print(f"{name}: {len(df)} rows")

print("=== A - Load annotation overview ===")

overview = RAW / "overview.tsv"

if not overview.exists():
    overview = RAW / "overview.txt"

df = pd.read_csv(
    overview,
    sep="\t",
    dtype=str,
    keep_default_na=False
)

print("Overview columns:", df.columns.tolist())

def normalize(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())

def find_col(aliases):
    cols = [
        c for c in df.columns
        if normalize(c) in aliases
    ]
    assert len(cols) == 1, (aliases, cols)
    return cols[0]

id_col = find_col({
    "geneid", "proteinid", "gene", "queryid"
})

method_cols = {
    "DIAMOND": find_col({"diamond"}),
    "HMM": find_col({"hmm", "hmmer", "dbcanhmm"}),
    "dbCANsub": find_col({
        "dbcansub", "dbcansubhmm", "dbcan_sub"
    })
}

df = df.rename(columns={id_col: "protein_id"})

assert df["protein_id"].is_unique
assert len(df) > 0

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

assert mapping["protein_id"].is_unique
assert meta["genome_name"].is_unique

assert set(df["protein_id"]).issubset(
    set(mapping["protein_id"])
)

print("Overview proteins:", len(df))

print("=== B - Extract CAZyme family evidence ===")

pattern = re.compile(
    r"(?<![A-Za-z0-9])"
    r"(GH|PL|CE|GT|CBM|AA)([0-9]+)"
    r"(?:_[0-9]+)?"
)

evidence = []
unparsed = []

for _, row in df.iterrows():

    pid = row["protein_id"]

    for method, col in method_cols.items():

        value = row[col].strip()

        if value.lower() in {
            "", "-", "na", "nan", "none", "null"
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

assert evidence, "No CAZyme family extracted"

ev = pd.DataFrame(evidence)

ev = ev.drop_duplicates(
    ["protein_id", "method", "family"]
)

save(ev, "CAZY_method_evidence.tsv")

print("Unparsed annotations:", len(unparsed))

assert not unparsed, (
    "Unexpected annotation format. "
    "Review CAZY_unparsed_annotations.tsv"
)

print("=== C - Family-level consensus ===")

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
    fam["family"].str.extract(r"^([A-Z]+)")
)

fam["high_confidence_family"] = (
    fam["n_methods"] >= 2
)

fam["degradative_class"] = (
    fam["CAZyme_class"].isin(["GH", "PL", "CE"])
)

protein_support = (
    ev.groupby("protein_id")["method"]
    .nunique()
    .rename("protein_n_methods")
    .reset_index()
)

fam = fam.merge(
    protein_support,
    on="protein_id",
    validate="many_to_one"
)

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

assert fam["genome_name"].notna().all()

save(fam, "CAZY_all_family_associations.tsv")

hc = fam[
    fam["high_confidence_family"]
].copy()

assert len(hc) > 0

save(
    hc,
    "CAZY_high_confidence_family_associations.tsv"
)

save(
    fam[fam["n_methods"] == 1],
    "CAZY_single_method_family_associations.tsv"
)

print("=== D - Protein-level concordance ===")

proteins = mapping.merge(
    protein_support,
    on="protein_id",
    how="left",
    validate="one_to_one"
)

proteins["protein_n_methods"] = (
    proteins["protein_n_methods"]
    .fillna(0).astype(int)
)

proteins["high_confidence_protein"] = (
    proteins["protein_n_methods"] >= 2
)

proteins["has_consensus_family"] = (
    proteins["protein_id"].isin(hc["protein_id"])
)

proteins["multi_method_without_family_consensus"] = (
    proteins["high_confidence_protein"]
    & ~proteins["has_consensus_family"]
)

save(
    proteins,
    "CAZY_all_protein_confidence.tsv"
)

save(
    proteins[
        proteins["multi_method_without_family_consensus"]
    ],
    "CAZY_family_discordant_proteins.tsv"
)

assert len(proteins) == 106541

print("=== E - Class and family inventories ===")

summary = []

for dataset, table in [
    ("All_candidates", fam),
    ("Family_consensus", hc)
]:

    for cls in ["GH", "PL", "CE", "GT", "CBM", "AA"]:

        sub = table[table["CAZyme_class"] == cls]

        summary.append({
            "dataset": dataset,
            "CAZyme_class": cls,
            "unique_proteins": sub["protein_id"].nunique(),
            "unique_families": sub["family"].nunique(),
            "protein_family_associations": len(sub)
        })

summary = pd.DataFrame(summary)

save(summary, "CAZY_class_summary.tsv")

print(summary.to_string(index=False))

family_summary = (
    hc.groupby(["CAZyme_class", "family"])
    .agg(
        unique_proteins=("protein_id", "nunique"),
        genomes_present=("genome_name", "nunique")
    )
    .reset_index()
)

save(
    family_summary,
    "CAZY_family_inventory.tsv"
)

print("=== F - Genome-level inventory ===")

counts = (
    hc.groupby("genome_name")["protein_id"]
    .nunique()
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
    genomes["CAZyme_proteins"]
    .fillna(0).astype(int)
)

assert len(genomes) == 48

save(genomes, "CAZY_genome_inventory.tsv")

print("=== G - Final classification audit ===")

audit = {
    "Input_proteins": len(proteins),
    "Input_genomes": len(genomes),
    "Overview_proteins": len(df),
    "Any_method_proteins": fam["protein_id"].nunique(),
    "Two_or_more_methods_proteins": int(
        proteins["high_confidence_protein"].sum()
    ),
    "Consensus_family_proteins": hc["protein_id"].nunique(),
    "Consensus_families": hc["family"].nunique(),
    "Consensus_protein_family_pairs": len(hc),
    "Discordant_multi_method_proteins": int(
        proteins[
            "multi_method_without_family_consensus"
        ].sum()
    ),
    "Degradative_GH_PL_CE_proteins": hc.loc[
        hc["degradative_class"], "protein_id"
    ].nunique(),
    "Unparsed_annotations": len(unparsed)
}

for key, value in audit.items():
    print(f"{key}: {value}")

save(
    pd.DataFrame(
        audit.items(),
        columns=["metric", "value"]
    ),
    "CAZY_classification_audit.tsv"
)

print("WP5.03: PASS")
