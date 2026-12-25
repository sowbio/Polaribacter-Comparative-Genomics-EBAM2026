from pathlib import Path
import hashlib
import time
import re
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ============================================================
# CONFIGURATION
# ============================================================

START = time.time()

ROOT = Path("07_pangenome/final_exports/tables")

OUT = Path(
    "08_functional_annotation/WP4_01_profiles"
)

FIG = Path(
    "13_figures/WP4_functional_profiles"
)

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(
        parents=True, exist_ok=True
    )

CLADES = [
    "1-a", "1-b", "2-a",
    "2-b", "3-a", "3-b"
]

COLORS = [
    "#4477AA", "#66CCEE",
    "#228833", "#CCBB44",
    "#EE6677", "#AA3377"
]

SOURCES = {
    "COG24_FUNCTION": 82131,
    "COG24_CATEGORY": 82131,
    "COG24_PATHWAY": 29123,
    "KOfam": 57754,
    "KEGG_BRITE": 57631,
    "KEGG_Module": 16701,
    "KEGG_Class": 16701
}

exports = []
figures = []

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

    print(
        f"EXPORT: {name} | "
        f"{len(df)} rows",
        flush=True
    )

def save(fig, name):

    for fmt in ["PDF", "SVG", "PNG"]:

        path = (
            FIG / fmt /
            f"{name}.{fmt.lower()}"
        )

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

# ============================================================
# WP4.01A - INPUT VALIDATION
# ============================================================

section("WP4.01A - INPUT VALIDATION")

paths = {
    "annotations":
        ROOT / "PAN_original_annotations.tsv",

    "proteins":
        ROOT / "PAN_final_protein_mapping.tsv",

    "clusters":
        ROOT / "PAN_final_cluster_master.tsv",

    "quality":
        Path(
            "04_quality_control/"
            "genome_QC_taxonomy_master.tsv"
        ),

    "mapping":
        Path(
            "07_pangenome/metadata/"
            "pan_genome_ID_mapping.tsv"
        )
}

hashes = {
    key: checksum(path)
    for key, path in paths.items()
}

a = pd.read_csv(
    paths["annotations"],
    sep="\t",
    low_memory=False
)

p = pd.read_csv(
    paths["proteins"],
    sep="\t"
)

gc = pd.read_csv(
    paths["clusters"],
    sep="\t"
)

q = pd.read_csv(
    paths["quality"],
    sep="\t"
)

mapping = pd.read_csv(
    paths["mapping"],
    sep="\t"
)

assert len(a) == 342172
assert len(p) == 106541
assert len(gc) == 9312
assert len(q) == 48
assert len(mapping) == 48

assert p["protein_id"].is_unique

assert (
    a["source"].value_counts().to_dict()
    == SOURCES
)

assert set(a["protein_id"]) <= set(
    p["protein_id"]
)

assert q["genome_id"].is_unique

meta = q.merge(
    mapping[["genome_id", "name"]],
    on="genome_id",
    validate="one_to_one"
).rename(columns={
    "name": "genome_name"
})

assert len(meta) == 48

assert meta["genome_name"].is_unique

assert set(meta["genome_name"]) == set(
    p["genome_name"]
)

meta["clade"] = (
    meta["clade"].fillna("Unassigned")
)

meta["is_MAG"] = (
    meta["genome_type"]
    .astype(str)
    .str.upper()
    .eq("MAG")
)

assert meta["is_MAG"].sum() == 41

assert meta["clade"].isin(CLADES).sum() == 44

def bool_column(series):

    values = (
        series.astype(str)
        .str.strip()
        .str.lower()
    )

    assert values.isin([
        "true", "false",
        "1", "0", "1.0", "0.0",
        "yes", "no"
    ]).all()

    return values.isin([
        "true", "1", "1.0", "yes"
    ])

meta["pass_filtered"] = bool_column(
    meta["pass_filtered"]
)

meta["pass_strict"] = bool_column(
    meta["pass_strict"]
)

assert meta["pass_filtered"].sum() == 43
assert meta["pass_strict"].sum() == 27

counts = (
    p.groupby("genome_name")
    .size()
    .rename("total_proteins")
    .reset_index()
)

meta = meta.merge(
    counts,
    on="genome_name",
    validate="one_to_one"
)

assert meta["total_proteins"].sum() == 106541

assert (
    meta["total_proteins"]
    == meta["num_genes"]
).all()

assert meta["genome_size_Mbp"].gt(0).all()

meta = meta[[
    "genome_id",
    "genome_name",
    "clade",
    "genome_type",
    "is_MAG",
    "completeness",
    "redundancy",
    "pass_filtered",
    "pass_strict",
    "genome_size_Mbp",
    "estimated_genome_size_Mbp",
    "total_proteins"
]]

export(
    meta,
    "FUNC_genome_metadata.tsv"
)

print("Genomes: 48")
print("MAGs: 41")
print("Proteins: 106541")
print("Annotation rows: 342172")
print("PASS : WP4.01A")

# ============================================================
# WP4.01B - ANNOTATION COVERAGE
# ============================================================

section("WP4.01B - ANNOTATION COVERAGE")

coverage = (
    a.groupby([
        "genome_name", "source"
    ])["protein_id"]
    .nunique()
    .unstack(fill_value=0)
    .reindex(
        index=meta["genome_name"],
        columns=list(SOURCES),
        fill_value=0
    )
    .reset_index()
)

coverage = meta.merge(
    coverage,
    on="genome_name",
    validate="one_to_one"
)

cog_ids = set(
    a.loc[
        a["source"].eq("COG24_FUNCTION"),
        "protein_id"
    ]
)

kegg_ids = set(
    a.loc[
        a["source"].eq("KOfam"),
        "protein_id"
    ]
)

assert len(cog_ids) == 82131
assert len(kegg_ids) == 56820
assert len(cog_ids & kegg_ids) == 55117

protein_coverage = p[[
    "protein_id", "genome_name"
]].copy()

protein_coverage["COG"] = (
    protein_coverage["protein_id"]
    .isin(cog_ids)
)

protein_coverage["KEGG"] = (
    protein_coverage["protein_id"]
    .isin(kegg_ids)
)

protein_coverage["Both"] = (
    protein_coverage["COG"]
    & protein_coverage["KEGG"]
)

protein_coverage["COG_only"] = (
    protein_coverage["COG"]
    & ~protein_coverage["KEGG"]
)

protein_coverage["KEGG_only"] = (
    protein_coverage["KEGG"]
    & ~protein_coverage["COG"]
)

protein_coverage["Neither"] = (
    ~protein_coverage["COG"]
    & ~protein_coverage["KEGG"]
)

protein_coverage["Either"] = (
    protein_coverage["COG"]
    | protein_coverage["KEGG"]
)

coverage_columns = [
    "COG_only",
    "KEGG_only",
    "Both",
    "Neither",
    "Either"
]

combined = (
    protein_coverage.groupby(
        "genome_name"
    )[coverage_columns]
    .sum()
    .reset_index()
)

coverage = coverage.merge(
    combined,
    on="genome_name",
    validate="one_to_one"
)

assert (
    coverage[[
        "COG_only", "KEGG_only",
        "Both", "Neither"
    ]].sum(axis=1)
    == coverage["total_proteins"]
).all()

for col in (
    list(SOURCES) + coverage_columns
):

    coverage[f"{col}_pct"] = (
        100 * coverage[col]
        / coverage["total_proteins"]
    )

    assert coverage[
        f"{col}_pct"
    ].between(0, 100).all()

export(
    coverage,
    "FUNC_annotation_coverage.tsv"
)

print(
    coverage[[
        "COG_only",
        "KEGG_only",
        "Both",
        "Neither",
        "Either"
    ]].sum()
)

print("PASS : WP4.01B")

# ============================================================
# WP4.01C - COG ANNOTATION PARSING
# ============================================================

section("WP4.01C - COG PROFILES")

KEYS = [
    "genome_name",
    "protein_id"
]

parse_audit = []

def split_accessions(source, pattern):

    d = a.loc[
        a["source"].eq(source),
        KEYS + ["accession"]
    ].copy()

    assert d["accession"].notna().all()

    d["feature"] = (
        d["accession"]
        .astype(str)
        .str.split("!!!")
    )

    d = d.explode("feature")

    d["feature"] = (
        d["feature"].str.strip()
    )

    invalid = ~d["feature"].str.fullmatch(
        pattern
    )

    assert not invalid.any(), (
        source,
        d.loc[
            invalid, "feature"
        ].unique()[:20]
    )

    before = len(d)

    d = d[
        KEYS + ["feature"]
    ].drop_duplicates()

    parse_audit.append({
        "source": source,
        "analysis": "accession",
        "expanded_rows": before,
        "unique_protein_feature_pairs": len(d),
        "duplicates_removed": before-len(d)
    })

    return d

cog_category = split_accessions(
    "COG24_CATEGORY",
    r"[A-Z]"
)

cog_function = split_accessions(
    "COG24_FUNCTION",
    r"COG[0-9]+"
)

# Category descriptions are paired with
# accession codes when lengths agree.

cog_labels = {}

for row in a.loc[
    a["source"].eq("COG24_CATEGORY"),
    ["accession", "function"]
].drop_duplicates().itertuples(index=False):

    codes = str(row.accession).split("!!!")

    names = str(row.function).split("!!!")

    if len(codes) != len(names):
        continue

    for code, name in zip(codes, names):

        code = code.strip()
        name = name.strip()

        cog_labels.setdefault(
            code, set()
        ).add(name)

label_records = []

for code, labels in sorted(
    cog_labels.items()
):

    label_records.append({
        "category": code,
        "description": " | ".join(
            sorted(labels)
        )
    })

export(
    pd.DataFrame(label_records),
    "FUNC_COG_category_dictionary.tsv"
)

# COG pathways are represented by their
# pathway descriptions, not COG accessions.

cog_pathway = a.loc[
    a["source"].eq("COG24_PATHWAY"),
    KEYS + ["function"]
].dropna(subset=["function"]).copy()

cog_pathway["feature"] = (
    cog_pathway["function"]
    .str.split("!!!")
)

cog_pathway = cog_pathway.explode(
    "feature"
)

cog_pathway["feature"] = (
    cog_pathway["feature"].str.strip()
)

cog_pathway = cog_pathway.loc[
    cog_pathway["feature"].ne(""),
    KEYS + ["feature"]
].drop_duplicates()

print(
    "COG categories:",
    cog_category["feature"].nunique()
)

print(
    "COG families:",
    cog_function["feature"].nunique()
)

print(
    "COG pathway labels:",
    cog_pathway["feature"].nunique()
)

print("PASS : WP4.01C")

# ============================================================
# WP4.01D - KEGG ANNOTATION PARSING
# ============================================================

section("WP4.01D - KEGG PROFILES")

ko = split_accessions(
    "KOfam",
    r"K[0-9]{5}"
)

modules = split_accessions(
    "KEGG_Module",
    r"M[0-9]{5}"
)

def split_paired(source):

    d = a.loc[
        a["source"].eq(source),
        KEYS + [
            "accession", "function"
        ]
    ].copy()

    assert d[
        ["accession", "function"]
    ].notna().all().all()

    d["accession"] = (
        d["accession"]
        .astype(str)
        .str.split("!!!")
    )

    d["function"] = (
        d["function"]
        .astype(str)
        .str.split("!!!")
    )

    mismatch = (
        d["accession"].str.len()
        != d["function"].str.len()
    )

    if mismatch.any():

        export(
            d.loc[mismatch],
            f"FUNC_{source}_parsing_errors.tsv"
        )

        raise RuntimeError(
            f"{source}: paired fields mismatch"
        )

    d = d.explode([
        "accession", "function"
    ])

    d["accession"] = (
        d["accession"].str.strip()
    )

    d["function"] = (
        d["function"].str.strip()
    )

    return d.drop_duplicates()

classes = split_paired("KEGG_Class")

classes["hierarchy"] = (
    classes["function"]
    .str.split(";")
    .map(
        lambda x: [
            v.strip() for v in x
        ]
    )
)

classes["feature"] = (
    classes["hierarchy"]
    .map(
        lambda x:
        " > ".join(x[:2])
    )
)

kegg_class = classes[
    KEYS + ["feature"]
].drop_duplicates()

classes["feature"] = (
    classes["hierarchy"]
    .map(
        lambda x:
        " > ".join(x[:3])
    )
)

kegg_subclass = classes[
    KEYS + ["feature"]
].drop_duplicates()

brite = split_paired("KEGG_BRITE")

brite["hierarchy"] = (
    brite["function"]
    .str.split(">>>")
    .map(
        lambda x: [
            v.strip() for v in x
        ]
    )
)

# KEGG Orthology pathway hierarchy.
# ko00001 identifies the hierarchy,
# not an individual metabolic pathway.

pathway_brite = brite[
    brite["accession"].eq("ko00001")
].copy()

pathway_brite["feature"] = (
    pathway_brite["hierarchy"]
    .map(
        lambda x:
        " > ".join(x[1:3])
        if len(x) >= 3
        else ""
    )
)

brite_categories = pathway_brite.loc[
    pathway_brite["feature"].ne(""),
    KEYS + ["feature"]
].drop_duplicates()

pathway_brite["feature"] = (
    pathway_brite["function"]
    .str.extract(
        r"\[PATH:(ko[0-9]{5})\]",
        expand=False
    )
)

kegg_pathways = pathway_brite[
    KEYS + ["feature"]
].dropna().drop_duplicates()

pathway_dictionary = (
    pathway_brite.loc[
        pathway_brite["feature"].notna(),
        ["feature", "function"]
    ]
    .drop_duplicates()
)

export(
    pathway_dictionary,
    "FUNC_KEGG_pathway_dictionary.tsv"
)

# BRITE hierarchies such as transporters
# and peptidases are retained separately.

brite["feature"] = (
    brite["hierarchy"]
    .map(
        lambda x:
        " > ".join(x[:2])
    )
)

brite_general = brite[
    KEYS + ["feature"]
].drop_duplicates()

export(
    pd.DataFrame(parse_audit),
    "FUNC_accession_parsing_audit.tsv"
)

print("KO families:", ko["feature"].nunique())

print(
    "KEGG modules with associated proteins:",
    modules["feature"].nunique()
)

print(
    "KEGG pathway identifiers:",
    kegg_pathways["feature"].nunique()
)

print("PASS : WP4.01D")

# ============================================================
# WP4.01E - NORMALIZED GENOME PROFILES
# ============================================================

section("WP4.01E - NORMALIZATION")

feature_sets = {
    "COG_category": cog_category,
    "COG_function": cog_function,
    "COG_pathway": cog_pathway,
    "KO": ko,
    "KEGG_module": modules,
    "KEGG_class": kegg_class,
    "KEGG_subclass": kegg_subclass,
    "KEGG_BRITE_category": brite_categories,
    "KEGG_pathway": kegg_pathways,
    "KEGG_BRITE_general": brite_general
}

profiles = {}

inventory = []

for name, d in feature_sets.items():

    assert not d.duplicated(
        KEYS + ["feature"]
    ).any()

    assert set(d["protein_id"]) <= set(
        p["protein_id"]
    )

    assert d["feature"].notna().all()

    observed = (
        d.groupby([
            "genome_name", "feature"
        ])["protein_id"]
        .nunique()
        .rename("protein_count")
    )

    # Include zeros for absent features.
    # This avoids averaging only positive genomes.

    index = pd.MultiIndex.from_product(
        [
            meta["genome_name"],
            sorted(d["feature"].unique())
        ],
        names=[
            "genome_name", "feature"
        ]
    )

    profile = (
        observed.reindex(
            index,
            fill_value=0
        )
        .reset_index()
        .merge(
            meta,
            on="genome_name",
            validate="many_to_one"
        )
    )

    assert len(profile) == (
        48 * d["feature"].nunique()
    )

    assert (
        profile["protein_count"].sum()
        == len(d)
    )

    assert (
        profile["protein_count"]
        <= profile["total_proteins"]
    ).all()

    profile["per_1000_proteins"] = (
        1000 * profile["protein_count"]
        / profile["total_proteins"]
    )

    profile["per_Mbp"] = (
        profile["protein_count"]
        / profile["genome_size_Mbp"]
    )

    profile["present"] = (
        profile["protein_count"].gt(0)
    )

    profiles[name] = profile

    export(
        d,
        f"FUNC_{name}_protein_associations.tsv"
    )

    export(
        profile,
        f"FUNC_{name}_genome_profiles.tsv"
    )

    inventory.append({
        "feature_type": name,
        "distinct_features":
            d["feature"].nunique(),
        "protein_feature_associations":
            len(d),
        "annotated_proteins":
            d["protein_id"].nunique(),
        "genome_profile_rows":
            len(profile)
    })

export(
    pd.DataFrame(inventory),
    "FUNC_feature_inventory.tsv"
)

print(
    pd.DataFrame(inventory)
    .to_string(index=False)
)

print("PASS : WP4.01E")

# ============================================================
# WP4.01F/G - CLADE COMPARISON AND SENSITIVITY
# ============================================================

section("WP4.01F/G - CLADE COMPARISONS")

datasets = {
    "Global_48":
        meta,

    "Assigned_44":
        meta[meta["clade"].isin(CLADES)],

    "MAG_only_41":
        meta[meta["is_MAG"]],

    "Filtered_43":
        meta[meta["pass_filtered"]],

    "Strict_27":
        meta[meta["pass_strict"]],

    "MAG_filtered_36":
        meta[
            meta["is_MAG"]
            & meta["pass_filtered"]
        ],

    "MAG_strict_20":
        meta[
            meta["is_MAG"]
            & meta["pass_strict"]
        ]
}

expected_sizes = [
    48, 44, 41, 43, 27, 36, 20
]

assert [
    len(x) for x in datasets.values()
] == expected_sizes

dataset_records = []

for name, d in datasets.items():

    for clade, group in d.groupby("clade"):

        dataset_records.append({
            "dataset": name,
            "clade": clade,
            "genomes": len(group),
            "mean_completeness":
                group["completeness"].mean()
        })

export(
    pd.DataFrame(dataset_records),
    "FUNC_dataset_inventory.tsv"
)

def summarize_profile(profile):

    records = []

    for dataset, selected in datasets.items():

        d = profile[
            profile["genome_name"].isin(
                selected["genome_name"]
            )
        ]

        summary = (
            d.groupby([
                "clade", "feature"
            ])
            .agg(
                genomes=(
                    "genome_name", "nunique"
                ),
                genomes_present=(
                    "present", "sum"
                ),
                mean_count=(
                    "protein_count", "mean"
                ),
                mean_per_1000=(
                    "per_1000_proteins", "mean"
                ),
                median_per_1000=(
                    "per_1000_proteins", "median"
                ),
                sd_per_1000=(
                    "per_1000_proteins", "std"
                ),
                mean_per_Mbp=(
                    "per_Mbp", "mean"
                ),
                median_per_Mbp=(
                    "per_Mbp", "median"
                ),
                sd_per_Mbp=(
                    "per_Mbp", "std"
                )
            )
            .reset_index()
        )

        summary["prevalence_pct"] = (
            100 * summary["genomes_present"]
            / summary["genomes"]
        )

        summary.insert(
            0, "dataset", dataset
        )

        records.append(summary)

    return pd.concat(
        records,
        ignore_index=True
    )

summaries = {}

for name, profile in profiles.items():

    summary = summarize_profile(profile)

    summaries[name] = summary

    export(
        summary,
        f"FUNC_{name}_clade_summary.tsv"
    )

coverage_summary = []

for dataset, selected in datasets.items():

    d = coverage[
        coverage["genome_name"].isin(
            selected["genome_name"]
        )
    ]

    for clade, group in d.groupby("clade"):

        for source in SOURCES:

            v = group[f"{source}_pct"]

            coverage_summary.append({
                "dataset": dataset,
                "clade": clade,
                "source": source,
                "genomes": len(group),
                "mean_coverage_pct": v.mean(),
                "median_coverage_pct": v.median(),
                "sd_coverage_pct": v.std()
            })

export(
    pd.DataFrame(coverage_summary),
    "FUNC_clade_annotation_coverage.tsv"
)

# Focus on carbohydrate metabolism,
# amino acid metabolism and energy.

focus = profiles["COG_category"]

focus = focus[
    focus["feature"].isin([
        "G", "E", "C", "P", "M", "O"
    ])
].copy()

focus_summary = summarize_profile(focus)

export(
    focus_summary,
    "FUNC_COG_targeted_comparison.tsv"
)

print(
    focus_summary.loc[
        focus_summary["dataset"]
        .eq("MAG_only_41")
        &
        focus_summary["feature"].isin([
            "G", "E", "C"
        ]),
        [
            "clade", "feature", "genomes",
            "mean_count", "mean_per_1000",
            "mean_per_Mbp"
        ]
    ].round(3).to_string(index=False)
)

print("PASS : WP4.01F")
print("PASS : WP4.01G")

# ============================================================
# WP4.01H - SCIENTIFIC FIGURES
# ============================================================

section("WP4.01H - FIGURES")

primary = coverage[
    coverage["is_MAG"]
].copy()

primary = primary.sort_values([
    "clade", "genome_name"
])

# FUNC01 - Annotation coverage

fig, ax = plt.subplots(
    figsize=(14, 5)
)

bottom = np.zeros(len(primary))

for col, color in zip(
    [
        "Both", "COG_only",
        "KEGG_only", "Neither"
    ],
    [
        "#228833", "#4477AA",
        "#66CCEE", "#BBBBBB"
    ]
):

    v = primary[f"{col}_pct"].to_numpy()

    ax.bar(
        np.arange(len(primary)),
        v,
        bottom=bottom,
        color=color,
        label=col
    )

    bottom += v

ax.set_xticks(
    np.arange(len(primary))
)

ax.set_xticklabels(
    primary["genome_id"],
    rotation=90,
    fontsize=6
)

ax.set_ylabel("Proteins (%)")
ax.set_ylim(0, 100)

ax.legend(
    ncol=4,
    loc="upper center",
    bbox_to_anchor=(0.5, 1.15)
)

fig.tight_layout()

save(
    fig,
    "FUNC01_annotation_coverage"
)

# FUNC02 - COG category heatmap

def heatmap(
    summary, name,
    title, top=None
):

    d = summary[
        summary["dataset"]
        .eq("MAG_only_41")
        &
        summary["clade"].isin(CLADES)
    ]

    matrix = d.pivot(
        index="feature",
        columns="clade",
        values="mean_per_1000"
    ).reindex(columns=CLADES)

    if top is not None:

        order = (
            matrix.mean(axis=1)
            .nlargest(top)
            .index
        )

        matrix = matrix.loc[order]

    else:

        matrix = matrix.sort_index()

    assert matrix.notna().all().all()

    fig, ax = plt.subplots(
        figsize=(
            10,
            max(5, len(matrix)*0.32)
        )
    )

    im = ax.imshow(
        matrix.to_numpy(),
        cmap="viridis",
        aspect="auto"
    )

    ax.set_xticks(
        np.arange(len(CLADES))
    )

    ax.set_xticklabels(CLADES)

    ax.set_yticks(
        np.arange(len(matrix))
    )

    ax.set_yticklabels(
        matrix.index,
        fontsize=8
    )

    ax.set_title(title)

    fig.colorbar(
        im,
        ax=ax,
        label="Proteins per 1000 proteins"
    )

    fig.tight_layout()

    save(fig, name)

heatmap(
    summaries["COG_category"],
    "FUNC02_COG_category_heatmap",
    "COG categories across MAG clades"
)

# FUNC03 - Targeted COG categories

fig, axes = plt.subplots(
    1, 3,
    figsize=(14, 5)
)

for ax, code, label in zip(
    axes,
    ["G", "E", "C"],
    [
        "Carbohydrate metabolism",
        "Amino acid metabolism",
        "Energy production"
    ]
):

    d = focus[
        focus["is_MAG"]
        & focus["feature"].eq(code)
    ]

    values = [
        d.loc[
            d["clade"].eq(clade),
            "per_Mbp"
        ].to_numpy()
        for clade in CLADES
    ]

    bp = ax.boxplot(
        values,
        labels=CLADES,
        patch_artist=True,
        showfliers=False
    )

    for patch, color in zip(
        bp["boxes"], COLORS
    ):

        patch.set_facecolor(color)

    for i, v in enumerate(values):

        ax.scatter(
            np.full(len(v), i+1),
            v,
            color="#333333",
            s=12,
            alpha=0.65
        )

    ax.set_title(f"{code}: {label}")

    ax.set_ylabel("Proteins per Mbp")

    ax.grid(
        axis="y",
        alpha=0.15
    )

fig.tight_layout()

save(
    fig,
    "FUNC03_targeted_COG_categories"
)

# FUNC04 - KEGG functional classes

heatmap(
    summaries["KEGG_class"],
    "FUNC04_KEGG_class_heatmap",
    "KEGG module-associated functional classes",
    top=20
)

# FUNC05 - KEGG pathway categories

heatmap(
    summaries["KEGG_BRITE_category"],
    "FUNC05_KEGG_pathway_categories",
    "KEGG pathway categories across MAG clades",
    top=25
)

# FUNC06 - Functional richness

richness = []

for name in [
    "COG_function",
    "KO",
    "KEGG_module"
]:

    d = profiles[name]

    r = (
        d.groupby("genome_name")["present"]
        .sum()
        .rename("distinct_features")
        .reset_index()
        .merge(
            meta,
            on="genome_name",
            validate="one_to_one"
        )
    )

    r["feature_type"] = name

    richness.append(r)

richness = pd.concat(
    richness,
    ignore_index=True
)

export(
    richness,
    "FUNC_genome_functional_richness.tsv"
)

fig, axes = plt.subplots(
    1, 3,
    figsize=(14, 5)
)

for ax, name in zip(
    axes,
    [
        "COG_function",
        "KO",
        "KEGG_module"
    ]
):

    d = richness[
        richness["is_MAG"]
        & richness["feature_type"].eq(name)
    ]

    for clade, color in zip(
        CLADES, COLORS
    ):

        g = d[d["clade"].eq(clade)]

        ax.scatter(
            g["genome_size_Mbp"],
            g["distinct_features"],
            color=color,
            edgecolor="#333333",
            linewidth=0.3,
            label=clade
        )

    ax.set_xlabel("Assembly size (Mbp)")

    ax.set_ylabel("Distinct features")

    ax.set_title(name)

axes[-1].legend()

fig.tight_layout()

save(
    fig,
    "FUNC06_functional_richness"
)

# FUNC07 - Quality sensitivity

fig, axes = plt.subplots(
    1, 3,
    figsize=(15, 5)
)

selected_datasets = [
    "MAG_only_41",
    "MAG_filtered_36",
    "MAG_strict_20"
]

for ax, code in zip(
    axes, ["G", "E", "C"]
):

    for i, dataset in enumerate(
        selected_datasets
    ):

        d = focus_summary[
            focus_summary["dataset"]
            .eq(dataset)
            &
            focus_summary["feature"]
            .eq(code)
        ].set_index("clade").reindex(CLADES)

        ax.plot(
            CLADES,
            d["mean_per_Mbp"],
            marker=["o", "s", "^"][i],
            linestyle=["-", "--", ":"][i],
            label=dataset
        )

    ax.set_title(f"COG {code}")

    ax.set_ylabel("Mean proteins per Mbp")

    ax.grid(
        axis="y",
        alpha=0.15
    )

axes[-1].legend(fontsize=8)

fig.tight_layout()

save(
    fig,
    "FUNC07_quality_sensitivity"
)

# ============================================================
# FINAL VALIDATION
# ============================================================

section("FINAL WP4.01 AUDIT")

for key, path in paths.items():

    assert checksum(path) == hashes[key], (
        f"Input modified: {path}"
    )

print("Original input files unchanged: PASS")

assert len(profiles) == 10
assert len(summaries) == 10
assert len(figures) == 7

assert (
    protein_coverage["Either"].sum()
    == 83834
)

assert (
    protein_coverage["Neither"].sum()
    == 22707
)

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

    print(f"{fmt}: 7/7 | PASS")

print("\n========== FINAL SUMMARY ==========")

print("Genomes: 48")
print("Primary MAG dataset: 41")
print("Sensitivity datasets: 7 total")
print("Proteins: 106541")
print("Original annotations: 342172")
print("Functional feature types: 10")
print("Annotated by COG or KOfam: 83834")
print("Unannotated by both: 22707")
print("TSV files:", len(exports))
print("Scientific figures:", len(figures))
print("Graphic files:", len(figures)*3)

print(
    "Execution time:",
    round(time.time()-START, 2),
    "seconds"
)

for stage in "ABCDEFGH":
    print(f"WP4.01{stage}: PASS")

print("\nPASS : WP4.01 COMPLETE")

