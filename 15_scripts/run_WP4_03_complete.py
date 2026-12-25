from pathlib import Path
import hashlib
import time
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

START = time.time()

# ============================================================
# CONFIGURATION
# ============================================================

PAN = Path("07_pangenome/final_exports/tables")
CLADE = Path("07_pangenome/statistics/clade_specific")
PROF = Path("08_functional_annotation/WP4_01_profiles")
ENR = Path("08_functional_annotation/WP4_02_enrichment")

OUT = Path("08_functional_annotation/WP4_03_cluster_functions")
FIG = Path("13_figures/WP4_cluster_functions")
NEXT = Path("09_cazymes/WP5_inputs")

OUT.mkdir(parents=True, exist_ok=True)
NEXT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

COLORS = [
    "#4477AA", "#66CCEE", "#228833",
    "#CCBB44", "#EE6677", "#AA3377"
]

CATEGORIES = [
    "Core_strict",
    "Soft_core_exclusive",
    "Shell",
    "Cloud_exclusive",
    "Genome_specific"
]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white"
})

INPUTS = [
    PAN / "PAN_final_cluster_master.tsv",
    PAN / "PAN_final_protein_mapping.tsv",
    PAN / "PAN_original_annotations.tsv",
    PAN / "PAN_final_presence_matrix.tsv",
    CLADE / "PAN_clade_specific_cluster_details.tsv",
    CLADE / "PAN_clade_ranked_candidates.tsv",
    CLADE / "PAN_clade_robust_candidates.tsv",
    CLADE / "PAN_clade_robust_MAG_candidates.tsv",
    CLADE / "PAN_clade_quality_signature_details.tsv",
    PROF / "FUNC_genome_metadata.tsv",
    PROF / "FUNC_COG_category_protein_associations.tsv",
    PROF / "FUNC_COG_function_protein_associations.tsv",
    PROF / "FUNC_KO_protein_associations.tsv",
    ENR / "ENR_targeted_protein_associations.tsv",
    ENR / "ENR_global_FDR_candidates.tsv",
    ENR / "ENR_targeted_statistical_tests.tsv",
    ENR / "ENR_candidate_quality_sensitivity.tsv"
]

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()

def read(path):
    return pd.read_csv(path, sep="\t", low_memory=False)

def export(df, name):
    df.to_csv(OUT / name, sep="\t", index=False)
    print(f"EXPORT: {name} | {len(df)} rows")

def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)

def savefig(fig, name):
    fig.tight_layout()
    for fmt in ["PDF", "SVG", "PNG"]:
        fig.savefig(
            FIG / fmt / f"{name}.{fmt.lower()}",
            dpi=600,
            bbox_inches="tight"
        )
    plt.close(fig)
    print("PASS:", name)

def as_bool(series):
    values = series.astype(str).str.lower().str.strip()
    assert values.isin([
        "true", "false", "1", "0", "1.0", "0.0",
        "yes", "no"
    ]).all()
    return values.isin(["true", "1", "1.0", "yes"])

# ============================================================
# A - INPUT VALIDATION AND SPECIFIC CLUSTERS
# ============================================================

section("WP4.03A - SPECIFIC CLUSTER FUNCTIONS")

for p in INPUTS:
    assert p.is_file(), f"Missing input: {p}"

HASHES = {p: sha256(p) for p in INPUTS}

master = read(INPUTS[0])
proteins = read(INPUTS[1])
ann = read(INPUTS[2])
presence = read(INPUTS[3]).set_index("gene_cluster_id")
specific = read(INPUTS[4])
ranked = read(INPUTS[5])
robust = read(INPUTS[6])
robust_mag = read(INPUTS[7])
quality = read(INPUTS[8])
meta = read(INPUTS[9])

assert len(master) == 9312
assert len(proteins) == 106541
assert len(ann) == 342172
assert len(specific) == 3514
assert len(ranked) == 991
assert len(robust) == 931
assert len(robust_mag) == 931
assert len(meta) == 48
assert presence.shape == (9312, 48)

assert master.gene_cluster_id.is_unique
assert proteins.protein_id.is_unique
assert meta.genome_name.is_unique

assert set(presence.index) == set(master.gene_cluster_id)
assert set(presence.columns) == set(meta.genome_name)
assert set(ann.protein_id).issubset(set(proteins.protein_id))

for col in ["is_MAG", "pass_filtered", "pass_strict"]:
    meta[col] = as_bool(meta[col])

assert meta.is_MAG.sum() == 41

assert set(
    map(tuple, robust[["gene_cluster_id", "clade"]].values)
) == set(
    map(tuple, robust_mag[["gene_cluster_id", "clade"]].values)
)

mapped = proteins.dropna(subset=["gene_cluster_id"]).copy()
assert len(mapped) == 106539

mapping = mapped[[
    "protein_id", "gene_cluster_id", "genome_name"
]]

# Reuse the split, audited WP4.01 annotations.

feature_tables = []

for feature_type, path in [
    ("COG_category", INPUTS[10]),
    ("COG_function", INPUTS[11]),
    ("KO", INPUTS[12])
]:
    d = read(path)[["protein_id", "feature"]].drop_duplicates()
    d["feature_type"] = feature_type
    feature_tables.append(d)

features = pd.concat(feature_tables, ignore_index=True)

features = features.merge(
    mapping,
    on="protein_id",
    how="inner",
    validate="many_to_one"
)

features = features.drop_duplicates()

cluster_features = (
    features.groupby([
        "gene_cluster_id", "feature_type", "feature"
    ])
    .agg(
        supporting_proteins=("protein_id", "nunique"),
        supporting_genomes=("genome_name", "nunique")
    )
    .reset_index()
)

cluster_features = cluster_features.merge(
    master[[
        "gene_cluster_id", "total_gene_copies",
        "genomes_present", "pan_category"
    ]],
    on="gene_cluster_id",
    validate="many_to_one"
)

cluster_features["protein_support_pct"] = (
    100 * cluster_features.supporting_proteins
    / cluster_features.total_gene_copies
)

cluster_features["genome_support_pct"] = (
    100 * cluster_features.supporting_genomes
    / cluster_features.genomes_present
)

assert cluster_features.protein_support_pct.le(100).all()
assert cluster_features.genome_support_pct.le(100).all()

export(
    cluster_features,
    "CLFUNC_all_cluster_feature_associations.tsv"
)

# Preserve multiple annotations instead of forcing
# a single potentially misleading consensus.

coverage = master[[
    "gene_cluster_id", "pan_category", "total_gene_copies"
]].copy()

for label in ["COG_function", "KO"]:
    ids = set(
        cluster_features.loc[
            cluster_features.feature_type.eq(label),
            "gene_cluster_id"
        ]
    )
    coverage[f"has_{label}"] = coverage.gene_cluster_id.isin(ids)

coverage["has_COG_or_KO"] = (
    coverage.has_COG_function | coverage.has_KO
)

coverage["has_neither_COG_nor_KO"] = (
    ~coverage.has_COG_or_KO
)

specific_details = specific.merge(
    coverage.drop(columns=["total_gene_copies", "pan_category"]),
    on="gene_cluster_id",
    validate="one_to_one"
)

export(specific_details, "CLFUNC_specific_cluster_details.tsv")

specific_functions = specific[[
    "gene_cluster_id", "clade"
]].merge(cluster_features, on="gene_cluster_id")

export(
    specific_functions,
    "CLFUNC_specific_cluster_functions.tsv"
)

print("PASS : WP4.03A")

# ============================================================
# B - ROBUST CHARACTERISTIC CLUSTERS
# ============================================================

section("WP4.03B - ROBUST CHARACTERISTIC CLUSTERS")

robust_details = robust.merge(
    coverage.drop(columns=["total_gene_copies", "pan_category"]),
    on="gene_cluster_id",
    validate="many_to_one"
)

export(robust_details, "CLFUNC_robust_cluster_details.tsv")

robust_functions = robust[[
    "gene_cluster_id", "clade"
]].merge(cluster_features, on="gene_cluster_id")

export(
    robust_functions,
    "CLFUNC_robust_cluster_functions.tsv"
)

# Original functional descriptions retained.

robust_annotations = robust[[
    "gene_cluster_id", "clade"
]].merge(
    ann.dropna(subset=["gene_cluster_id"]),
    on="gene_cluster_id"
)

export(
    robust_annotations,
    "CLFUNC_robust_original_annotations.tsv"
)

summary_rows = []

for label, d in [
    ("Specific", specific_details),
    ("Robust", robust_details)
]:
    for clade, g in d.groupby("clade"):
        summary_rows.append({
            "candidate_set": label,
            "clade": clade,
            "clusters": g.gene_cluster_id.nunique(),
            "COG_annotated": int(g.has_COG_function.sum()),
            "KO_annotated": int(g.has_KO.sum()),
            "COG_or_KO": int(g.has_COG_or_KO.sum()),
            "neither": int(g.has_neither_COG_nor_KO.sum()),
            "annotation_pct": 100 * g.has_COG_or_KO.mean()
        })

candidate_summary = pd.DataFrame(summary_rows)

export(
    candidate_summary,
    "CLFUNC_candidate_annotation_summary.tsv"
)

print(candidate_summary.round(3).to_string(index=False))
print("PASS : WP4.03B")

# ============================================================
# C - FUNCTIONAL PANGENOME COMPOSITION
# ============================================================

section("WP4.03C - PANGENOME FUNCTIONAL COMPOSITION")

category_summary = (
    coverage.groupby("pan_category")
    .agg(
        clusters=("gene_cluster_id", "nunique"),
        COG_annotated=("has_COG_function", "sum"),
        KO_annotated=("has_KO", "sum"),
        annotated=("has_COG_or_KO", "sum"),
        neither=("has_neither_COG_nor_KO", "sum")
    )
    .reset_index()
)

category_summary["annotation_pct"] = (
    100 * category_summary.annotated
    / category_summary.clusters
)

export(
    category_summary,
    "CLFUNC_pangenome_annotation_coverage.tsv"
)

cog = cluster_features[
    cluster_features.feature_type.eq("COG_category")
].copy()

# Any member support and >=50% support are kept separate.

composition = (
    cog.groupby(["pan_category", "feature"])
    .gene_cluster_id.nunique()
    .rename("clusters_any_support")
    .reset_index()
)

majority = (
    cog[cog.protein_support_pct.ge(50)]
    .groupby(["pan_category", "feature"])
    .gene_cluster_id.nunique()
    .rename("clusters_support_ge50")
    .reset_index()
)

composition = composition.merge(
    majority,
    on=["pan_category", "feature"],
    how="left"
).fillna({"clusters_support_ge50": 0})

composition = composition.merge(
    category_summary[["pan_category", "clusters"]],
    on="pan_category"
)

composition["pct_all_category_clusters"] = (
    100 * composition.clusters_any_support
    / composition.clusters
)

composition["pct_support_ge50"] = (
    100 * composition.clusters_support_ge50
    / composition.clusters
)

export(
    composition,
    "CLFUNC_pangenome_COG_composition.tsv"
)

print(category_summary.round(3).to_string(index=False))
print("PASS : WP4.03C")

# ============================================================
# D - NUTRITIONAL FUNCTIONS
# ============================================================

section("WP4.03D - NUTRITIONAL CANDIDATES")

targets = read(INPUTS[13]).drop_duplicates()

targets = targets.merge(
    mapping,
    on=["protein_id", "genome_name"],
    how="inner",
    validate="many_to_one"
)

target_clusters = (
    targets.groupby(["gene_cluster_id", "target_group"])
    .agg(
        supporting_proteins=("protein_id", "nunique"),
        supporting_genomes=("genome_name", "nunique")
    )
    .reset_index()
)

target_clusters = target_clusters.merge(
    master[["gene_cluster_id", "total_gene_copies"]],
    on="gene_cluster_id",
    validate="many_to_one"
)

target_clusters["protein_support_pct"] = (
    100 * target_clusters.supporting_proteins
    / target_clusters.total_gene_copies
)

export(
    target_clusters,
    "CLFUNC_nutritional_cluster_associations.tsv"
)

nutritional = []

for label, d in [
    ("Specific", specific),
    ("Robust", robust)
]:
    x = d[["gene_cluster_id", "clade"]].merge(
        target_clusters,
        on="gene_cluster_id"
    )
    x["candidate_set"] = label
    nutritional.append(x)

nutritional = pd.concat(nutritional, ignore_index=True)

export(
    nutritional,
    "CLFUNC_nutritional_candidates.tsv"
)

# Calculate support specifically inside the candidate clade.

inside = nutritional[[
    "candidate_set", "clade", "gene_cluster_id", "target_group"
]].merge(
    targets,
    on=["gene_cluster_id", "target_group"]
).merge(
    meta[["genome_name", "clade", "is_MAG"]].rename(
        columns={"clade": "member_clade"}
    ),
    on="genome_name"
)

inside = inside[
    inside.clade.eq(inside.member_clade)
    & inside.is_MAG
].copy()

inside_summary = (
    inside.groupby([
        "candidate_set", "clade",
        "gene_cluster_id", "target_group"
    ])
    .agg(
        supporting_MAGs=("genome_name", "nunique"),
        supporting_MAG_proteins=("protein_id", "nunique")
    )
    .reset_index()
)

export(
    inside_summary,
    "CLFUNC_nutritional_within_clade_MAG_support.tsv"
)

target_names = sorted(targets.target_group.unique())

nut_summary = (
    inside_summary.groupby([
        "candidate_set", "clade", "target_group"
    ])
    .gene_cluster_id.nunique()
    .rename("nutritional_clusters")
    .reset_index()
)

grid = pd.MultiIndex.from_product(
    [["Specific", "Robust"], CLADES, target_names],
    names=["candidate_set", "clade", "target_group"]
).to_frame(index=False)

nut_summary = grid.merge(
    nut_summary, how="left"
).fillna({"nutritional_clusters": 0})

nut_summary = nut_summary.merge(
    candidate_summary[["candidate_set", "clade", "clusters"]],
    on=["candidate_set", "clade"]
)

nut_summary["pct_candidates"] = (
    100 * nut_summary.nutritional_clusters
    / nut_summary.clusters
)

export(
    nut_summary,
    "CLFUNC_nutritional_clade_summary.tsv"
)

print(
    nut_summary[nut_summary.candidate_set.eq("Robust")]
    .round(3).to_string(index=False)
)

print("PASS : WP4.03D")

# ============================================================
# E - INTEGRATION WITH FUNCTIONAL ENRICHMENT
# ============================================================

section("WP4.03E - FUNCTIONAL ENRICHMENT INTEGRATION")

enrichment = read(INPUTS[14])
assert len(enrichment) == 2431

keys = ["clade", "feature_type", "feature"]

assert not enrichment.duplicated(keys).any()

# Only join exact feature identifiers.
# No approximate matching of functional descriptions.

integrated = []

for label, d in [
    ("Specific", specific_functions),
    ("Robust", robust_functions)
]:
    x = d.merge(
        enrichment,
        on=keys,
        how="inner",
        validate="many_to_one"
    )
    x["candidate_set"] = label
    integrated.append(x)

integrated = pd.concat(integrated, ignore_index=True)

export(
    integrated,
    "CLFUNC_enrichment_integrated_candidates.tsv"
)

enr_summary = (
    integrated.groupby([
        "candidate_set", "clade", "feature_type"
    ])
    .agg(
        clusters=("gene_cluster_id", "nunique"),
        distinct_features=("feature", "nunique")
    )
    .reset_index()
)

export(
    enr_summary,
    "CLFUNC_enrichment_integration_summary.tsv"
)

# Preserve the targeted statistical results.

target_tests = read(INPUTS[15])

export(
    target_tests,
    "CLFUNC_targeted_statistical_results.tsv"
)

print("Integrated associations:", len(integrated))
print("PASS : WP4.03E")

# ============================================================
# F - QUALITY SENSITIVITY
# ============================================================

section("WP4.03F - QUALITY SENSITIVITY")

datasets = {
    "MAG_only_41": meta[meta.is_MAG],
    "MAG_filtered_36": meta[
        meta.is_MAG & meta.pass_filtered
    ],
    "MAG_strict_20": meta[
        meta.is_MAG & meta.pass_strict
    ],
    "Assigned_44": meta[meta.clade.isin(CLADES)]
}

assert [len(x) for x in datasets.values()] == [41, 36, 20, 44]

rows = []

for dataset, m in datasets.items():

    for clade in CLADES:

        ids = robust.loc[
            robust.clade.eq(clade), "gene_cluster_id"
        ].unique()

        genomes = m.loc[
            m.clade.eq(clade), "genome_name"
        ].tolist()

        other = m.loc[
            m.clade.isin(CLADES) & ~m.clade.eq(clade),
            "genome_name"
        ].tolist()

        assert genomes and other

        inside_prev = presence.loc[ids, genomes].mean(axis=1)
        outside_prev = presence.loc[ids, other].mean(axis=1)

        other_clade_prevalences = []

        for other_clade in CLADES:
            if other_clade == clade:
                continue

            g = m.loc[
                m.clade.eq(other_clade), "genome_name"
            ].tolist()

            if g:
                other_clade_prevalences.append(
                    presence.loc[ids, g].mean(axis=1)
                )

        maximum_outside = pd.concat(
            other_clade_prevalences, axis=1
        ).max(axis=1)

        for gc in ids:
            rows.append({
                "dataset": dataset,
                "clade": clade,
                "gene_cluster_id": gc,
                "inside_genomes": len(genomes),
                "other_genomes": len(other),
                "inside_prevalence_pct": 100 * inside_prev[gc],
                "pooled_outside_prevalence_pct": 100 * outside_prev[gc],
                "maximum_other_clade_prevalence_pct":
                    100 * maximum_outside[gc],
                "prevalence_difference_pp":
                    100 * (inside_prev[gc] - outside_prev[gc])
            })

sensitivity = pd.DataFrame(rows)

assert len(sensitivity) == 931 * 4

export(
    sensitivity,
    "CLFUNC_robust_quality_sensitivity.tsv"
)

sens_summary = (
    sensitivity.groupby(["dataset", "clade"])
    .agg(
        clusters=("gene_cluster_id", "nunique"),
        mean_inside_prevalence=("inside_prevalence_pct", "mean"),
        mean_outside_prevalence=(
            "pooled_outside_prevalence_pct", "mean"
        ),
        mean_prevalence_difference=(
            "prevalence_difference_pp", "mean"
        )
    )
    .reset_index()
)

export(
    sens_summary,
    "CLFUNC_robust_quality_summary.tsv"
)

# Reuse original WP3 retention decisions.

retention_cols = [
    c for c in ranked.columns if c.startswith("retained_")
]

retention = ranked[[
    "gene_cluster_id", "clade",
    "robust_all_datasets", "robust_MAG_datasets"
] + retention_cols]

export(
    retention,
    "CLFUNC_original_candidate_retention.tsv"
)

# Functional effect direction across quality subsets.

effect = read(INPUTS[16])

export(
    effect,
    "CLFUNC_enrichment_quality_sensitivity.tsv"
)

print(sens_summary.round(3).to_string(index=False))
print("PASS : WP4.03F")

# ============================================================
# G - SCIENTIFIC FIGURES
# ============================================================

section("WP4.03G - SCIENTIFIC FIGURES")

# Figure 1: candidate annotation coverage

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

for ax, label in zip(axes, ["Specific", "Robust"]):

    d = candidate_summary[
        candidate_summary.candidate_set.eq(label)
    ].set_index("clade").reindex(CLADES)

    ax.bar(
        CLADES, d.COG_or_KO,
        color="#4477AA", label="COG or KO"
    )

    ax.bar(
        CLADES, d.neither,
        bottom=d.COG_or_KO,
        color="#CCCCCC", label="Neither"
    )

    ax.set_title(label + " clusters")
    ax.set_ylabel("Gene clusters")
    ax.legend(frameon=False)

savefig(fig, "CLFUNC01_candidate_annotation_coverage")

# Figure 2: pangenome annotation coverage

d = category_summary.set_index(
    "pan_category"
).reindex(CATEGORIES)

fig, ax = plt.subplots(figsize=(8, 4.5))

ax.bar(
    ["Core", "Soft core", "Shell", "Cloud", "Specific"],
    d.annotation_pct,
    color=COLORS[:5]
)

ax.set_ylim(0, 100)
ax.set_ylabel("Clusters with COG or KO (%)")

savefig(fig, "CLFUNC02_pangenome_annotation_coverage")

# Figure 3: COG distribution by pangenome category

matrix = composition.pivot(
    index="feature",
    columns="pan_category",
    values="pct_all_category_clusters"
).reindex(columns=CATEGORIES).fillna(0)

fig, ax = plt.subplots(figsize=(8, 9))

im = ax.imshow(matrix.values, aspect="auto", cmap="YlGnBu")

ax.set_yticks(range(len(matrix)))
ax.set_yticklabels(matrix.index)

ax.set_xticks(range(5))
ax.set_xticklabels(
    ["Core", "Soft core", "Shell", "Cloud", "Specific"],
    rotation=35, ha="right"
)

fig.colorbar(im, ax=ax, label="Clusters (%)")

savefig(fig, "CLFUNC03_pangenome_COG_heatmap")

# Figure 4: nutritional candidates

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

for ax, label in zip(axes, ["Specific", "Robust"]):

    d = nut_summary[
        nut_summary.candidate_set.eq(label)
    ]

    mat = d.pivot(
        index="target_group",
        columns="clade",
        values="pct_candidates"
    ).reindex(columns=CLADES)

    im = ax.imshow(mat.values, aspect="auto", cmap="YlGnBu")

    ax.set_xticks(range(6))
    ax.set_xticklabels(CLADES)

    ax.set_yticks(range(len(mat)))
    ax.set_yticklabels(mat.index, fontsize=8)
    ax.set_title(label)

    fig.colorbar(im, ax=ax, label="Candidates (%)")

savefig(fig, "CLFUNC04_nutritional_candidates")

# Figure 5: quality sensitivity

fig, ax = plt.subplots(figsize=(9, 5))

for clade, color in zip(CLADES, COLORS):

    d = sens_summary[
        sens_summary.clade.eq(clade)
    ].set_index("dataset").reindex(list(datasets))

    ax.plot(
        range(len(datasets)),
        d.mean_prevalence_difference,
        marker="o",
        color=color,
        label=clade
    )

ax.set_xticks(range(len(datasets)))
ax.set_xticklabels(
    list(datasets), rotation=25, ha="right"
)

ax.set_ylabel("Mean prevalence difference (pp)")
ax.legend(ncol=3, frameon=False)

savefig(fig, "CLFUNC05_robust_quality_sensitivity")

# Figure 6: peptidase effect sizes

fig, axes = plt.subplots(1, 2, figsize=(12, 5))

for ax, feature in zip(axes, [
    "KEGG_peptidase_candidates",
    "EC3_4_peptidase_candidates"
]):

    d = target_tests[target_tests.feature.eq(feature)]

    for clade, color in zip(CLADES, COLORS):

        g = d[d.clade.eq(clade)].set_index(
            "dataset"
        ).reindex(list(datasets))

        ax.plot(
            range(len(datasets)),
            g.cliffs_delta,
            marker="o",
            color=color,
            label=clade
        )

    ax.axhline(0, color="grey", linestyle="--")
    ax.set_ylim(-1.05, 1.05)
    ax.set_xticks(range(len(datasets)))
    ax.set_xticklabels(
        list(datasets), rotation=35, ha="right"
    )
    ax.set_ylabel("Cliff's delta")
    ax.set_title(feature.replace("_", " "))

axes[1].legend(ncol=2, frameon=False)

savefig(fig, "CLFUNC06_peptidase_effect_sensitivity")

print("PASS : WP4.03G")

# ============================================================
# H - FINAL AUDIT AND WP5 PREPARATION
# ============================================================

section("WP4.03H - FINAL AUDIT")

for p, old_hash in HASHES.items():
    assert sha256(p) == old_hash, f"Modified input: {p}"

print("Original input files unchanged: PASS")

# WP5 will annotate ALL proteins, not only
# functionally selected candidate clusters.

WP5_FILES = [
    Path(
        "07_pangenome/final_exports/sequences/"
        "Polaribacter_48_all_proteins.faa"
    ),
    PAN / "PAN_final_protein_mapping.tsv",
    PAN / "PAN_final_cluster_master.tsv",
    PAN / "PAN_final_presence_matrix.tsv",
    PROF / "FUNC_genome_metadata.tsv",
    CLADE / "PAN_clade_robust_candidates.tsv",
    OUT / "CLFUNC_nutritional_candidates.tsv"
]

manifest = []

for p in WP5_FILES:
    assert p.is_file() and p.stat().st_size > 0
    manifest.append({
        "path": str(p.resolve()),
        "size_bytes": p.stat().st_size,
        "sha256": sha256(p)
    })

pd.DataFrame(manifest).to_csv(
    NEXT / "WP5_input_manifest.tsv",
    sep="\t",
    index=False
)

fasta = WP5_FILES[0]

with open(fasta) as f:
    fasta_ids = [
        line[1:].strip().split()[0]
        for line in f if line.startswith(">")
    ]

assert len(fasta_ids) == 106541
assert len(set(fasta_ids)) == 106541
assert set(fasta_ids) == set(proteins.protein_id)

print("WP5 protein FASTA: 106541 unique sequences")
print("WP5 protein identifiers: PASS")

for fmt in ["PDF", "SVG", "PNG"]:
    files = sorted((FIG / fmt).glob("CLFUNC*"))
    assert len(files) == 6
    assert all(p.stat().st_size > 0 for p in files)
    print(f"{fmt}: 6/6 | PASS")

summary = pd.DataFrame([
    ["Genomes", 48],
    ["Primary_MAGs", 41],
    ["Pangenome_clusters", 9312],
    ["Specific_clusters", 3514],
    ["Characteristic_clusters", 991],
    ["Robust_clusters", 931],
    ["Proteins_for_WP5", 106541],
    ["Functional_enrichment_candidates", 2431],
    ["Integrated_associations", len(integrated)],
    ["Scientific_figures", 6],
    ["Graphic_files", 18],
    ["Phylogenetic_correction", "NOT_PERFORMED"],
    ["MEROPS_annotation", "NOT_PERFORMED"],
    ["KEGG_module_completeness", "NOT_ESTIMATED"],
    ["Visual_inspection", "PENDING"]
], columns=["metric", "value"])

export(summary, "CLFUNC_final_summary.tsv")

tables = sorted(OUT.glob("CLFUNC*.tsv"))
assert all(p.stat().st_size > 0 for p in tables)

print("\n========== FINAL SUMMARY ==========")
print(summary.to_string(index=False))
print("TSV files:", len(tables))
print("Execution time:", round(time.time() - START, 2), "seconds")

for step in "ABCDEFGH":
    print(f"WP4.03{step}: PASS")

print("\nPASS : WP4.03 COMPLETE")
print("PASS : WP4 COMPUTATIONAL ANALYSES COMPLETE")
print("WP5 INPUTS READY")

