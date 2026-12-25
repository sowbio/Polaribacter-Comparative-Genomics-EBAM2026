from pathlib import Path
import hashlib
import time
import re
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

START = time.time()

ROOT = Path.cwd()
SRC = ROOT / "10_puls/WP6_03_05_reconstruction"
PREV = ROOT / "10_puls/WP6_06_09_substrates"
INP = ROOT / "10_puls/WP6_inputs"
OUT = ROOT / "10_puls/WP6_10_validation"
FIG = ROOT / "13_figures/WP6_validation"

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "font.size": 10
})

exports = []
figures = []

def save(df, name):
    p = OUT / (name + ".tsv")
    df.to_csv(p, sep="\t", index=False)
    exports.append(p)
    print("EXPORT:", p.name, "|", len(df), "rows")

def read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()

def boolean(s):
    return s.astype(str).str.lower().isin(
        ["true", "1", "1.0", "yes"]
    )

def families(x):
    return set(re.findall(
        r"(?:GH|PL|CE|GT|CBM|AA)\d+",
        str(x)
    ))

def figure(name):
    plt.tight_layout()
    for fmt in ["PDF", "SVG", "PNG"]:
        plt.savefig(
            FIG / fmt / (name+"."+fmt.lower()),
            dpi=600,
            bbox_inches="tight"
        )
    plt.close()
    figures.append(name)
    print("FIGURE:", name)

print("="*70)
print("WP6.10 - INPUT VALIDATION")
print("="*70)

paths = [
    SRC / "PUL_functional_gene_coordinates.tsv",
    SRC / "PUL_primary_candidate_loci.tsv",
    SRC / "PUL_primary_candidate_genes.tsv",
    SRC / "PUL_primary_neighborhood_genes.tsv",
    SRC / "PUL_primary_neighborhood_summary.tsv",
    SRC / "PUL_genome_profiles.tsv",
    PREV / "PUL_substrate_assignment_status.tsv",
    PREV / "PUL_combined_substrate_signatures.tsv",
    PREV / "PUL_signature_rules.tsv",
    INP / "PUL_dbCANsub_substrate_predictions.tsv"
]

for p in paths:
    assert p.is_file(), f"Missing: {p}"

hashes = {str(p): sha(p) for p in paths}

(
    coords, loci, genes, neigh, neigh_summary,
    meta, status, previous, rules, sub
) = [read(p) for p in paths]

assert len(meta) == 48
assert len(coords) == 106566
assert len(loci) == 144
assert len(genes) == 1452
assert len(neigh) == 4274
assert len(neigh_summary) == 256

assert loci.PUL_id.is_unique
assert meta.genome_name.is_unique
assert status.PUL_id.is_unique

assert set(status.PUL_id) == set(loci.PUL_id)

for df in [coords, genes, neigh]:
    for c in [
        "is_SusC", "is_SusD", "is_sulfatase",
        "is_degradative", "is_FGE_candidate"
    ]:
        df[c] = boolean(df[c])

for c in ["is_MAG", "pass_filtered", "pass_strict"]:
    meta[c] = boolean(meta[c])

for c in [
    "window_edge_truncated",
    "touches_first_or_last_gene"
]:
    loci[c] = boolean(loci[c])

print("PASS: INPUT VALIDATION")

# ----------------------------------------------------
# WP6.10.1 - Audit unassigned candidate loci
# ----------------------------------------------------

print("="*70)
print("WP6.10.1 - UNASSIGNED LOCI")
print("="*70)

unassigned = status[
    status.combined_signature_count == 0
].copy()

assert len(unassigned) == 58

unassigned["edge_flag"] = (
    boolean(unassigned.window_edge_truncated)
    | boolean(unassigned.touches_first_or_last_gene)
)

unassigned["degradative_family_count"] = (
    unassigned.degradative_families.map(
        lambda x: len(families(x))
    )
)

save(unassigned, "VAL_unassigned_loci")

ug = genes[
    genes.PUL_id.isin(unassigned.PUL_id)
].copy()

save(ug, "VAL_unassigned_gene_details")

unassigned_summary = (
    unassigned.groupby("clade")
    .agg(
        unassigned_loci=("PUL_id", "nunique"),
        edge_flagged=("edge_flag", "sum"),
        mean_degradative_proteins=(
            "degradative_proteins", "mean"
        )
    ).reset_index()
)

save(
    unassigned_summary,
    "VAL_unassigned_clade_summary"
)

print(unassigned_summary.to_string(index=False))
print("PASS: WP6.10.1")

# ----------------------------------------------------
# WP6.10.2-4 - Genome and neighborhood investigation
# ----------------------------------------------------

print("="*70)
print("WP6.10.2-4 - TARGETED INVESTIGATION")
print("="*70)

TARGETS = {
    "Laminarin_related": {
        "GH3", "GH5", "GH16", "GH17", "GH30"
    },
    "Alpha_mannan_related": {
        "GH92", "GH99", "GH130"
    },
    "Xylan_related": {
        "GH10", "GH11", "GH43", "GH67", "GH115"
    },
    "Alpha_glucan_related": {
        "GH13", "GH31", "GH65"
    }
}

target_families = sorted(
    set().union(*TARGETS.values()) | {"CBM4"}
)

protein_coords = coords.dropna(
    subset=["protein_id"]
).copy()

assert len(protein_coords) == 106541
assert protein_coords.protein_id.is_unique

fam_rows = []

for r in protein_coords.itertuples():

    for fam in families(r.CAZyme_families):

        if fam in target_families:

            fam_rows.append({
                "genome_name": r.genome_name,
                "protein_id": r.protein_id,
                "family": fam
            })

fam = pd.DataFrame(fam_rows)

assert not fam.empty

save(fam, "VAL_target_family_proteins")

neigh_ids = set(neigh.protein_id.dropna())
locus_ids = set(genes.protein_id.dropna())

fam["in_SusCD_neighborhood"] = (
    fam.protein_id.isin(neigh_ids)
)

fam["in_reconstructed_PUL"] = (
    fam.protein_id.isin(locus_ids)
)

save(fam, "VAL_target_family_localization")

localization = []

for m in meta.itertuples():

    for family in target_families:

        d = fam[
            (fam.genome_name == m.genome_name)
            & (fam.family == family)
        ]

        localization.append({
            "genome_name": m.genome_name,
            "clade": m.clade,
            "genome_type": m.genome_type,
            "family": family,
            "genome_count": d.protein_id.nunique(),
            "neighborhood_count": d.loc[
                d.in_SusCD_neighborhood,
                "protein_id"
            ].nunique(),
            "PUL_count": d.loc[
                d.in_reconstructed_PUL,
                "protein_id"
            ].nunique()
        })

loc = pd.DataFrame(localization)

save(loc, "VAL_genome_family_localization")

# Reconstruct broader windows without altering
# the original candidate PUL boundaries.

pair_rows = []

for p in neigh_summary.itertuples():

    g = coords[
        (coords.genome_name == p.genome_name)
        & (coords.contig == p.contig)
    ].copy()

    assert len(g) > 0

    anchor = g[
        g.protein_id.isin([p.SusC_id, p.SusD_id])
    ]

    assert len(anchor) == 2

    left = int(anchor.gene_rank.min())
    right = int(anchor.gene_rank.max())

    for flank in [5, 10, 15, 20]:

        w = g[
            g.gene_rank.between(
                left-flank, right+flank
            )
        ].sort_values("gene_rank")

        fs = set().union(
            *w.CAZyme_families.map(families)
        )

        edge = (
            left-flank < g.gene_rank.min()
            or right+flank > g.gene_rank.max()
        )

        annotation = (
            w.COG.fillna("").astype(str)
            + " "
            + w.KEGG.fillna("").astype(str)
        )

        peptidase = annotation.str.contains(
            r"peptidase|aminopeptidase|protease",
            case=False, regex=True
        )

        pair_rows.append({
            "pair_id": p.pair_id,
            "genome_name": p.genome_name,
            "contig": p.contig,
            "flank": flank,
            "gene_count": len(w),
            "edge_truncated": edge,
            "CAZyme_families": ";".join(sorted(fs)),
            "sulfatases": int(w.is_sulfatase.sum()),
            "FGE_candidates": int(
                w.is_FGE_candidate.sum()
            ),
            "peptidase_annotation_candidates":
                int(peptidase.sum()),
            "CBM4_present": "CBM4" in fs
        })

windows = pd.DataFrame(pair_rows)

assert len(windows) == 256*4

windows = windows.merge(
    meta[[
        "genome_name", "clade",
        "genome_type", "is_MAG"
    ]],
    on="genome_name",
    validate="many_to_one"
)

save(windows, "VAL_extended_SusCD_windows")

# Diagnostic targets only, not definitive
# substrate-specific assignments.

diagnostic = []

for r in windows.itertuples():

    fs = families(r.CAZyme_families)

    for target, group in TARGETS.items():

        hits = fs & group

        diagnostic.append({
            "pair_id": r.pair_id,
            "genome_name": r.genome_name,
            "clade": r.clade,
            "genome_type": r.genome_type,
            "flank": r.flank,
            "target": target,
            "families": ";".join(sorted(hits)),
            "family_count": len(hits),
            "CBM4_present": r.CBM4_present,
            "peptidase_candidates":
                r.peptidase_annotation_candidates,
            "sulfatases": r.sulfatases,
            "edge_truncated": r.edge_truncated
        })

diag = pd.DataFrame(diagnostic)

save(diag, "VAL_window_target_signatures")

targeted = diag[
    (
        diag.clade.isin(["2-a", "2-b"])
        & (diag.target == "Laminarin_related")
    )
    | (
        (diag.clade == "3-b")
        & (diag.target == "Alpha_mannan_related")
    )
    | (
        (diag.clade == "3-a")
        & (diag.target == "Alpha_mannan_related")
    )
].copy()

save(targeted, "VAL_discordant_clade_investigation")

# Audit all sulfatase-positive neighborhoods
# independently of the reconstructed PUL set.

sulf_windows = windows[
    windows.sulfatases > 0
].copy()

save(
    sulf_windows,
    "VAL_sulfatase_positive_windows"
)

sulf3a = sulf_windows[
    sulf_windows.clade == "3-a"
]

save(
    sulf3a,
    "VAL_clade3a_sulfatase_windows"
)

print("Sulfatase-positive 3-a windows:")

print(
    sulf3a.groupby(
        ["genome_type", "flank"]
    ).pair_id.nunique()
)

# Genome-wide sulfatase localization.

sulf_proteins = protein_coords[
    protein_coords.is_sulfatase
].copy()

sulf_proteins["in_neighborhood"] = (
    sulf_proteins.protein_id.isin(neigh_ids)
)

sulf_proteins["in_PUL"] = (
    sulf_proteins.protein_id.isin(locus_ids)
)

sulf_proteins = sulf_proteins.merge(
    meta[[
        "genome_name", "clade", "genome_type"
    ]],
    on="genome_name",
    validate="many_to_one"
)

save(
    sulf_proteins,
    "VAL_sulfatase_genomic_localization"
)

print("PASS: WP6.10.2-4")

# ----------------------------------------------------
# WP6.10.5 - dbCANsub substrate evidence
# ----------------------------------------------------

print("="*70)
print("WP6.10.5 - DBCANSUB EVIDENCE")
print("="*70)

sub = sub.dropna(subset=["protein_id"]).copy()

sub["substrate_prediction"] = (
    sub.substrate_prediction.fillna("").astype(str)
)

sub["informative"] = ~(
    sub.substrate_prediction.str.strip()
    .str.lower().isin([
        "", "-", "na", "nan", "none",
        "unknown", "not available"
    ])
)

inventory = (
    sub[sub.informative]
    .groupby("substrate_prediction")
    .protein_id.nunique()
    .reset_index(name="proteins")
    .sort_values("proteins", ascending=False)
)

save(inventory, "VAL_dbCANsub_substrate_inventory")

print("Raw substrate vocabulary:")
print(inventory.head(40).to_string(index=False))

# Conservative text matching.
# Generic 'host glycan', 'glucan' and 'starch-like'
# ambiguities are not automatically resolved.

PATTERNS = {
    "Laminarin_like": r"laminarin|laminaran",
    "Alpha_glucan_like":
        r"\bstarch\b|\bamylose\b|\bamylopectin\b|"
        r"alpha[- ]?glucan|α[- ]?glucan",
    "Alpha_mannan_like":
        r"alpha[- ]?mannan|α[- ]?mannan",
    "Xylan_like": r"\bxylan\b|arabinoxylan|glucuronoxylan",
    "Alginate_like": r"\balginate\b",
    "Beta_galactan_like":
        r"beta[- ]?galactan|β[- ]?galactan",
    "Beta_1_3_glucan_like":
        r"beta[- ]?1[, -]3[- ]?glucan|"
        r"β[- ]?1[, -]3[- ]?glucan|laminarin|laminaran"
}

raw = genes[[
    "PUL_id", "protein_id",
    "CAZyme_families"
]].dropna(subset=["protein_id"]).merge(
    sub,
    on="protein_id",
    how="inner"
)

save(raw, "VAL_dbCANsub_PUL_raw_evidence")

matches = []

for r in raw.itertuples():

    if not r.informative:
        continue

    for signature, pattern in PATTERNS.items():

        if re.search(
            pattern,
            r.substrate_prediction,
            flags=re.I
        ):

            matches.append({
                "PUL_id": r.PUL_id,
                "protein_id": r.protein_id,
                "signature": signature,
                "subfamily_annotation":
                    r.subfamily_annotation,
                "substrate_prediction":
                    r.substrate_prediction
            })

match = pd.DataFrame(matches, columns=[
    "PUL_id", "protein_id", "signature",
    "subfamily_annotation",
    "substrate_prediction"
]).drop_duplicates()

save(match, "VAL_dbCANsub_explicit_matches")

match_keys = match[[
    "PUL_id", "signature"
]].drop_duplicates()

previous_keys = previous[[
    "PUL_id", "signature"
]].drop_duplicates()

agreement = previous_keys.merge(
    match_keys,
    on=["PUL_id", "signature"],
    how="outer",
    indicator=True
)

agreement["comparison"] = (
    agreement["_merge"].map({
        "both": "Explicit_text_agreement",
        "left_only": "Family_signature_only",
        "right_only": "dbCANsub_text_only"
    })
)

agreement = agreement.drop(columns="_merge")

agreement = agreement.merge(
    loci[["PUL_id", "genome_name", "clade"]],
    on="PUL_id",
    validate="many_to_one"
)

save(
    agreement,
    "VAL_dbCANsub_signature_agreement"
)

print(agreement.comparison.value_counts())

# Absence of a text match is not a contradiction.

print("PASS: WP6.10.5")

# ----------------------------------------------------
# WP6.10.6 - Strict and expanded hypotheses
# ----------------------------------------------------

print("="*70)
print("WP6.10.6 - SIGNATURE SENSITIVITY")
print("="*70)

RULES = {}

for r in rules.itertuples():

    RULES[r.signature] = (
        families(r.anchor_families),
        families(r.support_families)
    )

hypotheses = []

for pul, g in genes.groupby("PUL_id"):

    f_by_protein = {
        str(r.protein_id): families(r.CAZyme_families)
        for r in g.itertuples()
        if pd.notna(r.protein_id)
    }

    fs = set().union(*f_by_protein.values())

    for signature, (anchor, support) in RULES.items():

        a = fs & anchor
        b = fs & support

        proteins = {
            pid for pid, ff in f_by_protein.items()
            if ff & (a | b)
        }

        strict = (
            bool(a) and bool(b)
            and len(a | b) >= 2
            and len(proteins) >= 2
        )

        anchor_only = bool(a)

        expanded = anchor_only

        # Expanded laminarin-related screen:
        # only a weak candidate signature.
        if signature == "Laminarin_like":

            expanded = (
                anchor_only
                or len(
                    fs & TARGETS["Laminarin_related"]
                ) >= 2
            )

        if signature == "Alpha_mannan_like":

            expanded = (
                anchor_only or "GH130" in fs
            )

        hypotheses.append({
            "PUL_id": pul,
            "signature": signature,
            "strict": strict,
            "anchor_present": anchor_only,
            "expanded_screen": expanded,
            "anchor_families": ";".join(sorted(a)),
            "support_families": ";".join(sorted(b))
        })

hyp = pd.DataFrame(hypotheses)

# Confirm that the original strict signatures
# have been reproduced exactly.

old = set(map(
    tuple, previous_keys.to_numpy()
))

new = set(map(
    tuple,
    hyp.loc[
        hyp.strict, ["PUL_id", "signature"]
    ].to_numpy()
))

assert old == new, "Strict signature mismatch"

hyp = hyp.merge(
    loci[[
        "PUL_id", "genome_name",
        "clade", "genome_type",
        "window_edge_truncated"
    ]],
    on="PUL_id",
    validate="many_to_one"
)

hyp = hyp.merge(
    match_keys.assign(
        dbCANsub_explicit_match=True
    ),
    on=["PUL_id", "signature"],
    how="left",
    validate="one_to_one"
)

hyp["dbCANsub_explicit_match"] = (
    hyp.dbCANsub_explicit_match.fillna(False)
)

save(hyp, "VAL_signature_sensitivity_details")

hyp["expanded_only"] = (
    hyp.expanded_screen & ~hyp.strict
)

save(
    hyp[hyp.expanded_only],
    "VAL_expanded_only_hypotheses"
)

recovered = hyp[
    hyp.expanded_only
    & hyp.PUL_id.isin(unassigned.PUL_id)
]

save(
    recovered,
    "VAL_unassigned_loci_expanded_hints"
)

# Zero-filled genome profiles for both
# MAG-only and assigned-genome datasets.

datasets = {
    "MAG_41": meta[
        meta.is_MAG & meta.clade.isin(CLADES)
    ],
    "MAG_filtered": meta[
        meta.is_MAG & meta.pass_filtered
        & meta.clade.isin(CLADES)
    ],
    "MAG_strict": meta[
        meta.is_MAG & meta.pass_strict
        & meta.clade.isin(CLADES)
    ],
    "Assigned_44": meta[
        meta.clade.isin(CLADES)
    ]
}

profile_rows = []

for dataset, md in datasets.items():

    for criterion in [
        "strict",
        "expanded_screen",
        "dbCANsub_explicit_match"
    ]:

        counts = hyp[hyp[criterion]].groupby(
            ["genome_name", "signature"]
        ).PUL_id.nunique()

        for m in md.itertuples():

            for signature in RULES:

                n = counts.get(
                    (m.genome_name, signature), 0
                )

                profile_rows.append({
                    "dataset": dataset,
                    "criterion": criterion,
                    "genome_name": m.genome_name,
                    "clade": m.clade,
                    "signature": signature,
                    "loci": n,
                    "present": n > 0,
                    "per_Mbp": n/m.genome_size_Mbp
                })

prof = pd.DataFrame(profile_rows)

save(prof, "VAL_signature_genome_profiles")

summary = prof.groupby([
    "dataset", "criterion",
    "clade", "signature"
]).agg(
    genomes=("genome_name", "nunique"),
    genomes_present=("present", "sum"),
    prevalence=("present", "mean"),
    total_loci=("loci", "sum"),
    mean_density=("per_Mbp", "mean")
).reset_index()

summary["prevalence_pct"] = (
    100*summary.prevalence
)

save(summary, "VAL_signature_clade_summary")

print("Primary MAG comparison:")

print(
    summary[
        (summary.dataset == "MAG_41")
        & summary.signature.isin([
            "Laminarin_like",
            "Alpha_mannan_like"
        ])
    ].to_string(index=False)
)

print("PASS: WP6.10.6")

# ----------------------------------------------------
# WP6.10.7 - Figures and final audit
# ----------------------------------------------------

print("="*70)
print("WP6.10.7 - FIGURES")
print("="*70)

# F18 - Family localization in targeted clades.

focus = loc[
    loc.clade.isin(["2-a", "2-b", "3-a", "3-b"])
    & (loc.genome_type == "MAG")
]

fig, axes = plt.subplots(
    2, 2, figsize=(14, 9)
)

for ax, clade in zip(
    axes.flat, ["2-a", "2-b", "3-a", "3-b"]
):

    d = focus[
        focus.clade == clade
    ].groupby("family")[[
        "genome_count",
        "neighborhood_count",
        "PUL_count"
    ]].sum()

    d = d.reindex(target_families).fillna(0)

    d.plot(
        kind="bar", ax=ax,
        color=["#BBBBBB", "#4477AA", "#228833"],
        width=0.85
    )

    ax.set_title("Clade "+clade)
    ax.set_ylabel("Proteins")
    ax.set_xlabel("")
    ax.tick_params(axis="x", labelsize=7)

    if clade != "2-a":
        ax.get_legend().remove()
    else:
        ax.legend(fontsize=7)

figure("WP6_F18_target_family_localization")

# F19 - Strict vs expanded vs dbCANsub.

fig, axes = plt.subplots(
    1, 3, figsize=(17, 5)
)

for ax, criterion in zip(
    axes,
    [
        "strict",
        "expanded_screen",
        "dbCANsub_explicit_match"
    ]
):

    d = summary[
        (summary.dataset == "MAG_41")
        & (summary.criterion == criterion)
    ]

    mat = d.pivot(
        index="clade",
        columns="signature",
        values="prevalence_pct"
    ).reindex(
        index=CLADES,
        columns=list(RULES)
    )

    im = ax.imshow(
        mat.values, cmap="YlGnBu",
        vmin=0, vmax=100,
        aspect="auto"
    )

    ax.set_title(criterion.replace("_", " "))

    ax.set_yticks(range(6))
    ax.set_yticklabels(CLADES)

    ax.set_xticks(range(len(RULES)))
    ax.set_xticklabels(
        [x.replace("_", " ") for x in RULES],
        rotation=60, ha="right", fontsize=8
    )

    for i in range(len(CLADES)):
        for j in range(len(RULES)):
            v = mat.iloc[i,j]
            if pd.notna(v):
                ax.text(
                    j,i,f"{v:.0f}",
                    ha="center",va="center",
                    fontsize=8,
                    color="white" if v>60 else "black"
                )

fig.colorbar(
    im, ax=axes.tolist(),
    label="Prevalence (%)",
    fraction=0.025
)

figure("WP6_F19_substrate_rule_sensitivity")

# F20 - Window-size sensitivity.
# Count genomes, not overlapping windows.

wprof = []

for flank in [5,10,15,20]:

    for clade in CLADES:

        md = datasets["MAG_41"]
        names = set(
            md.loc[md.clade == clade, "genome_name"]
        )

        for target in TARGETS:

            d = diag[
                (diag.flank == flank)
                & diag.genome_name.isin(names)
                & (diag.target == target)
                & (diag.family_count >= 2)
            ]

            wprof.append({
                "flank": flank,
                "clade": clade,
                "target": target,
                "genomes": len(names),
                "genomes_present":
                    d.genome_name.nunique(),
                "prevalence_pct":
                    100*d.genome_name.nunique()/len(names)
            })

wprof = pd.DataFrame(wprof)

save(wprof, "VAL_window_size_sensitivity")

fig, axes = plt.subplots(
    2, 2, figsize=(12, 8),
    sharey=True
)

colors = [
    "#4477AA", "#66CCEE", "#228833",
    "#CCBB44", "#EE6677", "#AA3377"
]

for ax, target in zip(axes.flat, TARGETS):

    for clade, color in zip(CLADES, colors):

        d = wprof[
            (wprof.target == target)
            & (wprof.clade == clade)
        ].sort_values("flank")

        ax.plot(
            d.flank, d.prevalence_pct,
            marker="o",
            label=clade, color=color
        )

    ax.set_title(target.replace("_", " "))
    ax.set_xticks([5,10,15,20])
    ax.set_xlabel("Flanking genes")
    ax.set_ylabel("Genomes with >=2 families (%)")
    ax.set_ylim(0,105)

axes[0,0].legend(ncol=2,fontsize=8)

figure("WP6_F20_window_size_sensitivity")

# F21 - Sulfatase localization.

d = sulf_proteins[
    sulf_proteins.genome_type == "MAG"
].groupby("clade").agg(
    genome_total=("protein_id","nunique"),
    neighborhood=("in_neighborhood","sum"),
    reconstructed_PUL=("in_PUL","sum")
).reindex(CLADES).fillna(0)

d.plot(
    kind="bar", figsize=(9,5),
    color=["#BBBBBB","#4477AA","#AA3377"]
)

plt.xticks(rotation=0)
plt.ylabel("Sulfatase candidate proteins")
plt.xlabel("Clade")

figure("WP6_F21_sulfatase_localization")

# F22 - dbCANsub evidence agreement.

d = agreement.comparison.value_counts()

d.plot(
    kind="barh", figsize=(9,4),
    color="#4477AA"
)

plt.xlabel("Locus-signature associations")

figure("WP6_F22_dbCANsub_agreement")

# Input integrity.

for p, digest in hashes.items():
    assert sha(Path(p)) == digest

save(
    pd.DataFrame([
        {"path":p, "sha256":h}
        for p,h in hashes.items()
    ]),
    "VAL_input_manifest"
)

audit = pd.DataFrame([
    ("Genomes", len(meta)),
    ("Candidate_PULs", len(loci)),
    ("Original_unassigned_loci", len(unassigned)),
    ("Unassigned_edge_flagged",
        int(unassigned.edge_flag.sum())),
    ("Unassigned_with_expanded_hints",
        recovered.PUL_id.nunique()),
    ("Original_strict_associations", len(old)),
    ("Strict_reproduction", "PASS"),
    ("Extended_windows", len(windows)),
    ("Unique_SusCD_pairs", windows.pair_id.nunique()),
    ("dbCANsub_explicit_matches", len(match_keys)),
    ("dbCANsub_agreement_associations",
        int((agreement.comparison ==
             "Explicit_text_agreement").sum())),
    ("dbCANsub_text_only_associations",
        int((agreement.comparison ==
             "dbCANsub_text_only").sum())),
    ("Figures", len(figures)),
    ("Figure_files", len(figures)*3),
    ("Input_integrity", "PASS"),
    ("Expanded_signatures", "SCREENING_ONLY"),
    ("Reference_sequence_validation", "NOT_PERFORMED"),
    ("Experimental_validation", "NOT_PERFORMED"),
    ("Visual_inspection", "PENDING")
], columns=["metric","value"])

save(audit, "VAL_WP6_10_final_audit")

print("="*70)
print("FINAL AUDIT")
print("="*70)

print(audit.to_string(index=False))

print("TSV exports:", len(exports))
print("Execution seconds:", round(time.time()-START,2))

print("PASS: WP6.10 COMPLETE")

