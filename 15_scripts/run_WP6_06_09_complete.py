from pathlib import Path
from collections import Counter
from itertools import combinations
import hashlib
import time
import re

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

START = time.time()
ROOT = Path.cwd()

SRC = ROOT / "10_puls/WP6_03_05_reconstruction"
INP = ROOT / "10_puls/WP6_inputs"
OUT = ROOT / "10_puls/WP6_06_09_substrates"
FIG = ROOT / "13_figures/WP6_substrate_analysis"

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

COLORS = dict(zip(CLADES, [
    "#4477AA", "#66CCEE", "#228833",
    "#CCBB44", "#EE6677", "#AA3377"
]))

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
    path = OUT / (name + ".tsv")
    df.to_csv(path, sep="\t", index=False)
    exports.append(path)
    print("EXPORT:", path.name, "|", len(df), "rows")

def read(path):
    return pd.read_csv(path, sep="\t", low_memory=False)

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()

def boolean(s):
    return s.astype(str).str.lower().isin(
        ["true", "1", "1.0", "yes"]
    )

def families(value):
    return set(re.findall(
        r"(?:GH|PL|CE|GT|CBM|AA)\d+",
        str(value)
    ))

def figure(name):
    plt.tight_layout()
    for fmt in ["PDF", "SVG", "PNG"]:
        plt.savefig(
            FIG / fmt / (name + "." + fmt.lower()),
            dpi=600,
            bbox_inches="tight"
        )
    plt.close()
    figures.append(name)
    print("FIGURE:", name)

def bh(values):
    p = np.asarray(values, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * len(p) / np.arange(1, len(p)+1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    result = np.empty(len(p))
    result[order] = np.minimum(q, 1)
    return result

print("="*70)
print("WP6.06 - INPUT VALIDATION")
print("="*70)

paths = [
    SRC / "PUL_primary_candidate_loci.tsv",
    SRC / "PUL_primary_candidate_genes.tsv",
    SRC / "PUL_genome_profiles.tsv",
    SRC / "PUL_primary_adjacent_SusCD_pairs.tsv",
    SRC / "PUL_reconstruction_sensitivity.tsv",
    INP / "PUL_dbCANsub_substrate_predictions.tsv"
]

for p in paths:
    assert p.is_file(), f"Missing input: {p}"

hashes = {str(p): sha(p) for p in paths}

loci, genes, meta, pairs, sensitivity, sub = [
    read(p) for p in paths
]

assert len(loci) == 144
assert len(genes) == 1452
assert len(meta) == 48
assert len(pairs) == 256

assert loci.PUL_id.is_unique
assert meta.genome_name.is_unique
assert set(genes.PUL_id) == set(loci.PUL_id)

assert not genes.duplicated(
    ["PUL_id", "gene_caller_id"]
).any()

for c in [
    "is_MAG", "pass_filtered", "pass_strict"
]:
    meta[c] = boolean(meta[c])

for c in [
    "window_edge_truncated",
    "touches_first_or_last_gene",
    "same_strand_GA_adjacent_pair"
]:
    loci[c] = boolean(loci[c])

for c in [
    "anchor_SusC", "anchor_SusD",
    "is_sulfatase", "is_degradative"
]:
    genes[c] = boolean(genes[c])

check = genes.merge(
    loci[["PUL_id", "genome_name", "contig"]],
    on="PUL_id",
    suffixes=("", "_locus"),
    validate="many_to_one"
)

assert (
    check.genome_name == check.genome_name_locus
).all()

assert (
    check.contig == check.contig_locus
).all()

assert "protein_id" in sub.columns

print("dbCANsub columns:", sub.columns.tolist())
print("PASS: INPUT VALIDATION")

# Preserve raw dbCANsub evidence without interpreting
# ambiguous protein-level substrate associations.

sub = sub.dropna(subset=["protein_id"])

sub_evidence = genes[
    ["PUL_id", "protein_id"]
].dropna().merge(
    sub,
    on="protein_id",
    how="inner"
)

save(sub_evidence, "PUL_dbCANsub_raw_evidence")

print("="*70)
print("WP6.06 - SUBSTRATE SIGNATURES")
print("="*70)

# Operational literature-informed rules.
# These are not experimentally validated classifiers.
# anchor = informative family
# support = complementary family

RULES = {
    "Laminarin_like": (
        {"GH16", "GH17"},
        {"GH3", "GH5", "GH30"}
    ),
    "Alpha_glucan_like": (
        {"GH13"},
        {"GH31", "GH65"}
    ),
    "Alpha_mannan_like": (
        {"GH92", "GH99"},
        {"GH130", "GH2", "GH3"}
    ),
    "Xylan_like": (
        {"GH10", "GH11"},
        {"GH3", "GH43", "GH67", "GH115"}
    ),
    "Alginate_like": (
        {"PL7", "PL17", "PL15"},
        {"PL6", "PL7", "PL17", "PL15"}
    ),
    "Beta_galactan_like": (
        {"GH53"},
        {"GH2", "GH35"}
    ),
    "Beta_1_3_glucan_like": (
        {"GH128", "GH17"},
        {"GH16", "GH3"}
    )
}

rule_rows = []

for substrate, (anchor, support) in RULES.items():
    rule_rows.append({
        "signature": substrate,
        "anchor_families": ";".join(sorted(anchor)),
        "support_families": ";".join(sorted(support)),
        "interpretation": "Operational hypothesis"
    })

save(pd.DataFrame(rule_rows), "PUL_signature_rules")

rows = []
sulfated_rows = []

for pul, g in genes.groupby("PUL_id"):

    g = g.sort_values("gene_rank")

    fam_by_protein = {
        str(r.protein_id): families(r.CAZyme_families)
        for r in g.itertuples()
        if pd.notna(r.protein_id)
    }

    concord_by_protein = {
        str(r.protein_id): families(r.concordant_families)
        for r in g.itertuples()
        if pd.notna(r.protein_id)
    }

    all_fam = set().union(
        *fam_by_protein.values()
    )

    concord = set().union(
        *concord_by_protein.values()
    )

    n_sulf = int(g.is_sulfatase.sum())

    for substrate, (anchor, support) in RULES.items():

        a = all_fam & anchor
        b = all_fam & support

        if not a:
            continue

        informative = a | b

        proteins = {
            pid for pid, fs in fam_by_protein.items()
            if fs & informative
        }

        combined = (
            bool(b)
            and len(informative) >= 2
            and len(proteins) >= 2
        )

        concordant_anchor = bool(a & concord)

        if combined and concordant_anchor:
            evidence = "Combined_concordant"
        elif combined:
            evidence = "Combined_HMM"
        else:
            evidence = "Single_family_hint"

        rows.append({
            "PUL_id": pul,
            "signature": substrate,
            "anchor_families": ";".join(sorted(a)),
            "support_families": ";".join(sorted(b)),
            "supporting_proteins": len(proteins),
            "concordant_anchor": concordant_anchor,
            "evidence": evidence,
            "sulfatase_count": n_sulf,
            "combined_signature": combined
        })

    if n_sulf > 0:
        sulfated_rows.append({
            "PUL_id": pul,
            "signature": "Sulfated_glycan_potential",
            "sulfatase_count": n_sulf,
            "degradative_proteins": int(
                g.is_degradative.sum()
            )
        })

pred = pd.DataFrame(rows)

assert len(pred) > 0

pred = pred.merge(
    loci[[
        "PUL_id", "genome_name", "clade",
        "genome_type", "confidence",
        "window_edge_truncated",
        "same_strand_GA_adjacent_pair"
    ]],
    on="PUL_id",
    validate="many_to_one"
)

save(pred, "PUL_all_substrate_signatures")

sulf = pd.DataFrame(sulfated_rows)

save(sulf, "PUL_sulfated_glycan_candidates")

primary = pred[
    pred.combined_signature
].copy()

save(primary, "PUL_combined_substrate_signatures")

strong = primary[
    (primary.evidence == "Combined_concordant")
    & (primary.confidence == "High_operational")
    & primary.same_strand_GA_adjacent_pair
].copy()

save(strong, "PUL_stronger_substrate_hypotheses")

status = loci.copy()

status["combined_signature_count"] = (
    status.PUL_id.map(
        primary.groupby("PUL_id").signature.nunique()
    ).fillna(0).astype(int)
)

status["combined_signatures"] = (
    status.PUL_id.map(
        primary.groupby("PUL_id").signature.agg(
            lambda x: ";".join(sorted(set(x)))
        )
    ).fillna("")
)

status["substrate_status"] = np.select(
    [
        status.combined_signature_count == 0,
        status.combined_signature_count == 1
    ],
    [
        "Unassigned",
        "One_combined_signature"
    ],
    default="Multiple_combined_signatures"
)

save(status, "PUL_substrate_assignment_status")

print(status.substrate_status.value_counts())
print("PASS: WP6.06")

print("="*70)
print("WP6.07 - CLADE COMPARISONS")
print("="*70)

features = list(RULES) + [
    "Sulfated_glycan_potential"
]

base = primary[
    ["PUL_id", "signature"]
].copy()

if len(sulf):
    base = pd.concat([
        base,
        sulf[["PUL_id", "signature"]]
    ], ignore_index=True)

base = base.drop_duplicates()

evidence_sets = {
    "Combined": base,
    "Concordant": pd.concat([
        primary[
            primary.evidence == "Combined_concordant"
        ][["PUL_id", "signature"]],
        base[
            base.signature == "Sulfated_glycan_potential"
        ]
    ]).drop_duplicates(),
    "High_operational": base[
        base.PUL_id.isin(
            loci.loc[
                loci.confidence == "High_operational",
                "PUL_id"
            ]
        )
    ],
    "Non_edge_window": base[
        base.PUL_id.isin(
            loci.loc[
                ~loci.window_edge_truncated
                & ~loci.touches_first_or_last_gene,
                "PUL_id"
            ]
        )
    ]
}

assigned = meta.clade.isin(CLADES)

datasets = {
    "MAG_41": meta[meta.is_MAG & assigned],
    "MAG_filtered": meta[
        meta.is_MAG & assigned & meta.pass_filtered
    ],
    "MAG_strict": meta[
        meta.is_MAG & assigned & meta.pass_strict
    ],
    "Assigned_44": meta[assigned]
}

assert len(datasets["MAG_41"]) == 41

profiles = []
summaries = []
tests = []

for evidence_name, evidence in evidence_sets.items():

    ev = evidence.merge(
        loci[["PUL_id", "genome_name"]],
        on="PUL_id",
        validate="many_to_one"
    )

    counts = ev.groupby(
        ["genome_name", "signature"]
    ).PUL_id.nunique()

    for dataset, md in datasets.items():

        for signature in features:

            df = md[[
                "genome_name", "clade",
                "genome_size_Mbp"
            ]].copy()

            df["PUL_count"] = [
                counts.get((g, signature), 0)
                for g in df.genome_name
            ]

            df["PUL_per_Mbp"] = (
                df.PUL_count / df.genome_size_Mbp
            )

            df["present"] = df.PUL_count > 0
            df["signature"] = signature
            df["dataset"] = dataset
            df["evidence"] = evidence_name

            profiles.append(df)

            for clade in CLADES:

                x = df[df.clade == clade]
                y = df[df.clade != clade]

                if len(x) == 0:
                    continue

                summaries.append({
                    "dataset": dataset,
                    "evidence": evidence_name,
                    "clade": clade,
                    "signature": signature,
                    "genomes": len(x),
                    "genomes_present": int(x.present.sum()),
                    "prevalence_pct": 100*x.present.mean(),
                    "total_PULs": int(x.PUL_count.sum()),
                    "mean_PUL_per_Mbp": x.PUL_per_Mbp.mean()
                })

                if min(len(x), len(y)) < 2:
                    continue

                a = int(x.present.sum())
                b = len(x) - a
                c = int(y.present.sum())
                d = len(y) - c

                if a+c < 2:
                    continue

                _, p = fisher_exact(
                    [[a,b],[c,d]],
                    alternative="two-sided"
                )

                tests.append({
                    "dataset": dataset,
                    "evidence": evidence_name,
                    "clade": clade,
                    "signature": signature,
                    "n_clade": len(x),
                    "n_other": len(y),
                    "present_clade": a,
                    "present_other": c,
                    "prevalence_difference":
                        x.present.mean()-y.present.mean(),
                    "density_difference":
                        x.PUL_per_Mbp.mean()
                        -y.PUL_per_Mbp.mean(),
                    "odds_ratio_corrected":
                        ((a+0.5)*(d+0.5))
                        /((b+0.5)*(c+0.5)),
                    "p_fisher": p
                })

prof = pd.concat(profiles, ignore_index=True)
summ = pd.DataFrame(summaries)
test = pd.DataFrame(tests)

if len(test):
    test["q_fisher"] = test.groupby(
        ["dataset", "evidence"]
    ).p_fisher.transform(bh)

    test["exploratory_enrichment"] = (
        (test.q_fisher < 0.05)
        & (test.prevalence_difference > 0)
    )

save(prof, "PUL_substrate_genome_profiles")
save(summ, "PUL_substrate_clade_summary")
save(test, "PUL_substrate_exploratory_tests")

main = summ[
    (summ.dataset == "MAG_41")
    & (summ.evidence == "Combined")
].copy()

save(main, "PUL_primary_MAG_clade_summary")

print(main.to_string(index=False))
print("PASS: WP6.07")

print("="*70)
print("WP6.08 - LOCUS ARCHITECTURE")
print("="*70)

# Cluster-level homology and conserved gene adjacency.
# Reverse orientation is normalized for adjacency
# comparisons. No sequence alignment is implied.

cluster_sets = {}
adjacency_sets = {}
architecture = []

for pul, g in genes.groupby("PUL_id"):

    g = g.sort_values("gene_rank")

    ordered = [
        str(x) if pd.notna(x) else None
        for x in g.gene_cluster_id
    ]

    cluster_sets[pul] = {
        x for x in ordered if x is not None
    }

    adjacency_sets[pul] = {
        tuple(sorted((a,b)))
        for a,b in zip(ordered[:-1], ordered[1:])
        if a is not None and b is not None
    }

    architecture.append({
        "PUL_id": pul,
        "ordered_gene_clusters": ";".join(
            x if x is not None else "NA"
            for x in ordered
        ),
        "unique_gene_clusters": len(cluster_sets[pul]),
        "unique_cluster_adjacencies":
            len(adjacency_sets[pul])
    })

save(
    pd.DataFrame(architecture),
    "PUL_ordered_cluster_architectures"
)

def jaccard(a,b):
    union = a | b
    return len(a & b)/len(union) if union else np.nan

comparisons = []

for a,b in combinations(sorted(cluster_sets), 2):

    comparisons.append({
        "PUL_A": a,
        "PUL_B": b,
        "shared_clusters": len(
            cluster_sets[a] & cluster_sets[b]
        ),
        "cluster_jaccard": jaccard(
            cluster_sets[a], cluster_sets[b]
        ),
        "adjacency_jaccard": jaccard(
            adjacency_sets[a], adjacency_sets[b]
        )
    })

comp = pd.DataFrame(comparisons)

lookup = loci.set_index("PUL_id")

for side in ["A", "B"]:
    comp["clade_"+side] = comp[
        "PUL_"+side
    ].map(lookup.clade)

    comp["genome_"+side] = comp[
        "PUL_"+side
    ].map(lookup.genome_name)

comp["same_genome"] = (
    comp.genome_A == comp.genome_B
)

comp["same_clade"] = (
    comp.clade_A == comp.clade_B
)

save(comp, "PUL_pairwise_architecture_similarity")

related = comp[
    (~comp.same_genome)
    & (comp.shared_clusters >= 3)
    & (comp.cluster_jaccard >= 0.50)
].copy()

save(related, "PUL_related_architecture_candidates")

# Literature expectations are tested descriptively.
# No absence is inferred from non-detection.

expected = {
    "Laminarin_like": CLADES,
    "Alpha_glucan_like": ["1-a", "2-a", "3-a"],
    "Alpha_mannan_like": ["1-a", "3-b"],
    "Xylan_like": ["1-a", "1-b", "3-b"],
    "Sulfated_glycan_potential": ["1-a", "3-a", "3-b"]
}

lit = []

for signature, clades in expected.items():
    for clade in CLADES:

        r = main[
            (main.signature == signature)
            & (main.clade == clade)
        ].iloc[0]

        observed = r.genomes_present > 0

        lit.append({
            "clade": clade,
            "signature": signature,
            "literature_target_clade": clade in clades,
            "genomes_present": r.genomes_present,
            "genomes_examined": r.genomes,
            "observed_signature": observed,
            "comparison": (
                "Target_detected"
                if observed and clade in clades
                else "Target_not_detected"
                if clade in clades
                else "Additional_signature"
                if observed
                else "Not_targeted_not_detected"
            )
        })

save(
    pd.DataFrame(lit),
    "PUL_Avci2020_descriptive_comparison"
)

print("PASS: WP6.08")

print("="*70)
print("WP6.09 - FIGURES")
print("="*70)

def heatmap(df, value, name, label, vmax=None):

    mat = df.pivot(
        index="clade",
        columns="signature",
        values=value
    ).reindex(
        index=CLADES,
        columns=features
    )

    fig, ax = plt.subplots(figsize=(11,4.5))

    im = ax.imshow(
        mat.values,
        cmap="YlGnBu",
        aspect="auto",
        vmin=0,
        vmax=vmax
    )

    ax.set_xticks(range(len(features)))
    ax.set_xticklabels(
        [x.replace("_"," ") for x in features],
        rotation=40,
        ha="right"
    )

    ax.set_yticks(range(6))
    ax.set_yticklabels(CLADES)

    for i in range(len(CLADES)):
        for j in range(len(features)):
            v = mat.iloc[i,j]
            if pd.notna(v):
                ax.text(
                    j,i,f"{v:.1f}",
                    ha="center",va="center",
                    fontsize=8,
                    color=(
                        "white" if im.norm(v)>0.6
                        else "black"
                    )
                )

    fig.colorbar(im, ax=ax, label=label)
    figure(name)

heatmap(
    main, "prevalence_pct",
    "WP6_F06_substrate_prevalence",
    "Genomes with signature (%)", 100
)

heatmap(
    main, "mean_PUL_per_Mbp",
    "WP6_F07_substrate_density",
    "Mean candidate loci per Mbp"
)

# Assignment status per clade in MAGs.

mag_names = set(
    datasets["MAG_41"].genome_name
)

st = status[
    status.genome_name.isin(mag_names)
]

mat = pd.crosstab(
    st.clade, st.substrate_status
).reindex(CLADES).fillna(0)

mat.plot(
    kind="bar", stacked=True,
    figsize=(9,5),
    color=["#4477AA","#228833","#BBBBBB"][:len(mat.columns)]
)

plt.ylabel("Candidate loci")
plt.xlabel("Clade")
plt.xticks(rotation=0)
plt.legend(fontsize=8)
figure("WP6_F08_assignment_status")

# Sensitivity of substrate signatures.

fig, axes = plt.subplots(
    2,2,figsize=(12,8),sharey=True
)

for ax, (name, ev) in zip(
    axes.flat, evidence_sets.items()
):
    d = summ[
        (summ.dataset == "MAG_41")
        & (summ.evidence == name)
    ]

    for clade in CLADES:
        x = d[d.clade == clade].set_index(
            "signature"
        ).reindex(features)

        ax.plot(
            range(len(features)),
            x.prevalence_pct,
            marker="o",
            label=clade,
            color=COLORS[clade]
        )

    ax.set_title(name)
    ax.set_ylim(0,105)
    ax.set_xticks(range(len(features)))
    ax.set_xticklabels(
        [x.replace("_"," ") for x in features],
        rotation=65,ha="right",fontsize=7
    )

axes[0,0].legend(ncol=2,fontsize=8)
axes[0,0].set_ylabel("Prevalence (%)")
axes[1,0].set_ylabel("Prevalence (%)")

figure("WP6_F09_signature_sensitivity")

# Representative locus diagrams:
# one candidate per signature and clade,
# selected by explicit operational criteria.

rep = primary.merge(
    loci[[
        "PUL_id", "completeness",
        "concordant_degradative_proteins"
    ]],
    on="PUL_id",
    validate="many_to_one"
)

rep = rep[rep.genome_name.isin(mag_names)].copy()

rep["stronger"] = (
    rep.evidence == "Combined_concordant"
)

rep["high"] = (
    rep.confidence == "High_operational"
)

rep = rep.sort_values(
    [
        "stronger", "high",
        "window_edge_truncated",
        "completeness",
        "supporting_proteins",
        "PUL_id"
    ],
    ascending=[
        False,False,True,False,False,True
    ]
)

rep = rep.drop_duplicates(
    ["signature", "clade"]
)

save(rep, "PUL_representative_loci")

ROLE_COLORS = {
    "SusC": "#4477AA",
    "SusD": "#66CCEE",
    "Sulfatase": "#AA3377",
    "GH": "#228833",
    "PL": "#EE6677",
    "CE": "#CCBB44",
    "Other": "#BBBBBB"
}

def gene_role(r):
    if r.anchor_SusC:
        return "SusC"
    if r.anchor_SusD:
        return "SusD"
    if r.is_sulfatase:
        return "Sulfatase"

    f = families(r.CAZyme_families)

    for cls in ["GH","PL","CE"]:
        if any(x.startswith(cls) for x in f):
            return cls

    return "Other"

for idx, signature in enumerate(RULES, 10):

    selected = rep[
        rep.signature == signature
    ].copy()

    if selected.empty:
        continue

    selected = selected.sort_values("clade")

    fig, ax = plt.subplots(
        figsize=(14, 2+1.5*len(selected))
    )

    max_x = 0

    for y, row in enumerate(selected.itertuples()):

        g = genes[
            genes.PUL_id == row.PUL_id
        ].sort_values("gene_rank")

        for r in g.itertuples():

            start = r.relative_start/1000
            stop = r.relative_stop/1000
            length = stop-start

            role = gene_role(r)

            forward = str(r.direction) == "f"

            x = start if forward else stop
            dx = length if forward else -length

            ax.arrow(
                x,y,dx,0,
                width=0.25,
                head_width=0.48,
                head_length=min(0.35,length*0.35),
                length_includes_head=True,
                color=ROLE_COLORS[role]
            )

            fam = sorted(families(r.CAZyme_families))

            label = (
                "/".join(fam)
                if fam else
                role if role != "Other" else ""
            )

            if label:
                ax.text(
                    (start+stop)/2,
                    y+0.33,label,
                    fontsize=6,
                    rotation=35,
                    ha="left"
                )

            max_x = max(max_x,stop)

    ax.set_yticks(range(len(selected)))

    ax.set_yticklabels([
        f"{r.clade} | {r.PUL_id}"
        + (" *" if r.window_edge_truncated else "")
        for r in selected.itertuples()
    ])

    ax.set_xlim(-0.5,max_x+2)
    ax.set_ylim(-0.7,len(selected)-0.1)
    ax.invert_yaxis()

    ax.set_xlabel("Relative genomic position (kb)")
    ax.set_title(
        signature.replace("_"," ")
        + " — representative candidate loci"
    )

    ax.legend(
        handles=[
            Patch(color=c,label=k)
            for k,c in ROLE_COLORS.items()
        ],
        loc="upper center",
        bbox_to_anchor=(0.5,-0.15),
        ncol=7,
        fontsize=8
    )

    figure(
        f"WP6_F{idx:02d}_{signature}_architecture"
    )

# Similarity matrix based on gene-cluster content.

ids = loci.sort_values(
    ["clade","genome_name","PUL_id"]
).PUL_id.tolist()

matrix = np.eye(len(ids))
pos = {x:i for i,x in enumerate(ids)}

for r in comp.itertuples():
    i,j = pos[r.PUL_A],pos[r.PUL_B]
    matrix[i,j] = matrix[j,i] = r.cluster_jaccard

fig,ax = plt.subplots(figsize=(8,7))

im = ax.imshow(
    matrix,cmap="viridis",
    vmin=0,vmax=1
)

ax.set_xlabel("Candidate loci")
ax.set_ylabel("Candidate loci")
ax.set_title("PUL gene-cluster content similarity")
fig.colorbar(im,ax=ax,label="Jaccard similarity")

figure("WP6_F17_architecture_similarity")

print("="*70)
print("FINAL INTEGRITY AND WP7 INPUTS")
print("="*70)

for path, digest in hashes.items():
    assert sha(Path(path)) == digest

save(
    pd.DataFrame([
        {"path":p,"sha256":h}
        for p,h in hashes.items()
    ]),
    "PUL_WP6_06_09_input_manifest"
)

wp7 = ROOT / "11_statistics/WP7_inputs"
wp7.mkdir(parents=True,exist_ok=True)

import shutil

for p in [
    OUT / "PUL_substrate_genome_profiles.tsv",
    OUT / "PUL_substrate_assignment_status.tsv",
    OUT / "PUL_substrate_clade_summary.tsv",
    OUT / "PUL_substrate_exploratory_tests.tsv",
    SRC / "PUL_genome_profiles.tsv"
]:
    shutil.copy2(p,wp7/p.name)

audit = pd.DataFrame([
    ("Genomes",len(meta)),
    ("Primary_MAGs",len(datasets["MAG_41"])),
    ("Candidate_loci",len(loci)),
    ("Gene_locus_records",len(genes)),
    ("Loci_with_combined_signatures",
        primary.PUL_id.nunique()),
    ("Loci_with_stronger_hypotheses",
        strong.PUL_id.nunique()),
    ("Unassigned_loci",
        int((status.combined_signature_count==0).sum())),
    ("Multiple_signature_loci",
        int((status.combined_signature_count>1).sum())),
    ("Sulfatase_associated_loci",len(sulf)),
    ("Pairwise_architecture_comparisons",len(comp)),
    ("Related_architecture_candidates",len(related)),
    ("Figures",len(figures)),
    ("Figure_files",len(figures)*3),
    ("Input_integrity","PASS"),
    ("Substrate_rules","EXPLORATORY"),
    ("dbCANsub_raw_evidence","EXPORTED"),
    ("dbCANsub_substrate_agreement","NOT_VALIDATED"),
    ("Reference_PUL_sequence_alignment","NOT_PERFORMED"),
    ("Experimental_substrate_validation","NOT_PERFORMED"),
    ("Phylogenetic_correction","PENDING_WP7"),
    ("Visual_inspection","PENDING"),
    ("WP7_inputs","READY")
],columns=["metric","value"])

save(audit,"PUL_WP6_06_09_final_audit")

print(audit.to_string(index=False))
print("TSV exports:",len(exports))
print("Execution seconds:",round(time.time()-START,2))

print("PASS: WP6.09")
print("PASS: WP6.06-09 COMPLETE")

