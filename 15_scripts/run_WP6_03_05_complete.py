from pathlib import Path
from collections import defaultdict
import sqlite3
import hashlib
import time

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

START = time.time()

ROOT = Path.cwd()
OUT = ROOT / "10_puls/WP6_03_05_reconstruction"
DOM = ROOT / "10_puls/WP6_01_02_domains"
INP = ROOT / "10_puls/WP6_inputs"
FIG = ROOT / "13_figures/WP6_PUL_reconstruction"

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

COLORS = dict(zip(
    CLADES,
    ["#4477AA", "#66CCEE", "#228833",
     "#CCBB44", "#EE6677", "#AA3377"]
))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "axes.spines.top": False,
    "axes.spines.right": False
})

EXPORTS = []
FIGURES = []

def save(df, name):
    path = OUT / name
    df.to_csv(path, sep="\t", index=False)
    EXPORTS.append(path)
    print("EXPORT:", name, "|", len(df), "rows")

def figure(fig, name):
    fig.tight_layout()
    for fmt in ["PDF", "SVG", "PNG"]:
        fig.savefig(
            FIG / fmt / f"{name}.{fmt.lower()}",
            dpi=600,
            bbox_inches="tight"
        )
    plt.close(fig)
    FIGURES.append(name)
    print("FIGURE:", name)

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def boolcol(s):
    v = s.astype(str).str.strip().str.lower()
    d = {
        "true": True, "false": False,
        "1": True, "0": False,
        "1.0": True, "0.0": False,
        "yes": True, "no": False
    }
    assert v.isin(d).all()
    return v.map(d)

def joined(values):
    return ";".join(sorted(set(
        str(x) for x in values
        if pd.notna(x) and str(x) != ""
    )))

print("=" * 60)
print("WP6.03 - INPUT VALIDATION")
print("=" * 60)

TABLES = ROOT / "07_pangenome/final_exports/tables"

MAP = TABLES / "PAN_final_protein_mapping.tsv"
ANN = TABLES / "PAN_original_annotations.tsv"

META = ROOT / (
    "08_functional_annotation/WP4_01_profiles/"
    "FUNC_genome_metadata.tsv"
)

HITS = DOM / "PUL_all_domain_hits.tsv"
CAZY = INP / "PUL_CAZyme_primary_evidence.tsv"
CONS = INP / "PUL_CAZyme_concordant_evidence.tsv"
SUB = INP / "PUL_dbCANsub_substrate_predictions.tsv"

dbs = sorted(
    (ROOT / "03_contigs_db").glob("*.db")
)

profiles = sorted(
    (DOM / "profiles").glob("*.hmm")
)

assert len(dbs) == 48
assert len(profiles) == 6

inputs = [
    MAP, ANN, META, HITS, CAZY, CONS, SUB
] + dbs + profiles

hashes = {str(p): sha(p) for p in inputs}

mapping = pd.read_csv(MAP, sep="\t")
annotations = pd.read_csv(ANN, sep="\t")
meta = pd.read_csv(META, sep="\t")
hits = pd.read_csv(HITS, sep="\t")
cazy = pd.read_csv(CAZY, sep="\t")
cons = pd.read_csv(CONS, sep="\t")
substrates = pd.read_csv(SUB, sep="\t")

assert len(mapping) == 106541
assert mapping.protein_id.is_unique
assert len(meta) == 48
assert meta.genome_name.is_unique
assert cazy.protein_id.nunique() == 3688
assert cons.protein_id.nunique() == 3291

for col in ["is_MAG", "pass_filtered", "pass_strict"]:
    meta[col] = boolcol(meta[col])

assert meta.genome_size_Mbp.gt(0).all()

for df in [hits, cazy, cons, substrates]:
    assert set(df.protein_id).issubset(
        set(mapping.protein_id)
    )

print("PASS: INPUT VALIDATION")

# ======================================================
# WP6.03A - Profile-specific GA thresholds
# ======================================================

print("=" * 60)
print("PROFILE-SPECIFIC GATHERING THRESHOLDS")
print("=" * 60)

ga = {}

for path in profiles:

    lines = path.read_text().splitlines()

    acc = next(
        x.split()[1].split(".")[0]
        for x in lines if x.startswith("ACC ")
    )

    vals = next(
        x.replace(";", "").split()[1:3]
        for x in lines if x.startswith("GA ")
    )

    ga[acc] = tuple(map(float, vals))

assert len(ga) == 6

hits["GA_sequence"] = hits.profile.map(
    lambda x: ga[x][0]
)

hits["GA_domain"] = hits.profile.map(
    lambda x: ga[x][1]
)

hits["pass_GA"] = (
    hits.sequence_score.ge(hits.GA_sequence)
    & hits.domain_score.ge(hits.GA_domain)
)

hits["pass_E"] = (
    hits.sequence_evalue.le(1e-10)
    & hits.independent_evalue.le(1e-10)
)

save(hits, "PUL_domain_GA_audit.tsv")

def select_domains(coverage, require_ga=False):

    mask = (
        hits.pass_E
        & hits.hmm_coverage.ge(coverage)
    )

    if require_ga:
        mask &= hits.pass_GA

    return hits[mask].copy()

primary = select_domains(0.50)

expected = {
    "SusC_candidate": 318,
    "SusD_like": 269,
    "Sulfatase_candidate": 505
}

assert (
    primary.groupby("role")
    .protein_id.nunique().to_dict()
    == expected
)

domain_sensitivity = []

for coverage in [0.35, 0.50, 0.70]:
    for use_ga in [False, True]:

        d = select_domains(coverage, use_ga)

        for role in expected:

            domain_sensitivity.append({
                "coverage": coverage,
                "require_GA": use_ga,
                "role": role,
                "proteins": d.loc[
                    d.role.eq(role),
                    "protein_id"
                ].nunique()
            })

domain_sensitivity = pd.DataFrame(
    domain_sensitivity
)

save(
    domain_sensitivity,
    "PUL_domain_threshold_sensitivity.tsv"
)

print(domain_sensitivity.to_string(index=False))

# ======================================================
# WP6.03B - Genomic coordinates
# ======================================================

print("=" * 60)
print("GENOMIC COORDINATE EXTRACTION")
print("=" * 60)

coordinates = []

for db in dbs:

    con = sqlite3.connect(
        f"file:{db}?mode=ro", uri=True
    )

    genes = pd.read_sql_query(
        "SELECT * FROM genes_in_contigs",
        con
    )

    lengths = pd.read_sql_query(
        "SELECT contig, length(sequence) "
        "AS contig_length FROM contig_sequences",
        con
    )

    con.close()

    assert lengths.contig.is_unique

    genes["genome_name"] = dict(zip(
        meta.genome_id,
        meta.genome_name
    ))[db.stem]

    genes = genes.merge(
        lengths,
        on="contig",
        how="left",
        validate="many_to_one"
    )

    assert genes.contig_length.notna().all()

    coordinates.append(genes)

coords = pd.concat(
    coordinates, ignore_index=True
)

assert len(coords) == 106566

assert not coords.duplicated([
    "genome_name", "gene_callers_id"
]).any()

coords = coords.rename(
    columns={"gene_callers_id": "gene_caller_id"}
)

coords = coords.merge(
    mapping[[
        "genome_name",
        "gene_caller_id",
        "protein_id",
        "gene_cluster_id",
        "protein_length"
    ]],
    on=["genome_name", "gene_caller_id"],
    how="left",
    validate="one_to_one"
)

assert coords.protein_id.notna().sum() == 106541

nonprotein = coords[
    coords.protein_id.isna()
].copy()

save(
    nonprotein,
    "PUL_nonprotein_gene_records.tsv"
)

assert coords.start.ge(0).all()
assert coords.stop.gt(coords.start).all()

assert (
    coords.stop <= coords.contig_length
).all()

coords = coords.sort_values([
    "genome_name", "contig",
    "start", "stop", "gene_caller_id"
]).reset_index(drop=True)

coords["gene_rank"] = (
    coords.groupby(
        ["genome_name", "contig"]
    ).cumcount()
)

coords["contig_gene_count"] = (
    coords.groupby(
        ["genome_name", "contig"]
    ).gene_rank.transform("size")
)

assert coords.protein_id.dropna().is_unique

save(coords, "PUL_genomic_coordinates.tsv")

print("Gene records:", len(coords))
print("Protein-coding records:", coords.protein_id.notna().sum())
print("Other records:", len(nonprotein))

print("PASS: COORDINATE EXTRACTION")

# ======================================================
# WP6.03C - Functional integration
# ======================================================

def aggregate_annotation(df, name):

    return (
        df.groupby("protein_id")
        .agg(**{
            name: ("function", joined),
            name + "_accession": (
                "accession", joined
            )
        })
        .reset_index()
    )

for source, name in [
    ("COG24_FUNCTION", "COG"),
    ("KOfam", "KEGG")
]:

    a = aggregate_annotation(
        annotations[annotations.source.eq(source)],
        name
    )

    coords = coords.merge(
        a,
        on="protein_id",
        how="left",
        validate="many_to_one"
    )

cazy_summary = (
    cazy.groupby("protein_id")
    .agg(
        CAZyme_families=("family", joined),
        CAZyme_classes=("CAZyme_class", joined)
    )
    .reset_index()
)

coords = coords.merge(
    cazy_summary,
    on="protein_id",
    how="left",
    validate="many_to_one"
)

cons_summary = (
    cons.groupby("protein_id")
    .family.agg(joined)
    .rename("concordant_families")
    .reset_index()
)

coords = coords.merge(
    cons_summary,
    on="protein_id",
    how="left",
    validate="many_to_one"
)

for col in [
    "CAZyme_families",
    "CAZyme_classes",
    "concordant_families",
    "COG", "KEGG",
    "COG_accession", "KEGG_accession"
]:
    coords[col] = coords[col].fillna("")

coords["is_CAZyme"] = (
    coords.CAZyme_families.ne("")
)

coords["is_degradative"] = (
    coords.CAZyme_classes.str.contains(
        r"(?:^|;)(?:GH|PL|CE)(?:;|$)",
        regex=True
    )
)

coords["is_concordant_degradative"] = (
    coords.concordant_families.str.contains(
        r"(?:^|;)(?:GH|PL|CE)[0-9]+(?:;|$)",
        regex=True
    )
)

for role, name in [
    ("SusC_candidate", "is_SusC"),
    ("SusD_like", "is_SusD"),
    ("Sulfatase_candidate", "is_sulfatase")
]:

    ids = set(primary.loc[
        primary.role.eq(role), "protein_id"
    ])

    coords[name] = coords.protein_id.isin(ids)

coords["is_FGE_candidate"] = (
    coords.COG_accession.str.contains(
        r"(?:^|;)COG1262(?:;|$|!!!)",
        regex=True
    )
)

save(
    coords,
    "PUL_functional_gene_coordinates.tsv"
)

# ======================================================
# WP6.03D - SusC/SusD pairs
# ======================================================

print("=" * 60)
print("SUSC/SUSD PAIR IDENTIFICATION")
print("=" * 60)

groups = {
    key: g.reset_index(drop=True)
    for key, g in coords.groupby(
        ["genome_name", "contig"],
        sort=False
    )
}

def find_pairs(domain_table, max_intervening):

    c_ids = set(domain_table.loc[
        domain_table.role.eq("SusC_candidate"),
        "protein_id"
    ])

    d_ids = set(domain_table.loc[
        domain_table.role.eq("SusD_like"),
        "protein_id"
    ])

    rows = []

    for (genome, contig), g in groups.items():

        cs = g[g.protein_id.isin(c_ids)]
        ds = g[g.protein_id.isin(d_ids)]

        if cs.empty or ds.empty:
            continue

        for c in cs.itertuples():

            nearby = ds[
                ds.gene_rank.sub(
                    c.gene_rank
                ).abs().between(
                    1, max_intervening+1
                )
            ]

            for d in nearby.itertuples():

                left, right = sorted(
                    [c, d],
                    key=lambda x: x.gene_rank
                )

                rows.append({
                    "genome_name": genome,
                    "contig": contig,
                    "SusC_id": c.protein_id,
                    "SusD_id": d.protein_id,
                    "SusC_cluster": c.gene_cluster_id,
                    "SusD_cluster": d.gene_cluster_id,
                    "SusC_rank": c.gene_rank,
                    "SusD_rank": d.gene_rank,
                    "left_rank": left.gene_rank,
                    "right_rank": right.gene_rank,
                    "pair_start": left.start,
                    "pair_stop": max(c.stop, d.stop),
                    "intervening_genes": (
                        right.gene_rank
                        - left.gene_rank - 1
                    ),
                    "intergenic_bp": (
                        right.start-left.stop
                    ),
                    "SusC_direction": c.direction,
                    "SusD_direction": d.direction,
                    "same_strand": (
                        c.direction == d.direction
                    )
                })

    result = pd.DataFrame(rows)

    if result.empty:
        return result

    result = result.sort_values([
        "genome_name", "contig",
        "left_rank", "right_rank",
        "SusC_id", "SusD_id"
    ]).reset_index(drop=True)

    result["pair_id"] = [
        f"PAIR_{i:05d}"
        for i in range(1, len(result)+1)
    ]

    return result

all_pairs = find_pairs(primary, 2)

assert len(all_pairs) > 0

pairs = all_pairs[
    all_pairs.intervening_genes.eq(0)
].copy()

assert len(pairs) > 0

save(
    all_pairs,
    "PUL_all_SusCD_pairs.tsv"
)

save(
    pairs,
    "PUL_primary_adjacent_SusCD_pairs.tsv"
)

# Multiple pair assignments are retained and flagged.

pair_counts = pd.concat([
    pairs.SusC_id, pairs.SusD_id
]).value_counts()

ambiguous = pairs[
    pairs.SusC_id.map(pair_counts).gt(1)
    | pairs.SusD_id.map(pair_counts).gt(1)
]

save(
    ambiguous,
    "PUL_ambiguous_pair_assignments.tsv"
)

print("Pairs with <=2 intervening genes:", len(all_pairs))
print("Adjacent pairs:", len(pairs))
print("Ambiguous adjacent pairs:", len(ambiguous))

print("PASS: WP6.03")

# ======================================================
# WP6.04 - Genomic neighborhoods
# ======================================================

print("=" * 60)
print("WP6.04 - GENOMIC NEIGHBORHOODS")
print("=" * 60)

def neighborhoods(pair_table, flank, domain_table):

    records = []
    summaries = []

    sulf_ids = set(domain_table.loc[
        domain_table.role.eq("Sulfatase_candidate"),
        "protein_id"
    ])

    for p in pair_table.itertuples():

        g = groups[(p.genome_name, p.contig)]

        low = max(0, p.left_rank-flank)

        high = min(
            len(g)-1,
            p.right_rank+flank
        )

        region = g.iloc[low:high+1].copy()

        region["pair_id"] = p.pair_id
        region["flank_genes"] = flank

        region["relative_rank"] = (
            region.gene_rank-p.left_rank
        )

        region["is_anchor"] = (
            region.protein_id.isin([
                p.SusC_id, p.SusD_id
            ])
        )

        region["sulfatase_selected"] = (
            region.protein_id.isin(sulf_ids)
        )

        deg = region[region.is_degradative]

        edge = (
            p.left_rank-flank < 0
            or p.right_rank+flank >= len(g)
        )

        summaries.append({
            "pair_id": p.pair_id,
            "genome_name": p.genome_name,
            "contig": p.contig,
            "SusC_id": p.SusC_id,
            "SusD_id": p.SusD_id,
            "same_strand": p.same_strand,
            "intervening_genes": p.intervening_genes,
            "window_left_rank": low,
            "window_right_rank": high,
            "window_start": region.start.min(),
            "window_stop": region.stop.max(),
            "window_gene_count": len(region),
            "flank_genes": flank,
            "window_edge_truncated": edge,
            "CAZyme_proteins": int(
                region.is_CAZyme.sum()
            ),
            "degradative_proteins": len(deg),
            "concordant_degradative_proteins": int(
                region.is_concordant_degradative.sum()
            ),
            "sulfatase_proteins": int(
                region.sulfatase_selected.sum()
            ),
            "CAZyme_families": joined(
                f
                for s in region.CAZyme_families
                for f in s.split(";")
            ),
            "degradative_families": joined(
                f
                for s in deg.CAZyme_families
                for f in s.split(";")
                if f.startswith(("GH", "PL", "CE"))
            )
        })

        records.append(region)

    return (
        pd.DataFrame(summaries),
        pd.concat(records, ignore_index=True)
        if records else pd.DataFrame()
    )

windows, window_genes = neighborhoods(
    pairs, 10, primary
)

save(
    windows,
    "PUL_primary_neighborhood_summary.tsv"
)

save(
    window_genes,
    "PUL_primary_neighborhood_genes.tsv"
)

print("Primary neighborhoods:", len(windows))

print("PASS: WP6.04")

# ======================================================
# WP6.05 - Candidate loci
# ======================================================

print("=" * 60)
print("WP6.05 - CANDIDATE LOCUS RECONSTRUCTION")
print("=" * 60)

def reconstruct(pair_table, flank, domain_table):

    win, genes = neighborhoods(
        pair_table, flank, domain_table
    )

    if win.empty:
        return pd.DataFrame(), pd.DataFrame(), win

    # Keep anchor neighborhoods with at least one
    # degradative CAZyme (GH, PL or CE).

    candidates = win[
        win.degradative_proteins.gt(0)
    ].copy()

    if candidates.empty:
        return pd.DataFrame(), pd.DataFrame(), win

    # Evidence intervals extend from the SusCD pair
    # to the outermost degradative CAZyme in its window.
    # These are operational, not biological boundaries.

    intervals = []

    for w in candidates.itertuples():

        g = genes[
            genes.pair_id.eq(w.pair_id)
        ]

        evidence = g[
            g.is_anchor | g.is_degradative
        ]

        intervals.append({
            "genome_name": w.genome_name,
            "contig": w.contig,
            "pair_id": w.pair_id,
            "low": int(evidence.gene_rank.min()),
            "high": int(evidence.gene_rank.max()),
            "edge": w.window_edge_truncated
        })

    intervals = pd.DataFrame(intervals)

    loci = []
    locus_genes = []

    sulf_ids = set(domain_table.loc[
        domain_table.role.eq("Sulfatase_candidate"),
        "protein_id"
    ])

    ga_ids = {
        role: set(domain_table.loc[
            domain_table.role.eq(role)
            & domain_table.pass_GA,
            "protein_id"
        ])
        for role in [
            "SusC_candidate", "SusD_like"
        ]
    }

    pair_index = pair_table.set_index("pair_id")

    for key, sub in intervals.groupby(
        ["genome_name", "contig"],
        sort=True
    ):

        genome, contig = key
        g = groups[key]

        merged = []

        # Merge overlapping evidence intervals only.
        # Adjacent but nonoverlapping intervals remain separate.

        for r in sub.sort_values(
            ["low", "high"]
        ).itertuples():

            if merged and r.low <= merged[-1]["high"]:

                merged[-1]["high"] = max(
                    merged[-1]["high"], r.high
                )

                merged[-1]["pairs"].append(r.pair_id)

                merged[-1]["edge"] |= bool(r.edge)

            else:

                merged.append({
                    "low": r.low,
                    "high": r.high,
                    "pairs": [r.pair_id],
                    "edge": bool(r.edge)
                })

        for m in merged:

            locus_id = f"PUL_{len(loci)+1:05d}"

            region = g.iloc[
                m["low"]:m["high"]+1
            ].copy()

            anchors = pair_index.loc[m["pairs"]]

            c_ids = set(anchors.SusC_id)
            d_ids = set(anchors.SusD_id)

            deg = region[region.is_degradative]

            ga_pair = any(
                p.SusC_id in ga_ids["SusC_candidate"]
                and p.SusD_id in ga_ids["SusD_like"]
                for p in anchors.itertuples()
            )

            same_strand_ga_pair = any(
                p.SusC_id in ga_ids["SusC_candidate"]
                and p.SusD_id in ga_ids["SusD_like"]
                and p.same_strand
                and p.intervening_genes == 0
                for p in anchors.itertuples()
            )

            concordant = int(
                region.is_concordant_degradative.sum()
            )

            high_confidence = (
                same_strand_ga_pair
                and concordant >= 1
            )

            start = int(region.start.min())
            stop = int(region.stop.max())

            contig_length = int(
                region.contig_length.iloc[0]
            )

            region["PUL_id"] = locus_id

            region["anchor_SusC"] = (
                region.protein_id.isin(c_ids)
            )

            region["anchor_SusD"] = (
                region.protein_id.isin(d_ids)
            )

            region["sulfatase_selected"] = (
                region.protein_id.isin(sulf_ids)
            )

            region["relative_start"] = (
                region.start-start
            )

            region["relative_stop"] = (
                region.stop-start
            )

            loci.append({
                "PUL_id": locus_id,
                "genome_name": genome,
                "contig": contig,
                "start": start,
                "stop": stop,
                "length_bp": stop-start,
                "gene_count": len(region),
                "left_rank": m["low"],
                "right_rank": m["high"],
                "pair_count": len(m["pairs"]),
                "pair_ids": joined(m["pairs"]),
                "SusC_count": len(c_ids),
                "SusD_count": len(d_ids),
                "CAZyme_proteins": int(
                    region.is_CAZyme.sum()
                ),
                "degradative_proteins": len(deg),
                "concordant_degradative_proteins": (
                    concordant
                ),
                "sulfatase_proteins": int(
                    region.sulfatase_selected.sum()
                ),
                "CAZyme_families": joined(
                    f
                    for s in region.CAZyme_families
                    for f in s.split(";")
                ),
                "degradative_families": joined(
                    f
                    for s in deg.CAZyme_families
                    for f in s.split(";")
                    if f.startswith(("GH", "PL", "CE"))
                ),
                "GA_supported_pair": ga_pair,
                "same_strand_GA_adjacent_pair": (
                    same_strand_ga_pair
                ),
                "window_edge_truncated": m["edge"],
                "distance_left_contig_bp": start,
                "distance_right_contig_bp": (
                    contig_length-stop
                ),
                "touches_first_or_last_gene": (
                    m["low"] == 0
                    or m["high"] == len(g)-1
                ),
                "confidence": (
                    "High_operational"
                    if high_confidence
                    else "Candidate"
                )
            })

            locus_genes.append(region)

    return (
        pd.DataFrame(loci),
        pd.concat(locus_genes, ignore_index=True),
        win
    )

loci, locus_genes, _ = reconstruct(
    pairs, 10, primary
)

assert not loci.empty
assert loci.PUL_id.is_unique
assert loci.degradative_proteins.ge(1).all()
assert loci.SusC_count.ge(1).all()
assert loci.SusD_count.ge(1).all()

assert not locus_genes.duplicated([
    "genome_name", "gene_caller_id"
]).any()

loci = loci.merge(
    meta,
    on="genome_name",
    how="left",
    validate="many_to_one"
)

assert loci.genome_id.notna().all()

save(
    loci,
    "PUL_primary_candidate_loci.tsv"
)

save(
    locus_genes,
    "PUL_primary_candidate_genes.tsv"
)

high = loci[
    loci.confidence.eq("High_operational")
]

save(
    high,
    "PUL_high_confidence_candidates.tsv"
)

# ======================================================
# Sensitivity analysis
# ======================================================

print("=" * 60)
print("RECONSTRUCTION SENSITIVITY")
print("=" * 60)

sensitivity = []
sensitivity_genomes = []

scenarios = [
    ("Primary", 0.50, False, 0, 10),
    ("Coverage35", 0.35, False, 0, 10),
    ("Coverage70", 0.70, False, 0, 10),
    ("GA_required", 0.50, True, 0, 10),
    ("One_intervening", 0.50, False, 1, 10),
    ("Two_intervening", 0.50, False, 2, 10),
    ("Window5", 0.50, False, 0, 5),
    ("Window15", 0.50, False, 0, 15)
]

for name, cov, use_ga, gap, flank in scenarios:

    domains = select_domains(cov, use_ga)
    ps = find_pairs(domains, gap)

    ls, _, _ = reconstruct(
        ps, flank, domains
    )

    counts = (
        ls.groupby("genome_name").size()
        if len(ls)
        else pd.Series(dtype=int)
    )

    d = meta.copy()

    d["scenario"] = name
    d["PUL_count"] = (
        d.genome_name.map(counts)
        .fillna(0).astype(int)
    )

    d["PUL_per_Mbp"] = (
        d.PUL_count/d.genome_size_Mbp
    )

    sensitivity_genomes.append(d)

    sensitivity.append({
        "scenario": name,
        "coverage": cov,
        "require_GA": use_ga,
        "max_intervening_genes": gap,
        "flank": flank,
        "pairs": len(ps),
        "candidate_loci": len(ls),
        "genomes_with_loci": int(
            d.PUL_count.gt(0).sum()
        )
    })

sensitivity = pd.DataFrame(sensitivity)

sensitivity_genomes = pd.concat(
    sensitivity_genomes,
    ignore_index=True
)

assert int(sensitivity.loc[
    sensitivity.scenario.eq("Primary"),
    "candidate_loci"
].iloc[0]) == len(loci)

save(
    sensitivity,
    "PUL_reconstruction_sensitivity.tsv"
)

save(
    sensitivity_genomes,
    "PUL_sensitivity_genome_profiles.tsv"
)

print(sensitivity.to_string(index=False))

# ======================================================
# Genome and clade summaries
# ======================================================

gp = meta.copy()

for name, source in [
    ("SusC_count", coords[coords.is_SusC]),
    ("SusD_count", coords[coords.is_SusD]),
    ("Sulfatase_count", coords[coords.is_sulfatase]),
    ("Adjacent_pair_count", pairs),
    ("PUL_count", loci),
    ("High_confidence_PUL_count", high),
    ("Edge_truncated_PUL_count",
     loci[loci.window_edge_truncated])
]:

    counts = source.groupby("genome_name").size()

    gp[name] = (
        gp.genome_name.map(counts)
        .fillna(0).astype(int)
    )

    gp[name + "_per_Mbp"] = (
        gp[name]/gp.genome_size_Mbp
    )

assert gp.PUL_count.sum() == len(loci)

save(gp, "PUL_genome_profiles.tsv")

assigned = gp.clade.isin(CLADES)

datasets = {
    "MAG_41": gp[assigned & gp.is_MAG],
    "MAG_filtered_36": gp[
        assigned & gp.is_MAG & gp.pass_filtered
    ],
    "MAG_strict_20": gp[
        assigned & gp.is_MAG & gp.pass_strict
    ],
    "Assigned_44": gp[assigned]
}

summaries = []

for name, d in datasets.items():

    assert len(d) == int(name.rsplit("_", 1)[1])

    s = (
        d.groupby("clade")
        .agg(
            genomes=("genome_name", "nunique"),
            total_PULs=("PUL_count", "sum"),
            mean_PULs=("PUL_count", "mean"),
            median_PULs=("PUL_count", "median"),
            mean_PUL_per_Mbp=(
                "PUL_count_per_Mbp", "mean"
            ),
            high_confidence_PULs=(
                "High_confidence_PUL_count", "sum"
            ),
            edge_truncated_PULs=(
                "Edge_truncated_PUL_count", "sum"
            ),
            mean_sulfatase_per_Mbp=(
                "Sulfatase_count_per_Mbp", "mean"
            )
        )
        .reset_index()
    )

    s["dataset"] = name
    summaries.append(s)

clade_summary = pd.concat(
    summaries, ignore_index=True
)

save(
    clade_summary,
    "PUL_clade_summary.tsv"
)

# ======================================================
# Figures
# ======================================================

print("=" * 60)
print("FIGURES")
print("=" * 60)

mag = datasets["MAG_41"]

def clade_plot(column, ylabel, name):

    fig, ax = plt.subplots(figsize=(7, 5))

    vals = [
        mag.loc[mag.clade.eq(c), column].to_numpy()
        for c in CLADES
    ]

    bp = ax.boxplot(
        vals,
        labels=CLADES,
        patch_artist=True,
        showfliers=False
    )

    rng = np.random.default_rng(42)

    for i, (box, c, v) in enumerate(
        zip(bp["boxes"], CLADES, vals), 1
    ):

        box.set_facecolor(COLORS[c])
        box.set_alpha(0.5)

        ax.scatter(
            i+rng.uniform(-0.09, 0.09, len(v)),
            v,
            color=COLORS[c],
            edgecolor="black",
            linewidth=0.3,
            s=20,
            zorder=3
        )

    ax.set_xlabel("Polaribacter clade")
    ax.set_ylabel(ylabel)

    figure(fig, name)

clade_plot(
    "PUL_count",
    "Candidate loci per genome",
    "WP6_F01_PUL_counts"
)

clade_plot(
    "PUL_count_per_Mbp",
    "Candidate loci per Mbp",
    "WP6_F02_PUL_density"
)

clade_plot(
    "Sulfatase_count_per_Mbp",
    "Sulfatase candidates per Mbp",
    "WP6_F03_sulfatase_density"
)

clade_plot(
    "High_confidence_PUL_count_per_Mbp",
    "High-confidence candidate loci per Mbp",
    "WP6_F04_high_confidence_density"
)

fig, ax = plt.subplots(figsize=(9, 5))

ax.barh(
    sensitivity.scenario,
    sensitivity.candidate_loci,
    color="#4477AA"
)

ax.invert_yaxis()
ax.set_xlabel("Number of candidate loci")

figure(fig, "WP6_F05_reconstruction_sensitivity")

# ======================================================
# Final integrity and WP6.06 inputs
# ======================================================

for path, checksum in hashes.items():

    assert sha(path) == checksum, (
        f"Input modified: {path}"
    )

save(
    pd.DataFrame([
        {"path": p, "sha256": h}
        for p, h in hashes.items()
    ]),
    "PUL_input_manifest.tsv"
)

audit = pd.DataFrame([
    ["Genomes", len(meta)],
    ["Gene_records", len(coords)],
    ["Mapped_proteins", coords.protein_id.notna().sum()],
    ["Nonprotein_records", len(nonprotein)],
    ["Primary_SusC", int(coords.is_SusC.sum())],
    ["Primary_SusD", int(coords.is_SusD.sum())],
    ["Primary_sulfatases", int(coords.is_sulfatase.sum())],
    ["Adjacent_pairs", len(pairs)],
    ["Ambiguous_adjacent_pairs", len(ambiguous)],
    ["Pairs_with_up_to_two_intervening", len(all_pairs)],
    ["Candidate_loci", len(loci)],
    ["High_confidence_candidates", len(high)],
    ["Edge_truncated_candidates",
     int(loci.window_edge_truncated.sum())],
    ["Genomes_with_candidate_loci",
     loci.genome_name.nunique()],
    ["Sensitivity_scenarios", len(sensitivity)],
    ["Figures", len(FIGURES)],
    ["Figure_files", 3*len(FIGURES)],
    ["Input_integrity", "PASS"],
    ["Visual_inspection", "PENDING"],
    ["Biological_boundaries", "NOT_VALIDATED"],
    ["Substrate_prediction", "PENDING_WP6.06"]
], columns=["metric", "value"])

save(audit, "PUL_WP6_03_05_audit.tsv")

print("\n=== PRIMARY MAG CLADE SUMMARY ===")

print(
    clade_summary[
        clade_summary.dataset.eq("MAG_41")
    ].to_string(index=False)
)

print("\n=== FINAL AUDIT ===")
print(audit.to_string(index=False))

print("TSV exports:", len(EXPORTS))
print("Execution seconds:", round(time.time()-START, 2))

print("PASS: WP6.05")
print("PASS: WP6.03-05 COMPLETE")

