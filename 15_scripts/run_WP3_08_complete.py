from pathlib import Path
import subprocess
import sqlite3
import hashlib
import json
import time
import shutil
import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path("07_pangenome")
OUT = ROOT / "clade_pangenomes"
STATS = OUT / "statistics"
LOGS = Path("16_logs/WP3_08")
FIG = Path("13_figures/WP3_clade_pangenomes")

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

EXPECTED = {
    "1-a": 9,
    "1-b": 5,
    "2-a": 11,
    "2-b": 4,
    "3-a": 9,
    "3-b": 6
}

COLORS = [
    "#4477AA", "#66CCEE", "#228833",
    "#CCBB44", "#EE6677", "#AA3377"
]

THREADS = 4

PARAMETERS = [
    "--minbit", "0.5",
    "--mcl-inflation", "2",
    "--min-percent-identity", "0",
    "--min-occurrence", "1",
    "--align-with", "muscle",
    "-T", str(THREADS)
]

GLOBAL_PAN = (
    ROOT / "global/Polaribacter_48/"
    "Polaribacter_48-PAN.db"
)

GLOBAL_STORAGE = (
    ROOT / "genomes_storage/"
    "Polaribacter_48-GENOMES.db"
)

for directory in [OUT, STATS, LOGS]:
    directory.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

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

START = time.time()

# ============================================================
# FUNCTIONS
# ============================================================

def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70, flush=True)

def checksum(path):
    h = hashlib.sha256()

    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)

    return h.hexdigest()

def connect_readonly(path):
    return sqlite3.connect(
        path.resolve().as_uri() + "?mode=ro",
        uri=True
    )

def integrity(path):
    assert path.is_file(), path

    with connect_readonly(path) as con:
        result = con.execute(
            "PRAGMA integrity_check"
        ).fetchone()[0]

    assert result == "ok", (path, result)

def query(path, sql):
    with connect_readonly(path) as con:
        return pd.read_sql_query(sql, con)

def run(command, log):
    print("\nCOMMAND:", " ".join(map(str, command)))

    start = time.time()

    with open(log, "w") as f:
        process = subprocess.Popen(
            list(map(str, command)),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1
        )

        for line in process.stdout:
            f.write(line)
            f.flush()

            print(line, end="", flush=True)

        code = process.wait()

    assert code == 0, (
        "Command failed", code, str(log)
    )

    elapsed = time.time() - start

    print(f"Execution time: {elapsed:.2f} seconds")

    return elapsed

def export(df, name):
    path = STATS / name

    df.to_csv(
        path,
        sep="\t",
        index=False,
        float_format="%.8f"
    )

    print(f"EXPORT: {name} | {len(df)} rows")

def save(fig, name):
    for fmt in ["PDF", "SVG", "PNG"]:

        path = FIG / fmt / f"{name}.{fmt.lower()}"

        fig.savefig(
            path,
            dpi=600,
            bbox_inches="tight",
            pad_inches=0.15
        )

        assert path.stat().st_size > 0

    plt.close(fig)

    print(f"PASS : {name}")

def preserve_incomplete(path):
    if path.exists():
        target = path.with_name(
            path.name + ".incomplete_" +
            str(time.time_ns())
        )

        path.rename(target)

        print("Preserved incomplete output:", target)

# ============================================================
# WP3.08A - INPUT VALIDATION
# ============================================================

section("WP3.08A - INPUT VALIDATION")

for tool in [
    "anvi-gen-genomes-storage",
    "anvi-pan-genome",
    "diamond",
    "mcl",
    "muscle"
]:
    assert shutil.which(tool), f"Missing tool: {tool}"

    print(tool, "PASS")

integrity(GLOBAL_PAN)
integrity(GLOBAL_STORAGE)

original_hashes = {
    str(GLOBAL_PAN): checksum(GLOBAL_PAN),
    str(GLOBAL_STORAGE): checksum(GLOBAL_STORAGE)
}

metadata = pd.read_csv(
    ROOT / "statistics/clade_specific/"
    "PAN_clade_specific_metadata.tsv",
    sep="\t"
)

baseline = pd.read_csv(
    ROOT / "statistics/clade_specific/"
    "PAN_clade_specific_baseline.tsv",
    sep="\t"
).set_index("clade")

metadata["clade"] = (
    metadata["clade"]
    .fillna("unassigned")
    .astype(str)
    .str.lower()
)

assert len(metadata) == 48
assert metadata["genome_name"].is_unique

assigned = metadata[
    metadata["clade"].isin(CLADES)
]

assert len(assigned) == 44

external = pd.read_csv(
    "00_metadata/external-genomes.tsv",
    sep="\t"
)

assert external["name"].is_unique

assert set(external["name"]) == set(
    metadata["genome_name"]
)

for path in external["contigs_db_path"]:
    assert Path(path).is_file(), path

global_genes = query(
    GLOBAL_STORAGE,
    """
    SELECT genome_name, gene_caller_id
    FROM gene_info
    """
)

global_members = query(
    GLOBAL_PAN,
    """
    SELECT genome_name,
           gene_caller_id,
           gene_cluster_id
    FROM gene_clusters
    """
)

assert len(global_genes) == 106541
assert len(global_members) == 106539

assert not global_genes.duplicated().any()

assert not global_members.duplicated([
    "genome_name", "gene_caller_id"
]).any()

groups = {}

for c in CLADES:

    names = sorted(
        assigned.loc[
            assigned["clade"].eq(c),
            "genome_name"
        ]
    )

    assert len(names) == EXPECTED[c]

    directory = OUT / f"Clade_{c}"
    directory.mkdir(exist_ok=True)

    group = external[
        external["name"].isin(names)
    ].copy()

    assert len(group) == EXPECTED[c]

    group_file = directory / "external-genomes.tsv"

    group.to_csv(
        group_file,
        sep="\t",
        index=False
    )

    groups[c] = {
        "names": names,
        "directory": directory,
        "group_file": group_file
    }

    print(f"Clade {c}: {len(names)} genomes")

print("PASS : WP3.08A")

# ============================================================
# WP3.08B/C - STORAGE AND PANGENOME CONSTRUCTION
# ============================================================

records = []
timing_records = []
prevalence_records = []
cluster_records = []
mapping_records = []
missing_records = []

for c in CLADES:

    section(f"CLADE {c} - STORAGE AND PANGENOME")

    g = groups[c]
    names = g["names"]
    directory = g["directory"]

    project = "Polaribacter_" + c.replace("-", "_")

    storage = directory / f"{project}-GENOMES.db"

    pan_dir = directory / "PAN"

    pan = pan_dir / f"{project}-PAN.db"

    storage_done = directory / "storage.done.json"
    pan_done = directory / "pan.done.json"

    group = pd.read_csv(
        g["group_file"], sep="\t"
    )

    signature = {
        "genomes": names,
        "contigs_sha256": {
            row["name"]: checksum(
                Path(row["contigs_db_path"])
            )
            for _, row in group.iterrows()
        }
    }

    # --------------------------------------------------------
    # STORAGE
    # --------------------------------------------------------

    storage_reused = False
    storage_seconds = 0.0

    if storage_done.exists() and storage.exists():

        marker = json.loads(
            storage_done.read_text()
        )

        if (
            marker["signature"] == signature
            and marker["sha256"] == checksum(storage)
        ):
            integrity(storage)
            storage_reused = True

    if storage_reused:

        print("RESUME: validated storage reused")

    else:

        preserve_incomplete(storage)

        if storage_done.exists():
            storage_done.unlink()

        storage_seconds = run([
            "anvi-gen-genomes-storage",
            "-e", g["group_file"],
            "-o", storage
        ], LOGS / f"Clade_{c}_storage.log")

        integrity(storage)

        storage_done.write_text(
            json.dumps({
                "signature": signature,
                "sha256": checksum(storage)
            }, indent=2)
        )

    local_genes = query(
        storage,
        """
        SELECT genome_name, gene_caller_id
        FROM gene_info
        """
    )

    expected_genes = global_genes[
        global_genes["genome_name"].isin(names)
    ]

    local_keys = set(
        local_genes.itertuples(
            index=False, name=None
        )
    )

    expected_keys = set(
        expected_genes.itertuples(
            index=False, name=None
        )
    )

    assert local_keys == expected_keys
    assert len(local_genes) == len(local_keys)

    print("Storage gene membership: PASS")

    # --------------------------------------------------------
    # INDEPENDENT PANGENOME
    # --------------------------------------------------------

    pan_signature = {
        "storage_sha256": checksum(storage),
        "parameters": PARAMETERS,
        "project": project
    }

    pan_reused = False
    pan_seconds = 0.0

    if pan_done.exists() and pan.exists():

        marker = json.loads(pan_done.read_text())

        if (
            marker["signature"] == pan_signature
            and marker["sha256"] == checksum(pan)
        ):
            integrity(pan)
            pan_reused = True

    if pan_reused:

        print("RESUME: validated pangenome reused")

    else:

        preserve_incomplete(pan_dir)

        if pan_done.exists():
            pan_done.unlink()

        pan_seconds = run([
            "anvi-pan-genome",
            "-g", storage,
            "-n", project,
            "-o", pan_dir,
            *PARAMETERS
        ], LOGS / f"Clade_{c}_pangenome.log")

        integrity(pan)

        pan_done.write_text(
            json.dumps({
                "signature": pan_signature,
                "sha256": checksum(pan)
            }, indent=2)
        )

    # ========================================================
    # WP3.08D - STATISTICS
    # ========================================================

    members = query(
        pan,
        """
        SELECT genome_name,
               gene_caller_id,
               gene_cluster_id
        FROM gene_clusters
        """
    )

    assert not members.empty

    assert set(members["genome_name"]) == set(names)

    assert not members.duplicated([
        "genome_name", "gene_caller_id"
    ]).any()

    pan_keys = set(
        members[[
            "genome_name", "gene_caller_id"
        ]].itertuples(index=False, name=None)
    )

    assert pan_keys <= local_keys

    missing = local_keys - pan_keys

    for genome, gene in sorted(missing):

        missing_records.append({
            "clade": c,
            "genome_name": genome,
            "gene_caller_id": gene
        })

    matrix = pd.crosstab(
        members["gene_cluster_id"],
        members["genome_name"]
    ).reindex(columns=names, fill_value=0)

    n = len(names)

    assert matrix.shape[1] == n
    assert matrix.to_numpy().sum() == len(members)

    prevalence = matrix.gt(0).sum(axis=1)
    copies = matrix.sum(axis=1)

    core = prevalence.eq(n)

    scg = core & matrix.eq(1).all(axis=1)

    multicopy_core = core & ~scg

    soft_threshold = int(np.ceil(0.95 * n))

    soft = prevalence.ge(soft_threshold)

    specific = prevalence.eq(1)

    singleton = specific & copies.eq(1)

    for k in range(1, n + 1):

        prevalence_records.append({
            "clade": c,
            "genomes": n,
            "genomes_present": k,
            "prevalence_pct": 100 * k / n,
            "gene_clusters": int(
                prevalence.eq(k).sum()
            )
        })

    detail = pd.DataFrame({
        "clade": c,
        "gene_cluster_id": matrix.index,
        "genomes_present": prevalence.to_numpy(),
        "gene_copies": copies.to_numpy(),
        "is_core": core.to_numpy(),
        "is_single_copy_core": scg.to_numpy(),
        "is_multicopy_core": multicopy_core.to_numpy()
    })

    cluster_records.append(detail)

    # ========================================================
    # WP3.08E - COMPARISON WITH GLOBAL PANGENOME
    # ========================================================

    reference = global_members[
        global_members["genome_name"].isin(names)
    ].copy()

    reference_matrix = pd.crosstab(
        reference["gene_cluster_id"],
        reference["genome_name"]
    ).reindex(columns=names, fill_value=0)

    global_clusters = len(reference_matrix)

    global_core = int(
        reference_matrix.gt(0).all(axis=1).sum()
    )

    assert global_clusters == baseline.loc[
        c, "pangenome_clusters"
    ]

    assert global_core == baseline.loc[
        c, "core_strict"
    ]

    # Match clusters by shared gene membership,
    # never by cluster ID alone.

    joined = members.merge(
        reference,
        on=["genome_name", "gene_caller_id"],
        suffixes=("_local", "_global"),
        how="inner",
        validate="one_to_one"
    )

    overlap = (
        joined.groupby([
            "gene_cluster_id_local",
            "gene_cluster_id_global"
        ])
        .size()
        .rename("shared_genes")
        .reset_index()
    )

    local_sizes = members.groupby(
        "gene_cluster_id"
    ).size()

    global_sizes = reference.groupby(
        "gene_cluster_id"
    ).size()

    overlap["local_cluster_genes"] = (
        overlap["gene_cluster_id_local"]
        .map(local_sizes)
    )

    overlap["global_cluster_genes_in_clade"] = (
        overlap["gene_cluster_id_global"]
        .map(global_sizes)
    )

    overlap["membership_jaccard"] = (
        overlap["shared_genes"] /
        (
            overlap["local_cluster_genes"] +
            overlap["global_cluster_genes_in_clade"] -
            overlap["shared_genes"]
        )
    )

    overlap["exact_membership_match"] = (
        overlap["membership_jaccard"].eq(1)
    )

    overlap.insert(0, "clade", c)

    mapping_records.append(overlap)

    exact = int(
        overlap["exact_membership_match"].sum()
    )

    local_to_global = overlap.groupby(
        "gene_cluster_id_local"
    ).size()

    global_to_local = overlap.groupby(
        "gene_cluster_id_global"
    ).size()

    record = {
        "clade": c,
        "genomes": n,
        "storage_genes": len(local_genes),
        "pangenome_genes": len(members),
        "missing_genes": len(missing),
        "independent_pangenome": len(matrix),
        "independent_core": int(core.sum()),
        "independent_core_pct":
            100 * core.sum() / len(matrix),
        "single_copy_core": int(scg.sum()),
        "multicopy_core": int(multicopy_core.sum()),
        "soft_core_threshold": soft_threshold,
        "soft_core_inclusive": int(soft.sum()),
        "accessory_clusters": int((~core).sum()),
        "genome_specific": int(specific.sum()),
        "true_singletons": int(singleton.sum()),
        "global_extracted_pangenome": global_clusters,
        "global_extracted_core": global_core,
        "pangenome_difference":
            len(matrix) - global_clusters,
        "core_difference":
            int(core.sum()) - global_core,
        "shared_gene_memberships": len(joined),
        "exact_cluster_matches": exact,
        "exact_match_pct_local":
            100 * exact / len(matrix),
        "local_clusters_mapping_multiple_global":
            int(local_to_global.gt(1).sum()),
        "global_clusters_mapping_multiple_local":
            int(global_to_local.gt(1).sum())
    }

    assert (
        record["single_copy_core"] +
        record["multicopy_core"]
        == record["independent_core"]
    )

    assert (
        record["independent_core"] +
        record["accessory_clusters"]
        == record["independent_pangenome"]
    )

    records.append(record)

    timing_records.append({
        "clade": c,
        "storage_reused": storage_reused,
        "pan_reused": pan_reused,
        "storage_seconds": storage_seconds,
        "pan_seconds": pan_seconds
    })

    print("\n========== CLADE SUMMARY ==========")

    for key, value in record.items():
        print(f"{key}: {value}")

    print(f"PASS : CLADE {c}")

# ============================================================
# WP3.08F - FINAL VALIDATION AND EXPORT
# ============================================================

section("WP3.08F - FINAL VALIDATION")

summary = pd.DataFrame(records)

prevalence_table = pd.DataFrame(
    prevalence_records
)

clusters = pd.concat(
    cluster_records, ignore_index=True
)

overlaps = pd.concat(
    mapping_records, ignore_index=True
)

missing_table = pd.DataFrame(
    missing_records,
    columns=[
        "clade",
        "genome_name",
        "gene_caller_id"
    ]
)

assert len(summary) == 6
assert summary["genomes"].sum() == 44

assert not clusters.duplicated([
    "clade", "gene_cluster_id"
]).any()

assert (
    summary["pangenome_genes"] +
    summary["missing_genes"]
).eq(summary["storage_genes"]).all()

assert (
    summary["independent_core"] <=
    summary["independent_pangenome"]
).all()

assert overlaps[
    "membership_jaccard"
].between(0, 1).all()

for c in CLADES:

    s = summary[
        summary["clade"].eq(c)
    ].iloc[0]

    p = prevalence_table[
        prevalence_table["clade"].eq(c)
    ]

    assert p["gene_clusters"].sum() == (
        s["independent_pangenome"]
    )

    assert p.loc[
        p["genomes_present"].eq(EXPECTED[c]),
        "gene_clusters"
    ].sum() == s["independent_core"]

for path, original in original_hashes.items():

    assert checksum(Path(path)) == original

    print("Original database unchanged:", path)

export(
    summary,
    "PAN_independent_clade_summary.tsv"
)

export(
    prevalence_table,
    "PAN_independent_clade_prevalence.tsv"
)

export(
    clusters,
    "PAN_independent_clade_cluster_details.tsv"
)

export(
    overlaps,
    "PAN_local_global_cluster_membership.tsv"
)

export(
    missing_table,
    "PAN_independent_missing_genes.tsv"
)

export(
    pd.DataFrame(timing_records),
    "PAN_independent_execution_times.tsv"
)

print("PASS : WP3.08F")

# ============================================================
# WP3.08G - SCIENTIFIC FIGURES
# ============================================================

section("WP3.08G - FIGURES")

s = summary.set_index("clade").loc[CLADES]

x = np.arange(6)

# ------------------------------------------------------------
# CLP01 - Pangenome comparison
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 5))

ax.bar(
    x - 0.18,
    s["global_extracted_pangenome"],
    width=0.36,
    color="#999999",
    label="Extracted from global pangenome"
)

ax.bar(
    x + 0.18,
    s["independent_pangenome"],
    width=0.36,
    color=COLORS,
    label="Independent clustering"
)

ax.set_xticks(x)
ax.set_xticklabels(CLADES)
ax.set_xlabel("Clade")
ax.set_ylabel("Gene clusters")
ax.set_title("Independent and global-derived pangenomes")
ax.legend()
ax.grid(axis="y", alpha=0.15)

save(fig, "CLP01_pangenome_comparison")

# ------------------------------------------------------------
# CLP02 - Core comparison
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 5))

ax.bar(
    x - 0.18,
    s["global_extracted_core"],
    width=0.36,
    color="#999999",
    label="Global-derived core"
)

ax.bar(
    x + 0.18,
    s["independent_core"],
    width=0.36,
    color=COLORS,
    label="Independent core"
)

ax.set_xticks(x)
ax.set_xticklabels(CLADES)
ax.set_xlabel("Clade")
ax.set_ylabel("Core gene clusters")
ax.set_title("Strict core genome comparison")
ax.legend()
ax.grid(axis="y", alpha=0.15)

save(fig, "CLP02_core_comparison")

# ------------------------------------------------------------
# CLP03 - Core and accessory composition
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 5))

bottom = np.zeros(6)

for column, color, label in [
    ("single_copy_core", "#4477AA", "Single-copy core"),
    ("multicopy_core", "#66CCEE", "Multicopy core"),
    ("accessory_clusters", "#228833", "Accessory")
]:

    values = (
        100 * s[column] /
        s["independent_pangenome"]
    ).to_numpy()

    ax.bar(
        x, values,
        bottom=bottom,
        color=color,
        label=label
    )

    bottom += values

assert np.allclose(bottom, 100)

ax.set_xticks(x)
ax.set_xticklabels(CLADES)
ax.set_ylim(0, 100)
ax.set_ylabel("Pangenome composition (%)")
ax.set_title("Independent clade pangenome composition")
ax.legend()

save(fig, "CLP03_pangenome_composition")

# ------------------------------------------------------------
# CLP04 - Cluster prevalence
# ------------------------------------------------------------

fig, axes = plt.subplots(2, 3, figsize=(13, 8))

for ax, c, color in zip(
    axes.flat, CLADES, COLORS
):

    d = prevalence_table[
        prevalence_table["clade"].eq(c)
    ]

    ax.bar(
        d["genomes_present"],
        d["gene_clusters"],
        color=color
    )

    ax.set_xticks(d["genomes_present"])

    ax.set_title(
        f"Clade {c} (n={EXPECTED[c]})"
    )

    ax.set_xlabel("Genomes containing cluster")
    ax.set_ylabel("Gene clusters")
    ax.grid(axis="y", alpha=0.15)

fig.tight_layout()

save(fig, "CLP04_cluster_prevalence")

# ------------------------------------------------------------
# CLP05 - Exact cluster membership concordance
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 5))

values = s["exact_match_pct_local"]

ax.bar(x, values, color=COLORS)

for i, value in enumerate(values):

    ax.text(
        i, value + 1,
        f"{value:.1f}%",
        ha="center",
        fontsize=9
    )

ax.set_xticks(x)
ax.set_xticklabels(CLADES)
ax.set_ylim(0, 110)
ax.set_ylabel("Exact membership matches (%)")
ax.set_title("Local-global cluster membership concordance")
ax.grid(axis="y", alpha=0.15)

save(fig, "CLP05_cluster_membership_concordance")

# ------------------------------------------------------------
# CLP06 - Gene integration
# ------------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 5))

integration = (
    100 * s["pangenome_genes"] /
    s["storage_genes"]
)

ax.bar(x, integration, color=COLORS)

for i, c in enumerate(CLADES):

    ax.text(
        i, integration.loc[c] + 1,
        f"{int(s.loc[c, 'missing_genes'])} missing",
        ha="center",
        fontsize=9
    )

ax.set_xticks(x)
ax.set_xticklabels(CLADES)
ax.set_ylim(0, 110)
ax.set_ylabel("Storage genes integrated (%)")
ax.set_title("Gene integration into independent pangenomes")

save(fig, "CLP06_gene_integration")

# ============================================================
# FINAL AUDIT
# ============================================================

section("FINAL WP3.08 AUDIT")

for fmt in ["PDF", "SVG", "PNG"]:

    files = list(
        (FIG / fmt).glob(
            f"CLP*.{fmt.lower()}"
        )
    )

    assert len(files) == 6

    assert all(
        p.stat().st_size > 0 for p in files
    )

    print(f"{fmt}: 6/6 | PASS")

print("\n========== SCIENTIFIC SUMMARY ==========")

print(summary[[
    "clade",
    "genomes",
    "global_extracted_pangenome",
    "independent_pangenome",
    "global_extracted_core",
    "independent_core",
    "single_copy_core",
    "exact_match_pct_local"
]].round(3).to_string(index=False))

print("\n========== FINAL TOTALS ==========")

print("Clades:", len(summary))
print("Genomes:", summary["genomes"].sum())
print("Independent GENOMES.db: 6")
print("Independent PAN.db: 6")
print("TSV tables: 6")
print("Scientific figures: 6")
print("Graphic files: 18")
print("Original global databases: unchanged")

print(
    "Total execution time:",
    round((time.time() - START) / 60, 2),
    "minutes"
)

for stage in "ABCDEFG":
    print(f"WP3.08{stage}: PASS")

print("\nPASS : WP3.08 COMPLETE")
