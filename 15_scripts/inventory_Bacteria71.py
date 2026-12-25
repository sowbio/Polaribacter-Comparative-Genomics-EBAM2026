import sqlite3
import re
import math
from pathlib import Path

import pandas as pd

# ==================================================
# 1. INPUT AND OUTPUT
# ==================================================

SOURCE = "Bacteria_71"

OUTPUT = Path("05_phylogenomics/metadata")
OUTPUT.mkdir(parents=True, exist_ok=True)

genomes = pd.read_csv(
    "00_metadata/external-genomes.tsv",
    sep="\t"
)

assert len(genomes) == 48
assert genomes["name"].is_unique

# ==================================================
# 2. READ HMM MARKERS
# ==================================================

records = []
reference_markers = None

for row in genomes.itertuples(index=False):

    db = Path(row.contigs_db_path).resolve()

    assert db.is_file(), db

    conn = sqlite3.connect(
        db.as_uri() + "?mode=ro",
        uri=True
    )

    info = conn.execute(
        """
        SELECT genes
        FROM hmm_hits_info
        WHERE source = ?
        """,
        (SOURCE,)
    ).fetchall()

    assert len(info) == 1, row.name

    markers = sorted(set(
        x for x in re.split(
            r"[,;\s]+", info[0][0]
        ) if x
    ))

    assert len(markers) == 71, (
        row.name, len(markers)
    )

    if reference_markers is None:
        reference_markers = markers

    assert markers == reference_markers

    hits = conn.execute(
        """
        SELECT gene_name,
               COUNT(DISTINCT gene_callers_id)
        FROM hmm_hits
        WHERE source = ?
        GROUP BY gene_name
        """,
        (SOURCE,)
    ).fetchall()

    conn.close()

    counts = dict(hits)

    assert set(counts).issubset(
        reference_markers
    )

    record = {"genome": row.name}

    for marker in reference_markers:
        record[marker] = counts.get(marker, 0)

    records.append(record)

    present = sum(
        v > 0 for v in counts.values()
    )

    single = sum(
        v == 1 for v in counts.values()
    )

    multi = sum(
        v > 1 for v in counts.values()
    )

    print(
        f"[OK] {row.name}: "
        f"present={present}, "
        f"single={single}, "
        f"multi={multi}",
        flush=True
    )

# ==================================================
# 3. COPY NUMBER MATRIX
# ==================================================

matrix = pd.DataFrame(records).set_index(
    "genome"
)

assert matrix.shape == (48, 71)

matrix.to_csv(
    OUTPUT / "Bacteria71_copy_number.tsv",
    sep="\t"
)

# ==================================================
# 4. SUMMARY PER GENOME
# ==================================================

genome_summary = pd.DataFrame({
    "markers_present": (matrix > 0).sum(axis=1),
    "markers_absent": (matrix == 0).sum(axis=1),
    "single_copy": (matrix == 1).sum(axis=1),
    "multi_copy": (matrix > 1).sum(axis=1),
    "total_copies": matrix.sum(axis=1)
})

genome_summary.to_csv(
    OUTPUT / "Bacteria71_genome_summary.tsv",
    sep="\t"
)

# ==================================================
# 5. SUMMARY PER MARKER
# ==================================================

marker_summary = pd.DataFrame({
    "genomes_present": (matrix > 0).sum(axis=0),
    "genomes_absent": (matrix == 0).sum(axis=0),
    "genomes_single_copy": (matrix == 1).sum(axis=0),
    "genomes_multi_copy": (matrix > 1).sum(axis=0),
    "total_copies": matrix.sum(axis=0)
})

marker_summary["prevalence_percent"] = (
    100 * marker_summary["genomes_present"]
    / len(matrix)
).round(2)

marker_summary.index.name = "marker"

marker_summary.to_csv(
    OUTPUT / "Bacteria71_marker_summary.tsv",
    sep="\t"
)

# ==================================================
# 6. COMPARE SELECTION THRESHOLDS
# ==================================================

threshold_results = []

for threshold in [100, 95, 90, 80]:

    required = math.ceil(
        len(matrix) * threshold / 100
    )

    prevalent = (
        marker_summary["genomes_present"]
        >= required
    )

    no_duplicates = (
        marker_summary["genomes_multi_copy"]
        == 0
    )

    selected = marker_summary.index[
        prevalent & no_duplicates
    ].tolist()

    threshold_results.append({
        "threshold_percent": threshold,
        "required_genomes": required,
        "prevalent_markers": int(prevalent.sum()),
        "single_copy_markers": len(selected)
    })

    output_file = (
        OUTPUT /
        f"Bacteria71_selected_{threshold}.txt"
    )

    output_file.write_text(
        "\n".join(selected)
        + ("\n" if selected else "")
    )

thresholds = pd.DataFrame(threshold_results)

thresholds.to_csv(
    OUTPUT / "Bacteria71_threshold_comparison.tsv",
    sep="\t",
    index=False
)

# ==================================================
# 7. FINAL SUMMARY
# ==================================================

print("\n=== MATRIX DIMENSIONS ===")
print(matrix.shape)

print("\n=== GENOME SUMMARY ===")
print(genome_summary.to_string())

print("\n=== MARKER SUMMARY ===")
print(marker_summary.to_string())

print("\n=== THRESHOLD COMPARISON ===")
print(thresholds.to_string(index=False))

print("\n=== TOTAL OBSERVATIONS ===")
print("Absent:", int((matrix == 0).sum().sum()))
print("Single copy:", int((matrix == 1).sum().sum()))
print("Multi copy:", int((matrix > 1).sum().sum()))

print("\nBacteria_71 inventory completed.")
