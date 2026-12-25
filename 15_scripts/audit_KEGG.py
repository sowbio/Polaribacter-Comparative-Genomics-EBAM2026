from pathlib import Path
from collections import Counter
import sqlite3
import csv

root = Path.cwd()

databases = sorted(
    (root / "03_contigs_db").glob("*.db")
)

backup_dir = (
    root / "08_functional_annotation"
    / "backups/post_COG24"
)

output = (
    root / "08_functional_annotation"
    / "KEGG/KEGG_global_audit.tsv"
)

sources = (
    "KOfam",
    "KEGG_Module",
    "KEGG_Class",
    "KEGG_BRITE"
)

def connect(db):
    return sqlite3.connect(
        db.resolve().as_uri() + "?mode=ro",
        uri=True
    )

def snapshot(db):
    with connect(db) as conn:

        assert conn.execute(
            "PRAGMA integrity_check"
        ).fetchall() == [("ok",)]

        proteins = Counter(conn.execute("""
            SELECT gene_callers_id, sequence
            FROM gene_amino_acid_sequences
        """).fetchall())

        annotations = Counter(conn.execute("""
            SELECT gene_callers_id, source,
                   accession, function, e_value
            FROM gene_functions
            WHERE source NOT IN (?, ?, ?, ?)
        """, sources).fetchall())

    return proteins, annotations

assert len(databases) == 48

results = []

for db in databases:

    backup = backup_dir / db.name

    assert snapshot(db) == snapshot(backup), (
        f"Original data changed: {db.name}"
    )

    with connect(db) as conn:

        proteins = {
            r[0] for r in conn.execute("""
                SELECT gene_callers_id
                FROM gene_amino_acid_sequences
                WHERE sequence IS NOT NULL
                AND LENGTH(TRIM(sequence)) > 0
            """)
        }

        def annotated_genes(source):
            return {
                r[0] for r in conn.execute("""
                    SELECT DISTINCT gene_callers_id
                    FROM gene_functions
                    WHERE source = ?
                """, (source,))
            }

        cog = annotated_genes("COG24_FUNCTION")
        kegg = annotated_genes("KOfam")

        assert cog <= proteins
        assert kegg <= proteins
        assert len(kegg) > 0

        counts = {
            source: conn.execute("""
                SELECT COUNT(*)
                FROM gene_functions
                WHERE source = ?
            """, (source,)).fetchone()[0]
            for source in sources
        }

        cog_rows = conn.execute("""
            SELECT COUNT(*)
            FROM gene_functions
            WHERE source IN (
                'COG24_FUNCTION',
                'COG24_CATEGORY',
                'COG24_PATHWAY'
            )
        """).fetchone()[0]

    both = cog & kegg
    cog_only = cog - kegg
    kegg_only = kegg - cog
    union = cog | kegg
    neither = proteins - union

    n = len(proteins)

    assert n == (
        len(both) + len(cog_only)
        + len(kegg_only) + len(neither)
    )

    row = {
        "genome_id": db.stem,
        "proteins": n,
        "COG_genes": len(cog),
        "KEGG_genes": len(kegg),
        "COG_only": len(cog_only),
        "KEGG_only": len(kegg_only),
        "both": len(both),
        "combined": len(union),
        "neither": len(neither),
        "COG_coverage": round(100*len(cog)/n, 4),
        "KEGG_coverage": round(100*len(kegg)/n, 4),
        "combined_coverage": round(
            100*len(union)/n, 4
        ),
        "COG_annotations": cog_rows,
        **counts,
        "KEGG_annotations": sum(counts.values()),
        "status": "PASS"
    }

    results.append(row)

    print(
        f"{db.stem:25s} | "
        f"KEGG: {len(kegg):5d}/{n:5d} | "
        f"{row['KEGG_coverage']:6.2f}% | "
        f"Combined: {row['combined_coverage']:6.2f}%"
        f" | PASS"
    )

with output.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=list(results[0]),
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(results)

def total(key):
    return sum(r[key] for r in results)

n = total("proteins")

assert n == 106541
assert total("COG_genes") == 82131
assert total("COG_annotations") == 193385

print("\n========== GLOBAL FUNCTIONAL AUDIT ==========")
print(f"Genomes validated     : {len(results)}/48")
print(f"Total proteins        : {n}")
print(f"COG annotated genes   : {total('COG_genes')}")
print(f"KEGG annotated genes  : {total('KEGG_genes')}")
print(f"COG only              : {total('COG_only')}")
print(f"KEGG only             : {total('KEGG_only')}")
print(f"Both databases        : {total('both')}")
print(f"Combined annotation   : {total('combined')}")
print(f"Neither database      : {total('neither')}")

for key in ("COG_genes", "KEGG_genes", "combined"):
    print(f"Coverage {key:12s}: {100*total(key)/n:.2f}%")

print("\n========== ANNOTATION COUNTS ==========")

for source in sources:
    print(f"{source:22s}: {total(source)}")

print(f"Total COG annotations : {total('COG_annotations')}")
print(f"Total KEGG annotations: {total('KEGG_annotations')}")
print(f"Combined annotations  : "
      f"{total('COG_annotations') + total('KEGG_annotations')}")

print("\nProtein sequences: IDENTICAL")
print("Pre-existing non-KEGG annotations: IDENTICAL")
print("SQLite integrity: 48/48 PASS")
print(f"Output: {output}")

print("\nPASS : KEGG GLOBAL AUDIT")
