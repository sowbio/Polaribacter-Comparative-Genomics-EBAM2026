from pathlib import Path
import sqlite3
import csv

root = Path.cwd()
databases = sorted((root / "03_contigs_db").glob("*.db"))

sources = (
    "COG24_FUNCTION",
    "COG24_CATEGORY",
    "COG24_PATHWAY"
)

assert len(databases) == 48, "Nombre de bases incorrect"

output = root / "08_functional_annotation/COG/COG24_global_audit.tsv"
results = []

for db in databases:
    with sqlite3.connect(
        db.as_uri() + "?mode=ro", uri=True
    ) as conn:

        integrity = conn.execute(
            "PRAGMA integrity_check"
        ).fetchall()

        integrity_ok = integrity == [("ok",)]

        proteins = conn.execute("""
            SELECT COUNT(DISTINCT gene_callers_id)
            FROM gene_amino_acid_sequences
            WHERE sequence IS NOT NULL
            AND LENGTH(TRIM(sequence)) > 0
        """).fetchone()[0]

        counts = {}

        for source in sources:
            counts[source] = conn.execute("""
                SELECT COUNT(*)
                FROM gene_functions
                WHERE source = ?
            """, (source,)).fetchone()[0]

        annotated = conn.execute("""
            SELECT COUNT(DISTINCT f.gene_callers_id)
            FROM gene_functions AS f
            JOIN gene_amino_acid_sequences AS a
            ON f.gene_callers_id = a.gene_callers_id
            WHERE f.source = 'COG24_FUNCTION'
            AND LENGTH(TRIM(a.sequence)) > 0
        """).fetchone()[0]

        coverage = 100 * annotated / proteins if proteins else 0

        total = sum(counts.values())

        passed = (
            integrity_ok
            and proteins > 0
            and all(counts[s] > 0 for s in sources)
            and 0 < annotated <= proteins
        )

        status = "PASS" if passed else "FAIL"

        results.append([
            db.stem,
            proteins,
            annotated,
            proteins - annotated,
            counts["COG24_FUNCTION"],
            counts["COG24_CATEGORY"],
            counts["COG24_PATHWAY"],
            total,
            round(coverage, 4),
            status
        ])

        print(
            f"{db.stem:25s} | "
            f"{annotated:5d}/{proteins:5d} | "
            f"{coverage:6.2f}% | "
            f"{total:5d} annotations | {status}"
        )

with output.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "genome_id",
        "total_proteins",
        "annotated_genes",
        "unannotated_genes",
        "COG24_FUNCTION",
        "COG24_CATEGORY",
        "COG24_PATHWAY",
        "total_annotations",
        "coverage_percent",
        "status"
    ])
    writer.writerows(results)

total_proteins = sum(r[1] for r in results)
total_annotated = sum(r[2] for r in results)
total_annotations = sum(r[7] for r in results)
passed = sum(r[9] == "PASS" for r in results)

print("\n========== BILAN GLOBAL COG24 ==========")
print(f"Genomes verifies       : {len(results)}")
print(f"Genomes PASS           : {passed}/48")
print(f"Proteines totales      : {total_proteins}")
print(f"Genes annotes          : {total_annotated}")
print(f"Genes non annotes      : {total_proteins-total_annotated}")
print(f"Annotations totales    : {total_annotations}")
print(f"Couverture globale     : {100*total_annotated/total_proteins:.2f}%")
print(f"COG24_FUNCTION         : {sum(r[4] for r in results)}")
print(f"COG24_CATEGORY         : {sum(r[5] for r in results)}")
print(f"COG24_PATHWAY          : {sum(r[6] for r in results)}")
print(f"Fichier                : {output}")

assert passed == 48, "Echec de validation"
assert total_proteins == 106541, "Nombre de proteines different du WP1"

print("\nPASS : COG24 GLOBAL AUDIT")
