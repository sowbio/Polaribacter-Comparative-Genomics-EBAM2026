from pathlib import Path
from collections import defaultdict, Counter
from contextlib import closing
import sqlite3
import csv

root = Path.cwd()

storage = (
    root / "07_pangenome/genomes_storage"
    / "Polaribacter_48-GENOMES.db"
)

def connect(path):
    return sqlite3.connect(
        path.resolve().as_uri() + "?mode=ro",
        uri=True
    )

stats = defaultdict(Counter)
examples = []

with open("00_metadata/external-genomes.tsv") as f:
    genomes = list(csv.DictReader(f, delimiter="\t"))

assert len(genomes) == 48

with closing(connect(storage)) as gs:

    for row in genomes:

        name = row["name"]
        db = Path(row["contigs_db_path"])

        original = defaultdict(list)
        stored = defaultdict(list)

        with closing(connect(db)) as conn:

            for gid, source, acc, func, ev in conn.execute("""
                SELECT gene_callers_id, source,
                       accession, function, e_value
                FROM gene_functions
            """):
                original[(gid, source)].append(
                    (acc, func, ev)
                )

            proteins_before = dict(conn.execute("""
                SELECT gene_callers_id, sequence
                FROM gene_amino_acid_sequences
                WHERE sequence IS NOT NULL
                  AND LENGTH(TRIM(sequence)) > 0
            """))

        proteins_after = dict(gs.execute("""
            SELECT gene_caller_id, aa_sequence
            FROM gene_info
            WHERE genome_name = ?
        """, (name,)))

        assert proteins_before == proteins_after, (
            f"Protein difference: {name}"
        )

        for gid, source, acc, func, ev in gs.execute("""
            SELECT gene_callers_id, source,
                   accession, function, e_value
            FROM gene_function_calls
            WHERE genome_name = ?
        """, (name,)):
            stored[(gid, source)].append(
                (acc, func, ev)
            )

        assert set(original) == set(stored), (
            f"Gene-source difference: {name}"
        )

        for key, before in original.items():

            gid, source = key
            after = stored[key]

            assert len(after) == 1

            stats[source]["pairs"] += 1

            if len(before) == 1:

                if before == after:
                    stats[source]["identical"] += 1
                else:
                    stats[source]["single_modified"] += 1

            else:

                stats[source]["multiple"] += 1

                if after[0] in before:
                    stats[source]["one_original_retained"] += 1
                else:
                    stats[source]["other_representation"] += 1

                if len(examples) < 8:
                    examples.append(
                        (name, gid, source, before, after)
                    )

        print(f"PASS : {name} | Proteins and pairs identical")

print("\n========== FUNCTIONAL STORAGE AUDIT ==========")

for source in sorted(stats):
    print(f"\n{source}")
    for key, value in sorted(stats[source].items()):
        print(f"  {key:28s}: {value}")

print("\n========== MULTIPLE ANNOTATION EXAMPLES ==========")

for name, gid, source, before, after in examples:
    print(f"\nGenome: {name}")
    print(f"Gene: {gid} | Source: {source}")
    print("CONTIGS.db:", before)
    print("GENOMES.db:", after)

print("\nProtein sequences: IDENTICAL")
print("Gene-source pairs: IDENTICAL")
print("PASS : STORAGE STRUCTURAL AUDIT")
