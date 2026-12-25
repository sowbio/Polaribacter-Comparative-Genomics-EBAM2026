from pathlib import Path
from collections import Counter
import sqlite3

root = Path.cwd()

pan_db = (
    root / "07_pangenome/global/Polaribacter_48"
    / "Polaribacter_48-PAN.db"
)

storage_db = (
    root / "07_pangenome/genomes_storage"
    / "Polaribacter_48-GENOMES.db"
)

def connect(path):
    return sqlite3.connect(
        path.resolve().as_uri() + "?mode=ro",
        uri=True
    )

pan = connect(pan_db)
storage = connect(storage_db)

storage_rows = storage.execute("""
    SELECT genome_name, gene_caller_id
    FROM gene_info
""").fetchall()

pan_rows = pan.execute("""
    SELECT genome_name, gene_caller_id
    FROM gene_clusters
""").fetchall()

storage_counts = Counter(storage_rows)
pan_counts = Counter(pan_rows)

storage_genes = set(storage_counts)
pan_genes = set(pan_counts)

missing = storage_genes - pan_genes
unexpected = pan_genes - storage_genes

storage_duplicates = {
    key: n for key, n in storage_counts.items()
    if n > 1
}

pan_duplicates = {
    key: n for key, n in pan_counts.items()
    if n > 1
}

print("========== GENE MEMBERSHIP AUDIT ==========")

print("Storage rows:", len(storage_rows))
print("Storage unique genes:", len(storage_genes))
print("PAN rows:", len(pan_rows))
print("PAN unique genes:", len(pan_genes))
print("Shared genes:", len(storage_genes & pan_genes))
print("Missing genes:", len(missing))
print("Unexpected genes:", len(unexpected))
print("Storage duplicates:", len(storage_duplicates))
print("PAN duplicates:", len(pan_duplicates))

print("\n========== MISSING GENE DETAILS ==========")

for genome, gene_id in sorted(missing):

    row = storage.execute("""
        SELECT aa_sequence, dna_sequence, partial, length
        FROM gene_info
        WHERE genome_name = ?
        AND gene_caller_id = ?
    """, (genome, gene_id)).fetchone()

    aa, dna, partial, length = row

    print("\nGenome:", genome)
    print("Gene caller ID:", gene_id)
    print("Partial gene:", partial)
    print("Stored length:", length)
    print("Protein length:", len(aa or ""))
    print("DNA length:", len(dna or ""))
    print("Protein sequence:", aa)
    print("DNA sequence:", dna)

    annotations = storage.execute("""
        SELECT source, accession, function, e_value
        FROM gene_function_calls
        WHERE genome_name = ?
        AND gene_callers_id = ?
    """, (genome, gene_id)).fetchall()

    print("Functional annotations:", len(annotations))

    for annotation in annotations:
        print(annotation)

print("\n========== UNEXPECTED GENES ==========")

for gene in sorted(unexpected):
    print(gene)

print("\n========== DUPLICATE MEMBERSHIPS ==========")

print("Storage:", storage_duplicates)
print("PAN:", pan_duplicates)

pan.close()
storage.close()

assert not unexpected, "Unexpected genes in PAN"
assert not storage_duplicates, "Duplicate storage genes"
assert not pan_duplicates, "Duplicate PAN memberships"

print("\nPASS : GENE MEMBERSHIP STRUCTURE")
print("Missing genes require biological investigation.")

