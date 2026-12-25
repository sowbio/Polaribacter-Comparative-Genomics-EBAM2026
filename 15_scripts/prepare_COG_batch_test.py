from pathlib import Path
from Bio import SeqIO
import csv

base = Path("08_functional_annotation/COG/batch_test")

genomes = {
    "20110509_Bin_30_1": 2145,
    "20120524_Bin_96_2": 1931,
    "20100511_Bin_60": 2115
}

fasta_out = base / "batch_3_genomes.faa"
mapping_out = base / "gene_id_mapping.tsv"

records = []
mapping = []
global_id = 0

for genome, expected in genomes.items():

    fasta = base / "proteins" / f"{genome}.faa"
    proteins = list(SeqIO.parse(fasta, "fasta"))

    assert len(proteins) == expected, genome

    local_ids = [int(p.id) for p in proteins]

    assert len(set(local_ids)) == expected, genome
    assert all(len(p.seq) > 0 for p in proteins), genome

    start_id = global_id

    for protein in proteins:

        original_id = int(protein.id)

        mapping.append([
            global_id,
            genome,
            original_id
        ])

        protein.id = str(global_id)
        protein.name = str(global_id)
        protein.description = ""

        records.append(protein)

        global_id += 1

    print(
        f"{genome}: {len(proteins)} proteins | "
        f"IDs {start_id}-{global_id-1} | PASS"
    )

assert len(records) == 6191
assert len(mapping) == 6191
assert len({r.id for r in records}) == 6191

SeqIO.write(records, fasta_out, "fasta")

with mapping_out.open("w", newline="") as handle:

    writer = csv.writer(
        handle, delimiter="\t", lineterminator="\n"
    )

    writer.writerow([
        "global_gene_id",
        "genome_id",
        "gene_callers_id"
    ])

    writer.writerows(mapping)

print("\n=== VALIDATION ===")
print("Genomes :", len(genomes))
print("Proteines :", len(records))
print("Identifiants uniques :", len({r.id for r in records}))
print("Correspondances :", len(mapping))
print("FASTA :", fasta_out)
print("Mapping :", mapping_out)
print("PASS : BATCH FASTA PREPARED")
