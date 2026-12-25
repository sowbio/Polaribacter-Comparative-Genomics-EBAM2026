from pathlib import Path
from Bio import SeqIO
from collections import Counter
import hashlib
import pandas as pd

metadata = pd.read_csv(
    "00_metadata/polaribacter_all_genomes.tsv",
    sep="\t"
)

raw = Path("02_clean_genomes/decompressed")
formatted = Path("02_clean_genomes/formatted")

def signatures(records):
    return Counter(
        hashlib.sha256(
            str(r.seq).upper().encode()
        ).hexdigest()
        for r in records
    )

rows = []

for row in metadata.itertuples(index=False):

    genome = row.genome_id

    original = list(SeqIO.parse(
        raw / f"{genome}.fa", "fasta"
    ))

    records = list(SeqIO.parse(
        formatted / f"{genome}.fa", "fasta"
    ))

    assert records, f"Empty FASTA: {genome}"

    assert signatures(original) == signatures(records), \
        f"Sequence mismatch: {genome}"

    ids = [r.id for r in records]
    assert len(ids) == len(set(ids)), \
        f"Duplicate contig IDs: {genome}"

    lengths = sorted(
        [len(r.seq) for r in records],
        reverse=True
    )

    total = sum(lengths)
    assert total > 0

    cumulative = 0

    for i, length in enumerate(lengths, start=1):
        cumulative += length

        if cumulative * 2 >= total:
            n50 = length
            l50 = i
            break

    bases = Counter()

    for record in records:
        bases.update(str(record.seq).upper())

    acgt = sum(bases[b] for b in "ACGT")
    gc = bases["G"] + bases["C"]
    ambiguous = total - acgt

    rows.append({
        "genome_id": genome,
        "accession": row.accession,
        "clade": row.clade,
        "genome_type": row.genome_type,
        "genome_size_bp": total,
        "genome_size_Mbp": round(total / 1e6, 6),
        "num_contigs": len(lengths),
        "N50_bp": n50,
        "L50": l50,
        "max_contig_bp": max(lengths),
        "min_contig_bp": min(lengths),
        "mean_contig_bp": round(total / len(lengths), 2),
        "GC_percent": round(100 * gc / acgt, 3) if acgt else None,
        "ambiguous_bases": ambiguous,
        "ambiguous_percent": round(100 * ambiguous / total, 4),
        "sequence_integrity": "PASS"
    })

    print(
        f"[OK] {genome} | "
        f"{total:,} bp | "
        f"{len(lengths)} contigs | "
        f"N50 = {n50:,} bp"
    )

df = pd.DataFrame(rows)

assert len(df) == 48

df.to_csv(
    "04_quality_control/genome_statistics.tsv",
    sep="\t",
    index=False
)

print("\nGenomes validated:", len(df), "/ 48")

print("\nSummary by genome type:")
print(df.groupby("genome_type")[
    ["genome_size_Mbp", "num_contigs", "N50_bp", "GC_percent"]
].mean().round(3))

print("\nSummary by clade (MAGs only):")
print(df[df["genome_type"] == "MAG"].groupby("clade")[
    ["genome_size_Mbp", "num_contigs", "N50_bp", "GC_percent"]
].mean().round(3))

print("\nResults saved successfully.")
