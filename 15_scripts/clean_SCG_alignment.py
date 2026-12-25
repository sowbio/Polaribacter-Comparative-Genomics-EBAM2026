import re
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd

# ==================================================
# 1. INPUT AND OUTPUT
# ==================================================

p = Path("05_phylogenomics/concatenated")
m = Path("05_phylogenomics/metadata")

fasta = p / "Bacteria71_32SCG.faa"
nexus = p / "Bacteria71_32SCG_partitions.nex"

records = list(SeqIO.parse(fasta, "fasta"))

assert len(records) == 48
assert len({r.id for r in records}) == 48
assert all(len(r.seq) == 4900 for r in records)

# ==================================================
# 2. READ ORIGINAL PARTITIONS
# ==================================================

partitions = re.findall(
    r"charset\s+(\S+)\s*=\s*(\d+)-(\d+)\s*;",
    nexus.read_text(),
    flags=re.IGNORECASE
)

assert len(partitions) == 32

partitions = [
    (name, int(start), int(end))
    for name, start, end in partitions
]

# ==================================================
# 3. VERIFY BIOLOGICAL POSITIONS
# ==================================================

keep = []

for name, start, end in partitions:

    assert 1 <= start <= end <= 4900

    keep.extend(range(start - 1, end))

assert len(keep) == len(set(keep))
assert keep == sorted(keep)
assert len(keep) == 4807

removed = sorted(
    set(range(4900)) - set(keep)
)

assert len(removed) == 93

for r in records:

    seq = str(r.seq).upper()

    assert all(
        seq[i] == "X"
        for i in removed
    )

# ==================================================
# 4. CLEAN ALIGNMENT
# ==================================================

for r in records:

    seq = str(r.seq)

    r.seq = Seq(
        "".join(seq[i] for i in keep)
    )

    assert len(r.seq) == 4807
    assert "X" not in str(r.seq).upper()

    r.description = ""

output_fasta = (
    p / "Bacteria71_32SCG_clean.faa"
)

SeqIO.write(
    records,
    output_fasta,
    "fasta"
)

# ==================================================
# 5. RECALCULATE PARTITIONS
# ==================================================

new_partitions = []
position = 1

for name, start, end in partitions:

    size = end - start + 1

    new_start = position
    new_end = position + size - 1

    new_partitions.append({
        "marker": name,
        "original_start": start,
        "original_end": end,
        "length": size,
        "clean_start": new_start,
        "clean_end": new_end
    })

    position = new_end + 1

assert position - 1 == 4807

df = pd.DataFrame(new_partitions)

df.to_csv(
    m / "Bacteria71_32SCG_partition_coordinates.tsv",
    sep="\t",
    index=False
)

output_nexus = (
    p / "Bacteria71_32SCG_clean_partitions.nex"
)

with output_nexus.open("w") as out:

    out.write("#nexus\nbegin sets;\n")

    for r in df.itertuples(index=False):

        out.write(
            f"    charset {r.marker} = "
            f"{r.clean_start}-{r.clean_end};\n"
        )

    out.write("end;\n")

# ==================================================
# 6. CLEAN ALIGNMENT QC
# ==================================================

qc = []

for r in records:

    seq = str(r.seq).upper()

    gaps = seq.count("-")
    unknown = seq.count("X") + seq.count("?")

    qc.append({
        "genome": r.id,
        "alignment_length": len(seq),
        "gap_sites": gaps,
        "unknown_sites": unknown,
        "missing_percent": round(
            100 * (gaps + unknown) / len(seq),
            2
        )
    })

qc = pd.DataFrame(qc)

qc.to_csv(
    m / "Bacteria71_32SCG_clean_alignment_QC.tsv",
    sep="\t",
    index=False
)

# ==================================================
# 7. FINAL REPORT
# ==================================================

print("=== CLEAN ALIGNMENT ===")
print("Genomes:", len(records))
print("Markers:", len(df))
print("Original length:", 4900)
print("Removed positions:", len(removed))
print("Clean length:", len(records[0].seq))

print("\n=== PARTITIONS ===")
print(df.to_string(index=False))

print("\n=== MISSING DATA ===")
print(
    qc.sort_values(
        "missing_percent",
        ascending=False
    ).to_string(index=False)
)

print("\n=== GLOBAL STATISTICS ===")
print(qc["missing_percent"].describe())

print("\n=== OUTPUT FILES ===")
print(output_fasta)
print(output_nexus)

print("\nAlignment cleaning completed.")
