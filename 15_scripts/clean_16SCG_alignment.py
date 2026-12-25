import re
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd

# 1. Input files

p = Path("05_phylogenomics/concatenated")
m = Path("05_phylogenomics/metadata")

records = list(SeqIO.parse(
    p / "Bacteria71_16SCG.faa",
    "fasta"
))

assert len(records) == 48
assert len({r.id for r in records}) == 48
assert all(len(r.seq) == 2761 for r in records)

expected = pd.read_csv(
    "00_metadata/external-genomes.tsv",
    sep="\t"
)

assert set(expected["name"]) == {
    r.id for r in records
}

# 2. Read partitions

partitions = re.findall(
    r"charset\s+(\S+)\s*=\s*(\d+)-(\d+)\s*;",
    (p / "Bacteria71_16SCG_partitions.nex").read_text(),
    flags=re.IGNORECASE
)

partitions = [
    (name, int(start), int(end))
    for name, start, end in partitions
]

assert len(partitions) == 16

selected = (
    m / "Bacteria71_selected_90.txt"
).read_text().split()

assert {x[0] for x in partitions} == set(selected)

# 3. Identify biological positions

keep = []

for name, start, end in partitions:

    assert 1 <= start <= end <= 2761

    keep.extend(range(start - 1, end))

assert len(keep) == len(set(keep))
assert keep == sorted(keep)
assert len(keep) == 2716

removed = sorted(
    set(range(2761)) - set(keep)
)

assert len(removed) == 45

for r in records:

    seq = str(r.seq).upper()

    assert all(seq[i] == "X" for i in removed)

# 4. Clean alignment

for r in records:

    seq = str(r.seq)

    r.seq = Seq(
        "".join(seq[i] for i in keep)
    )

    r.description = ""

    assert len(r.seq) == 2716

SeqIO.write(
    records,
    p / "Bacteria71_16SCG_clean.faa",
    "fasta"
)

# 5. Recalculate partition coordinates

position = 1
rows = []

for name, start, end in partitions:

    size = end - start + 1

    rows.append({
        "marker": name,
        "original_start": start,
        "original_end": end,
        "length": size,
        "clean_start": position,
        "clean_end": position + size - 1
    })

    position += size

assert position - 1 == 2716

df = pd.DataFrame(rows)

df.to_csv(
    m / "Bacteria71_16SCG_partition_coordinates.tsv",
    sep="\t",
    index=False
)

with (
    p / "Bacteria71_16SCG_clean_partitions.nex"
).open("w") as out:

    out.write("#nexus\nbegin sets;\n")

    for r in df.itertuples(index=False):

        out.write(
            f"    charset {r.marker} = "
            f"{r.clean_start}-{r.clean_end};\n"
        )

    out.write("end;\n")

# 6. Alignment quality control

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
    m / "Bacteria71_16SCG_clean_alignment_QC.tsv",
    sep="\t",
    index=False
)

# 7. Final report

print("=== CLEAN ALIGNMENT ===")
print("Genomes:", len(records))
print("Markers:", len(partitions))
print("Original length:", 2761)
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

print("\nAlignment cleaning completed.")
