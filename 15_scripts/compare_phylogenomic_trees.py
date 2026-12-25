from Bio import Phylo
from pathlib import Path
import pandas as pd

p = Path("05_phylogenomics/trees")
m = Path("05_phylogenomics/metadata")

# 1. Load trees

trees = {
    "32SCG": Phylo.read(
        p / "Polaribacter_48genomes_32SCG.treefile",
        "newick"
    ),
    "16SCG": Phylo.read(
        p / "Polaribacter_48genomes_16SCG.treefile",
        "newick"
    )
}

meta = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

meta["tip"] = "G" + meta["genome_id"].astype(str)

expected = set(meta["tip"])

assert len(expected) == 48

# 2. Validate tree tips

print("=== TREE VALIDATION ===")

for label, tree in trees.items():

    tips = [t.name for t in tree.get_terminals()]

    assert len(tips) == 48
    assert len(set(tips)) == 48
    assert set(tips) == expected

    print(label, ":", len(tips), "validated tips")

# 3. Canonical unrooted bipartitions

def canonical(side, universe):

    a = tuple(sorted(side))
    b = tuple(sorted(universe - side))

    return min(
        (a, b),
        key=lambda x: (len(x), x)
    )


def extract_splits(tree, min_length=None):

    universe = {
        t.name for t in tree.get_terminals()
    }

    splits = {}

    for node in tree.find_clades():

        if node is tree.root:
            continue

        side = {
            t.name for t in node.get_terminals()
        }

        if min(len(side), len(universe-side)) < 2:
            continue

        if min_length is not None:

            length = node.branch_length

            if length is None or length <= min_length:
                continue

        key = canonical(side, universe)

        support = node.name

        if support is None:
            support = node.confidence

        if key not in splits or support is not None:
            splits[key] = support

    return splits


splits32 = extract_splits(trees["32SCG"])
splits16 = extract_splits(trees["16SCG"])

# 4. Compare biological clades

rows = []

groups = [
    "1-a", "1-b", "2-a",
    "2-b", "3-a", "3-b",
    "2-a+2-b"
]

for group in groups:

    members = set(
        meta.loc[
            meta["clade"].isin(group.split("+")),
            "tip"
        ]
    )

    key = canonical(members, expected)

    rows.append({
        "clade": group,
        "genomes": len(members),
        "recovered_32SCG": key in splits32,
        "support_32SCG": splits32.get(key, "NA"),
        "recovered_16SCG": key in splits16,
        "support_16SCG": splits16.get(key, "NA")
    })

df = pd.DataFrame(rows)

df.to_csv(
    m / "phylogenomic_sensitivity_clades.tsv",
    sep="\t",
    index=False
)

print("\n=== CLADE COMPARISON ===")
print(df.to_string(index=False))

# 5. Robinson-Foulds distances

def rf_statistics(a, b, label):

    a = set(a)
    b = set(b)

    shared = len(a & b)
    only32 = len(a - b)
    only16 = len(b - a)

    rf = only32 + only16

    denominator = len(a) + len(b)

    return {
        "comparison": label,
        "splits_32SCG": len(a),
        "splits_16SCG": len(b),
        "shared_splits": shared,
        "unique_32SCG": only32,
        "unique_16SCG": only16,
        "RF_distance": rf,
        "RF_normalized": (
            round(rf / denominator, 6)
            if denominator else None
        )
    }

rf_rows = [
    rf_statistics(
        splits32,
        splits16,
        "All_internal_splits"
    ),
    rf_statistics(
        extract_splits(trees["32SCG"], 1e-6),
        extract_splits(trees["16SCG"], 1e-6),
        "Branches_longer_than_1e-6"
    )
]

rf = pd.DataFrame(rf_rows)

rf.to_csv(
    m / "phylogenomic_RF_comparison.tsv",
    sep="\t",
    index=False
)

print("\n=== ROBINSON-FOULDS DISTANCE ===")
print(rf.to_string(index=False))

# 6. Final summary

print("\n=== SENSITIVITY SUMMARY ===")

print(
    "Recovered original clades:",
    int(df.iloc[:6]["recovered_16SCG"].sum()),
    "/ 6"
)

print(
    "Combined 2-a + 2-b recovered:",
    df.iloc[-1]["recovered_16SCG"]
)

print("\nTree comparison completed.")
