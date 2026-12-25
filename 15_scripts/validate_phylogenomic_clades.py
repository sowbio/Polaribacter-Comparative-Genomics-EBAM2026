from Bio import Phylo
import pandas as pd

tree = Phylo.read(
    "05_phylogenomics/trees/"
    "Polaribacter_48genomes_32SCG.treefile",
    "newick"
)

meta = pd.read_csv(
    "04_quality_control/genome_QC_taxonomy_master.tsv",
    sep="\t"
)

meta["tip"] = "G" + meta["genome_id"].astype(str)

all_tips = {t.name for t in tree.get_terminals()}

assert len(all_tips) == 48
assert all_tips == set(meta["tip"])

splits = []

for node in tree.find_clades():

    if node is tree.root:
        continue

    if node.is_terminal():
        continue

    side = {t.name for t in node.get_terminals()}

    support = node.name or ""

    splits.append((side, support))
    splits.append((all_tips - side, support))

rows = []

for group in ["1-a", "1-b", "2-a",
              "2-b", "3-a", "3-b", "2-a+2-b"]:

    groups = group.split("+")

    expected = set(
        meta.loc[meta["clade"].isin(groups), "tip"]
    )

    exact = [
        (side, support)
        for side, support in splits
        if side == expected
    ]

    best, support = min(
        splits,
        key=lambda x: (
            len(expected ^ x[0]),
            len(x[0] - expected)
        )
    )

    if exact:
        best, support = exact[0]

    rows.append({
        "clade": group,
        "expected_genomes": len(expected),
        "exclusive_split": bool(exact),
        "best_split_size": len(best),
        "SH_aLRT_UFBoot": support,
        "missing_genomes": ",".join(
            sorted(expected - best)
        ),
        "additional_genomes": ",".join(
            sorted(best - expected)
        )
    })

df = pd.DataFrame(rows)

df.to_csv(
    "05_phylogenomics/metadata/"
    "phylogenomic_clade_validation.tsv",
    sep="\t",
    index=False
)

print("=== CLADE VALIDATION ===")
print(df.to_string(index=False))

print("\n=== TAXONOMICALLY UNRESOLVED GENOMES ===")

cols = [
    "genome_id", "clade",
    "completeness", "redundancy", "t_genus"
]

print(
    meta.loc[
        meta["t_genus"].isna(), cols
    ].to_string(index=False)
)

print("\nValidation completed.")
