from pathlib import Path
from collections import Counter
from Bio import SeqIO

root = Path("07_pangenome/global/Polaribacter_48")

targets = {
    "hash6c94e1d4_1742",
    "hash6c94e1d4_1746"
}

print("========== FASTA AUDIT ==========")

for filename in [
    "combined-aas.fa",
    "combined-aas.fa.unique"
]:
    counts = Counter()

    for record in SeqIO.parse(root / filename, "fasta"):
        if record.id in targets:
            counts[record.id] += 1

    print("\nFile:", filename)

    for target in sorted(targets):
        print(target, ":", counts[target])

print("\n========== DEDUPLICATION AUDIT ==========")

representatives = {}

with open(root / "combined-aas.fa.unique.names") as f:
    for line in f:
        fields = line.strip().split()

        if len(fields) != 2:
            continue

        representative, members = fields

        for target in targets.intersection(members.split(",")):
            representatives[target] = representative

            print("Target:", target)
            print("Representative:", representative)
            print("Members:", members)

print("\n========== DIAMOND AUDIT ==========")

for filename in [
    "diamond-search-results.txt.unique",
    "diamond-search-results.txt"
]:
    counts = Counter()
    self_hits = Counter()
    examples = {}

    lookup = {
        target: representatives.get(target, target)
        if filename.endswith(".unique") else target
        for target in targets
    }

    with open(root / filename) as f:
        for line in f:
            fields = line.split()

            if len(fields) < 2:
                continue

            query, subject = fields[:2]

            for target, identifier in lookup.items():
                if identifier in (query, subject):
                    counts[target] += 1

                    if query == subject == identifier:
                        self_hits[target] += 1

                    examples.setdefault(target, line.strip())

    print("\nFile:", filename)

    for target in sorted(targets):
        print("Target:", target)
        print("Search ID:", lookup[target])
        print("Total hits:", counts[target])
        print("Self hits:", self_hits[target])
        print("Example:", examples.get(target, "NONE"))

print("\n========== MINBIT / MCL INPUT ==========")

edges = Counter()

with open(root / "mcl-input.txt") as f:
    for line in f:
        fields = line.split()

        if len(fields) < 2:
            continue

        for target in targets.intersection(fields[:2]):
            edges[target] += 1

for target in sorted(targets):
    print(target, "| Edges:", edges[target])

print("\n========== MCL CLUSTERS ==========")

memberships = Counter()

with open(root / "mcl-clusters.txt") as f:
    for index, line in enumerate(f, start=1):
        members = line.split()

        for target in targets.intersection(members):
            memberships[target] += 1

            print("Target:", target)
            print("Cluster line:", index)
            print("Cluster size:", len(members))

for target in sorted(targets):
    print(target, "| Memberships:", memberships[target])

print("\n========== FINAL SUMMARY ==========")

for target in sorted(targets):
    print(
        target,
        "| Representative:", representatives.get(target, "NONE"),
        "| MCL edges:", edges[target],
        "| MCL memberships:", memberships[target]
    )

print("\nTRACE AUDIT COMPLETED")
