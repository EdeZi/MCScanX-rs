"""Synthetic proteins for a software smoke test only. No biological inference."""
from itertools import combinations
from pathlib import Path
import random
import sys

root = Path(sys.argv[1])
(root / "panel").mkdir()
(root / "per_genome").mkdir()
species = ["spA", "spB", "spC"]
with (root / "panel/pairs.tsv").open("w") as out:
    print("task\tleft\tright\trows", file=out)
    for i, (a,b) in enumerate(combinations(species, 2)):
        print(i, a, b, 0, sep="\t", file=out)

rng = random.Random(1024)
aa = "ACDEFGHIKLMNPQRSTVWY"


def vary(seq, rate):
    return "".join(rng.choice(aa) if rng.random() < rate else c for c in seq)


# Two pairs of collinear chromosomes. Vary lengths and divergence between families.
families = {i: "".join(rng.choices(aa, k=rng.randrange(120, 451))) for i in range(200)}
ancestral = {i: vary(families[i % 200], 0.17) for i in range(400)}
for code in species:
    path = root / "per_genome" / code
    with path.with_suffix(".protein.fa").open("w") as fa, path.with_suffix(".gff").open("w") as gff:
        for i, seq in ancestral.items():
            name = f"{code}__g{i}"
            start = 1 + (i % 100) * 3000
            peptide = vary(seq, 0.07)
            print(f">{name}", peptide, sep="\n", file=fa)
            print(f"chr{i//100+1}", name, start, start+3*len(seq)-1, sep="\t", file=gff)
            # Include species-specific tandem copies so OrthoFinder produces
            # one-to-many as well as one-to-one orthologues in each comparison.
            if i % 23 == species.index(code):
                print(f">{name}_dup", vary(peptide, 0.01), sep="\n", file=fa)
                print(f"chr{i//100+1}", name+"_dup", start+1400, start+1400+3*len(seq)-1, sep="\t", file=gff)
