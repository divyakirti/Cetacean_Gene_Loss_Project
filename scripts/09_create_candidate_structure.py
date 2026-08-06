
from pathlib import Path
import csv

PROJECT = Path.cwd()

GENES_FILE = PROJECT / "metadata" / "genes.tsv"
SPECIES_FILE = PROJECT / "metadata" / "species_mapping.tsv"

OUTPUT = PROJECT / "candidate_genes"
OUTPUT.mkdir(exist_ok=True)

# Read genes
genes = []

with open(GENES_FILE) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        genes.append(row["Gene"].strip())

# Read species
species = []

with open(SPECIES_FILE) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        species.append(row["Species"].strip())

# Create folders
for gene in genes:

    gene_dir = OUTPUT / gene

    (gene_dir / "reference").mkdir(parents=True, exist_ok=True)
    (gene_dir / "blast" / "outfmt1").mkdir(parents=True, exist_ok=True)
    (gene_dir / "blast" / "outfmt7").mkdir(parents=True, exist_ok=True)
    (gene_dir / "alignments").mkdir(parents=True, exist_ok=True)
    (gene_dir / "species").mkdir(parents=True, exist_ok=True)
    (gene_dir / "figures").mkdir(parents=True, exist_ok=True)

    summary = gene_dir / "summary.md"
    readme = gene_dir / "README.md"

    if not summary.exists():
        summary.write_text(
f"""# {gene}

## Status

- [ ] Reference downloaded
- [ ] Genome BLAST completed
- [ ] Alignment completed
- [ ] Gene-loss evidence reviewed
- [ ] TimeTree mapped

## Notes

"""
)

    if not readme.exists():
        readme.write_text(
f"# {gene}\n\nCandidate gene analysis.\n"
)

    for i, sp in enumerate(species, start=1):

        folder = f"{i:02d}_{sp.replace(' ', '_')}"

        (gene_dir / "species" / folder).mkdir(
            parents=True,
            exist_ok=True
        )

print(f"Created {len(genes)} candidate genes.")
print(f"{len(species)} species folders created for each gene.")
