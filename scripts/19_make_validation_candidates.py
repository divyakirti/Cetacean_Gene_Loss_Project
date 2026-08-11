from pathlib import Path
import csv

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

INPUT = (
    PROJECT
    / "results"
    / "blast_summary"
    / "candidate_region_classification.tsv"
)

OUT_DIR = (
    PROJECT
    / "results"
    / "blast_summary"
)

OUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT = OUT_DIR / "validation_candidates.tsv"


print("=" * 80)
print("CREATING BLASTX VALIDATION CANDIDATES")
print("=" * 80)

rows = []

with open(INPUT, "r") as handle:

    reader = csv.DictReader(handle, delimiter="\t")

    for row in reader:
        rows.append(row)


# Keep all regions for transparent downstream analysis.

fieldnames = [
    "species",
    "gene",
    "candidate_region",
    "chromosome_accession",
    "start",
    "end",
    "region_length",
    "hit_count",
    "best_subject",
    "best_identity",
    "best_alignment_length",
    "best_evalue",
    "best_bitscore",
    "classification",
    "classification_reason"
]


with open(OUTPUT, "w", newline="") as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=fieldnames,
        delimiter="\t"
    )

    writer.writeheader()

    for row in rows:
        writer.writerow(row)


print()
print("Input rows :", len(rows))
print("Output     :", OUTPUT)

print()
print("Classification counts:")

counts = {}

for row in rows:

    classification = row["classification"]

    counts[classification] = (
        counts.get(classification, 0) + 1
    )


for classification in sorted(counts):

    print(
        "{:<35} {:>6}".format(
            classification,
            counts[classification]
        )
    )


print()
print("=" * 80)
print("VALIDATION CANDIDATE FILE COMPLETE")
print("=" * 80)
