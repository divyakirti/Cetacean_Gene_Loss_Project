from pathlib import Path
import csv


PROJECT = Path("/media/disk2/Divya_Kirti_Project")

INPUT = (
    PROJECT
    / "results"
    / "blast_summary"
    / "candidate_region_blastx_summary.tsv"
)

OUTPUT = (
    PROJECT
    / "results"
    / "blast_summary"
    / "candidate_region_classification.tsv"
)


def classify(row):

    hit_count = int(row["hit_count"])

    best_subject = row["best_subject"]
    best_identity = row["best_identity"]
    best_alignment_length = row["best_alignment_length"]
    best_evalue = row["best_evalue"]
    best_bitscore = row["best_bitscore"]

    if hit_count == 0:
        return {
            "classification": "NO_BLASTX_HIT",
            "reason": "No protein similarity detected at evalue <= 1e-5"
        }

    try:
        identity = float(best_identity)
    except ValueError:
        identity = 0.0

    try:
        alignment_length = int(best_alignment_length)
    except ValueError:
        alignment_length = 0

    try:
        evalue = float(best_evalue)
    except ValueError:
        evalue = None

    try:
        bitscore = float(best_bitscore)
    except ValueError:
        bitscore = 0.0

    # Strong BLASTX evidence

    if (
        identity >= 50.0
        and alignment_length >= 50
        and evalue is not None
        and evalue <= 1e-10
    ):
        classification = "STRONG_PROTEIN_SIMILARITY"
        reason = (
            "Strong BLASTX protein similarity: "
            "identity >= 50%, alignment >= 50 aa, "
            "evalue <= 1e-10"
        )

    # Moderate BLASTX evidence

    elif (
        identity >= 30.0
        and alignment_length >= 30
        and evalue is not None
        and evalue <= 1e-5
    ):
        classification = "MODERATE_PROTEIN_SIMILARITY"
        reason = (
            "Moderate BLASTX protein similarity: "
            "identity >= 30%, alignment >= 30 aa, "
            "evalue <= 1e-5"
        )

    # Weak similarity

    else:
        classification = "WEAK_PROTEIN_SIMILARITY"
        reason = (
            "BLASTX hit detected but similarity does not "
            "meet strong/moderate thresholds"
        )

    return {
        "classification": classification,
        "reason": reason
    }


print("=" * 80)
print("CLASSIFYING CANDIDATE GENOMIC REGIONS")
print("=" * 80)

rows = []

with open(INPUT, "r") as handle:

    reader = csv.DictReader(handle, delimiter="\t")

    for row in reader:

        result = classify(row)

        row["classification"] = result["classification"]
        row["classification_reason"] = result["reason"]

        rows.append(row)


fieldnames = list(rows[0].keys())

with open(OUTPUT, "w", newline="") as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=fieldnames,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)


print()
print("Input rows :", len(rows))
print("Output     :", OUTPUT)
print()
print("Classification counts:")
print()

counts = {}

for row in rows:

    classification = row["classification"]

    counts[classification] = (
        counts.get(classification, 0) + 1
    )


for classification, count in sorted(
    counts.items(),
    key=lambda x: x[1],
    reverse=True
):

    print(
        "{:<35} {}".format(
            classification,
            count
        )
    )

print()
print("=" * 80)
print("CLASSIFICATION COMPLETE")
print("=" * 80)
