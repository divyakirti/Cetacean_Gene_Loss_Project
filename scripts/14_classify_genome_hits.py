import csv
from pathlib import Path


# ================================================================
# PATHS
# ================================================================

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

INPUT = (
    PROJECT
    / "results"
    / "blast_summary"
    / "blast_hsp_summary.tsv"
)

OUTPUT = (
    PROJECT
    / "results"
    / "blast_summary"
    / "genome_hit_classification.tsv"
)


# ================================================================
# READ INPUT
# ================================================================

rows = []

with open(
    INPUT,
    "r",
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:
        rows.append(row)


# ================================================================
# CLASSIFY
# ================================================================

for row in rows:

    status = row["Status"]

    try:
        coverage = float(
            row["Query_Coverage"]
        )
    except ValueError:
        coverage = 0.0

    try:
        identity = float(
            row["Best_Identity"]
        )
    except ValueError:
        identity = 0.0

    try:
        bitscore = float(
            row["Best_Bitscore"]
        )
    except ValueError:
        bitscore = 0.0

    # ------------------------------------------------------------
    # Preliminary genome-level classification
    # ------------------------------------------------------------

    if status == "NO_HIT":

        classification = "NO_GENOME_HIT"

    elif status == "HIGH_COVERAGE":

        classification = "STRONG_GENOME_HIT"

    elif status == "PARTIAL":

        classification = "PARTIAL_GENOME_HIT"

    elif status == "LOW_COVERAGE":

        classification = "WEAK_GENOME_HIT"

    else:

        classification = "UNCLASSIFIED"

    row["Genome_Classification"] = classification

    row["Coverage_Pct"] = round(
        coverage * 100,
        2
    )

    row["Identity_Pct"] = identity

    row["Bitscore"] = bitscore


# ================================================================
# WRITE OUTPUT
# ================================================================

fieldnames = [
    "Species",
    "Gene",
    "Status",
    "Genome_Classification",
    "Scaffold",
    "Subject_Start",
    "Subject_End",
    "Genomic_Span",
    "Query_Covered",
    "Query_Length",
    "Query_Coverage",
    "Coverage_Pct",
    "Best_Identity",
    "Identity_Pct",
    "Best_Bitscore",
    "Bitscore",
    "Best_Evalue",
    "HSP_Count",
    "Candidate_Loci",
    "Total_Bitscore"
]


with open(
    OUTPUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fieldnames,
        delimiter="\t",
        extrasaction="ignore"
    )

    writer.writeheader()

    writer.writerows(rows)


# ================================================================
# REPORT
# ================================================================

print("=" * 70)
print("GENOME HIT CLASSIFICATION")
print("=" * 70)

print(
    "Input rows :",
    len(rows)
)

print()
print("Output:")
print(OUTPUT)
