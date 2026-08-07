import csv
import glob
import os

PROJECT = "/media/disk2/Divya_Kirti_Project"

CLASSIFICATION = os.path.join(
    PROJECT,
    "results",
    "blast_summary",
    "genome_hit_classification.tsv"
)

BLAST_DIR = os.path.join(
    PROJECT,
    "results",
    "genome_blast",
    "outfmt7"
)

OUTPUT = os.path.join(
    PROJECT,
    "results",
    "blast_summary",
    "candidate_blastx_summary.tsv"
)


# ------------------------------------------------------------
# Load original genome classification
# ------------------------------------------------------------

classification = {}

with open(CLASSIFICATION, "r") as f:

    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:

        key = (
            row["Species"],
            row["Gene"]
        )

        classification[key] = row


# ------------------------------------------------------------
# Parse BLASTX
# ------------------------------------------------------------

records = []

files = glob.glob(
    os.path.join(
        BLAST_DIR,
        "*.blastx.txt"
    )
)

for path in files:

    filename = os.path.basename(path)

    name = filename.replace(
        ".blastx.txt",
        ""
    )

    if "__" not in name:
        continue

    species, gene = name.rsplit(
        "__",
        1
    )

    key = (
        species,
        gene
    )

    original = classification.get(
        key,
        {}
    )

    best = None

    with open(path, "r") as f:

        for line in f:

            line = line.rstrip()

            if not line:
                continue

            if line.startswith("#"):
                continue

            fields = line.split("\t")

            if len(fields) < 12:
                continue

            try:

                identity = float(fields[2])
                length = int(fields[3])
                evalue = float(fields[10])
                bitscore = float(fields[11])

            except ValueError:
                continue

            hit = {
                "query": fields[0],
                "subject": fields[1],
                "identity": identity,
                "length": length,
                "mismatch": fields[4],
                "gapopen": fields[5],
                "qstart": fields[6],
                "qend": fields[7],
                "sstart": fields[8],
                "send": fields[9],
                "evalue": evalue,
                "bitscore": bitscore
            }

            if best is None:
                best = hit

            elif (
                hit["bitscore"]
                > best["bitscore"]
            ):
                best = hit


    # --------------------------------------------------------
    # Create summary row
    # --------------------------------------------------------

    if best is None:

        records.append({

            "Species": species,
            "Gene": gene,

            "Genome_Classification":
                original.get(
                    "Genome_Classification",
                    ""
                ),

            "BLASTX_Status":
                "NO_BLASTX_HIT",

            "Best_Subject": "",
            "Identity_percent": "",
            "Alignment_length": "",
            "Evalue": "",
            "Bitscore": "",
            "Query_Start": "",
            "Query_End": "",
            "Subject_Start": "",
            "Subject_End": ""
        })

    else:

        records.append({

            "Species": species,
            "Gene": gene,

            "Genome_Classification":
                original.get(
                    "Genome_Classification",
                    ""
                ),

            "BLASTX_Status":
                "BLASTX_HIT",

            "Best_Subject":
                best["subject"],

            "Identity_percent":
                best["identity"],

            "Alignment_length":
                best["length"],

            "Evalue":
                best["evalue"],

            "Bitscore":
                best["bitscore"],

            "Query_Start":
                best["qstart"],

            "Query_End":
                best["qend"],

            "Subject_Start":
                best["sstart"],

            "Subject_End":
                best["send"]
        })


# ------------------------------------------------------------
# Sort
# ------------------------------------------------------------

records.sort(
    key=lambda x: (
        x["Species"],
        x["Gene"]
    )
)


# ------------------------------------------------------------
# Write output
# ------------------------------------------------------------

fields = [
    "Species",
    "Gene",
    "Genome_Classification",
    "BLASTX_Status",
    "Best_Subject",
    "Identity_percent",
    "Alignment_length",
    "Evalue",
    "Bitscore",
    "Query_Start",
    "Query_End",
    "Subject_Start",
    "Subject_End"
]

with open(
    OUTPUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(records)


# ------------------------------------------------------------
# Report
# ------------------------------------------------------------

hits = sum(
    1
    for r in records
    if r["BLASTX_Status"] == "BLASTX_HIT"
)

no_hits = sum(
    1
    for r in records
    if r["BLASTX_Status"] == "NO_BLASTX_HIT"
)

print("=" * 70)
print("BLASTX SUMMARY")
print("=" * 70)

print("Candidate regions :", len(records))
print("BLASTX hits       :", hits)
print("No BLASTX hits    :", no_hits)

print()
print("Output:")
print(OUTPUT)
