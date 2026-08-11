from pathlib import Path
import csv

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

CANDIDATES = PROJECT / "results" / "blast_summary" / "validation_candidates.tsv"
REGION_DIR = PROJECT / "validation" / "genomic_regions"
OUT_DIR = PROJECT / "results" / "blast_summary"

OUTPUT = OUT_DIR / "sequence_validation_candidates.tsv"

OUT_DIR.mkdir(parents=True, exist_ok=True)


def read_fasta(path):

    header = ""
    sequence_parts = []

    with open(path, "r") as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if not header:
                    header = line[1:].strip()

            else:

                sequence_parts.append(line)

    return header, "".join(sequence_parts)


def find_region_file(species, gene):

    filename = "{}_{}.fa".format(species, gene)

    path = REGION_DIR / filename

    if path.exists():
        return path

    return None


def calculate_gc(sequence):

    if not sequence:
        return ""

    sequence = sequence.upper()

    gc = sequence.count("G") + sequence.count("C")

    return round(
        (gc / float(len(sequence))) * 100.0,
        3
    )


def calculate_n(sequence):

    if not sequence:
        return 0, 0.0

    sequence = sequence.upper()

    n_count = sequence.count("N")

    n_percent = round(
        (n_count / float(len(sequence))) * 100.0,
        3
    )

    return n_count, n_percent


def analyze_candidate(row):

    species = row["species"]
    gene = row["gene"]

    region_file = find_region_file(
        species,
        gene
    )

    if region_file is None:

        return {
            "species": species,
            "gene": gene,
            "candidate_region": row["candidate_region"],
            "classification": row["classification"],
            "region_file": "",
            "region_found": "NO",
            "sequence_length": "",
            "gc_percent": "",
            "n_count": "",
            "n_percent": "",
            "sequence_screen": "REGION_FILE_MISSING"
        }

    header, sequence = read_fasta(region_file)

    sequence_length = len(sequence)

    gc_percent = calculate_gc(sequence)

    n_count, n_percent = calculate_n(sequence)

    if n_percent >= 20.0:

        screen = "HIGH_N_CONTENT"

    elif row["classification"] == "NO_BLASTX_HIT":

        screen = "NO_BLASTX_HIT"

    elif row["classification"] == "WEAK_PROTEIN_SIMILARITY":

        screen = "WEAK_BLASTX"

    elif row["classification"] == "MODERATE_PROTEIN_SIMILARITY":

        screen = "MODERATE_BLASTX"

    else:

        screen = "STRONG_BLASTX"

    return {
        "species": species,
        "gene": gene,
        "candidate_region": row["candidate_region"],
        "classification": row["classification"],
        "region_file": str(
            region_file.relative_to(PROJECT)
        ),
        "region_found": "YES",
        "sequence_length": sequence_length,
        "gc_percent": gc_percent,
        "n_count": n_count,
        "n_percent": n_percent,
        "sequence_screen": screen
    }


print("=" * 80)
print("VALIDATING CANDIDATE GENOMIC SEQUENCES")
print("=" * 80)

rows = []

with open(CANDIDATES, "r") as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t"
    )

    for row in reader:
        rows.append(row)


print("Candidate rows:", len(rows))
print()

results = []

missing = 0

for i, row in enumerate(rows, 1):

    if (
        i == 1
        or i % 100 == 0
        or i == len(rows)
    ):

        print(
            "[{}/{}] {}__{}".format(
                i,
                len(rows),
                row["species"],
                row["gene"]
            ),
            flush=True
        )

    result = analyze_candidate(row)

    if result["region_found"] == "NO":
        missing += 1

    results.append(result)


fieldnames = [
    "species",
    "gene",
    "candidate_region",
    "classification",
    "region_file",
    "region_found",
    "sequence_length",
    "gc_percent",
    "n_count",
    "n_percent",
    "sequence_screen"
]


with open(
    OUTPUT,
    "w",
    newline=""
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=fieldnames,
        delimiter="\t"
    )

    writer.writeheader()

    for result in results:
        writer.writerow(result)


print()
print("=" * 80)
print("SEQUENCE VALIDATION SCREEN COMPLETE")
print("=" * 80)

print("Input candidates :", len(rows))
print("Results written  :", len(results))
print("Missing regions  :", missing)
print()
print("Output:")
print(OUTPUT)
