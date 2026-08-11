from pathlib import Path
import csv
import re

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

BLAST_DIR = PROJECT / "results" / "genome_blast" / "outfmt7"
OUT_DIR = PROJECT / "results" / "blast_summary"

OUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT = OUT_DIR / "candidate_region_blastx_summary.tsv"


def parse_filename(path):
    """
    Convert:

        Species__GENE.blastx.txt

    into:

        Species
        GENE
    """

    name = path.name

    if not name.endswith(".blastx.txt"):
        return None, None

    name = name[:-len(".blastx.txt")]

    if "__" not in name:
        return None, None

    species, gene = name.rsplit("__", 1)

    return species, gene


def parse_query_region(query):
    """
    Parse a BLAST query such as:

        NC_090301.1:18603439-18628351

    Returns:

        accession
        start
        end
        region_length
    """

    match = re.match(
        r"^(.+):(\d+)-(\d+)$",
        query
    )

    if not match:
        return "", "", "", ""

    accession = match.group(1)
    start = int(match.group(2))
    end = int(match.group(3))

    region_length = abs(end - start) + 1

    return accession, start, end, region_length


def analyze_blast_file(path):

    species, gene = parse_filename(path)

    if species is None:
        return None

    query = ""
    hit_count = 0

    best_subject = ""
    best_identity = ""
    best_alignment_length = ""
    best_evalue = ""
    best_bitscore = ""

    best_bitscore_value = None

    with open(path, "r") as handle:

        for line in handle:

            line = line.rstrip("\n")

            # Query line
            if line.startswith("# Query:"):
                query = line.split("# Query:", 1)[1].strip()
                continue

            # Ignore comments
            if line.startswith("#"):
                continue

            if not line.strip():
                continue

            fields = line.split("\t")

            if len(fields) < 12:
                continue

            hit_count += 1

            subject = fields[1]
            identity = fields[2]
            alignment_length = fields[3]
            evalue = fields[10]
            bitscore = fields[11]

            try:
                bitscore_value = float(bitscore)
            except ValueError:
                bitscore_value = None

            # Select the strongest hit by bit score
            if (
                bitscore_value is not None
                and (
                    best_bitscore_value is None
                    or bitscore_value > best_bitscore_value
                )
            ):
                best_bitscore_value = bitscore_value

                best_subject = subject
                best_identity = identity
                best_alignment_length = alignment_length
                best_evalue = evalue
                best_bitscore = bitscore

    accession, start, end, region_length = parse_query_region(query)

    return {
        "species": species,
        "gene": gene,
        "candidate_region": query,
        "chromosome_accession": accession,
        "start": start,
        "end": end,
        "region_length": region_length,
        "hit_count": hit_count,
        "best_subject": best_subject,
        "best_identity": best_identity,
        "best_alignment_length": best_alignment_length,
        "best_evalue": best_evalue,
        "best_bitscore": best_bitscore
    }


print("=" * 80)
print("ANALYZING BLASTX CANDIDATE REGIONS")
print("=" * 80)

blast_files = sorted(
    BLAST_DIR.glob("*.blastx.txt")
)

print("BLASTX files found:", len(blast_files))
print()

results = []

failed = 0

for i, blast_file in enumerate(blast_files, 1):

    if i == 1 or i % 100 == 0 or i == len(blast_files):
        print(
            "[{}/{}] {}".format(
                i,
                len(blast_files),
                blast_file.name
            )
        )

    try:
        result = analyze_blast_file(blast_file)

        if result is not None:
            results.append(result)

    except Exception as exc:
        print(
            "  ERROR:",
            blast_file.name,
            str(exc)
        )
        failed += 1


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
    "best_bitscore"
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
print("BLASTX ANALYSIS COMPLETE")
print("=" * 80)

print("Input BLASTX files :", len(blast_files))
print("Results written    :", len(results))
print("Failed             :", failed)
print()
print("Output:")
print(OUTPUT)
