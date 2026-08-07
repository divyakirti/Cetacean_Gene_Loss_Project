import csv
import subprocess
from pathlib import Path

# ================================================================
# PATHS
# ================================================================

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

INPUT = (
    PROJECT
    / "results"
    / "blast_summary"
    / "genome_hit_classification.tsv"
)

GENOME_ROOT = (
    PROJECT
    / "genomes"
    / "extracted"
)

OUTPUT_DIR = (
    PROJECT
    / "results"
    / "candidate_regions"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)

# Flanking sequence around the BLAST-supported genomic locus
FLANK = 10000

# ================================================================
# FIND GENOME FASTA
# ================================================================

def find_genome(species):

    species_dir = GENOME_ROOT / species

    if not species_dir.exists():
        return None

    genomes = list(
        species_dir.rglob("*.fna")
    )

    if not genomes:
        genomes = list(
            species_dir.rglob("*.fa")
        )

    if not genomes:
        genomes = list(
            species_dir.rglob("*.fasta")
        )

    if not genomes:
        return None

    return genomes[0]


# ================================================================
# CHECK / CREATE FASTA INDEX
# ================================================================

def ensure_index(genome):

    fai = Path(str(genome) + ".fai")

    if not fai.exists():

        print("Creating FASTA index:", genome)

        result = subprocess.run(
            [
                "samtools",
                "faidx",
                str(genome)
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
            universal_newlines=True
        )

        if result.returncode != 0:
            print(
                "ERROR indexing genome:",
                genome
            )
            print(result.stderr)
            return False

    return True


# ================================================================
# EXTRACT REGION
# ================================================================

def extract_region(
    genome,
    scaffold,
    start,
    end,
    outfile
):

    # Add flanking sequence
    region_start = max(
        1,
        start - FLANK
    )

    region_end = end + FLANK

    region = (
        f"{scaffold}:"
        f"{region_start}-"
        f"{region_end}"
    )

    with open(
        outfile,
        "w"
    ) as out:

        result = subprocess.run(
            [
                "samtools",
                "faidx",
                str(genome),
                region
            ],
            stdout=out,
            stderr=subprocess.PIPE,
            universal_newlines=True
        )

    if result.returncode != 0:

        print(
            "ERROR extracting:",
            region
        )

        print(
            result.stderr.strip()
        )

        return False

    return True


# ================================================================
# MAIN
# ================================================================

total_rows = 0
candidate_rows = 0
extracted = 0
skipped_no_hit = 0
missing_genome = 0
failed = 0

processed_genomes = {}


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

        total_rows += 1

        species = row["Species"]
        gene = row["Gene"]
        classification = row[
            "Genome_Classification"
        ]

        # --------------------------------------------------------
        # Ignore genuine NO-HIT rows
        # --------------------------------------------------------

        if classification == "NO_GENOME_HIT":

            skipped_no_hit += 1
            continue

        candidate_rows += 1

        # --------------------------------------------------------
        # Coordinates
        # --------------------------------------------------------

        scaffold = row["Scaffold"]

        if not scaffold:
            print(
                "No scaffold:",
                species,
                gene
            )
            failed += 1
            continue

        try:

            start = int(
                row["Subject_Start"]
            )

            end = int(
                row["Subject_End"]
            )

        except ValueError:

            print(
                "Invalid coordinates:",
                species,
                gene
            )

            failed += 1
            continue

        # --------------------------------------------------------
        # Find genome
        # --------------------------------------------------------

        if species not in processed_genomes:

            genome = find_genome(
                species
            )

            processed_genomes[
                species
            ] = genome

        else:

            genome = processed_genomes[
                species
            ]

        if genome is None:

            print(
                "Genome not found:",
                species
            )

            missing_genome += 1
            continue

        # --------------------------------------------------------
        # Ensure FASTA index
        # --------------------------------------------------------

        if not ensure_index(genome):

            failed += 1
            continue

        # --------------------------------------------------------
        # Output filename
        # --------------------------------------------------------

        outfile = (
            OUTPUT_DIR
            / f"{species}__{gene}.fa"
        )

        # --------------------------------------------------------
        # Extract
        # --------------------------------------------------------

        success = extract_region(
            genome,
            scaffold,
            start,
            end,
            outfile
        )

        if success:

            extracted += 1

            print(
                f"Extracted: {species} "
                f"{gene} "
                f"{classification} "
                f"{scaffold}:{start}-{end}"
            )

        else:

            failed += 1


# ================================================================
# REPORT
# ================================================================

print()
print("=" * 70)
print("CANDIDATE GENOMIC REGION EXTRACTION")
print("=" * 70)

print(
    "Input rows           :",
    total_rows
)

print(
    "Candidate rows       :",
    candidate_rows
)

print(
    "NO-GENOME-HIT skipped:",
    skipped_no_hit
)

print(
    "Regions extracted    :",
    extracted
)

print(
    "Missing genomes      :",
    missing_genome
)

print(
    "Failed               :",
    failed
)

print()
print(
    "Output directory:"
)

print(
    OUTPUT_DIR
)
