import csv
import subprocess
from pathlib import Path

# Project directories

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

SUMMARY = PROJECT / "results" / "blast_summary" / "blast_summary.tsv"
GENOME_DIR = PROJECT / "genomes" / "extracted"
OUTPUT_DIR = PROJECT / "validation" / "genomic_regions"

FLANK = 10000   # extract ±10 kb around the BLAST hit

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

#Read BLAST Sunmary

with open(SUMMARY) as infile:

    reader = csv.DictReader(infile, delimiter="\t")

    for row in reader:

        species = row["Species"]
        gene = row["Gene"]
        scaffold = row["Scaffold"]

        if scaffold == "":
            continue

        try:
            start = int(row["Start"])
            end = int(row["End"])
        except ValueError:
            continue

        if start > end:
            start, end = end, start

        start = max(1, start - FLANK)
        end = end + FLANK

        # Locate genome FASTA

        fasta_files = list((GENOME_DIR / species).rglob("*.fna"))

        if len(fasta_files) == 0:
            print("Genome not found:", species)
            continue

        genome = fasta_files[0]

        region = f"{scaffold}:{start}-{end}"

        outfile = OUTPUT_DIR / f"{species}_{gene}.fa"

        cmd = [
            "samtools",
            "faidx",
            str(genome),
            region
        ]

        try:
            with open(outfile, "w") as out:
                subprocess.run(
                    cmd,
                    stdout=out,
                    stderr=subprocess.PIPE,
                    check=True
                )

            print(f"[OK] {species:35s} {gene:15s}")

        except subprocess.CalledProcessError:
            print(f"[FAILED] {species} {gene}")

print("\n==========================================")
print("Genomic region extraction completed.")
print("Output folder:", OUTPUT_DIR)
print("==========================================")
