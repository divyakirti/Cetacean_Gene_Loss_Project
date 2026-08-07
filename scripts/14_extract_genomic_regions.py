

import csv
import subprocess
from pathlib import Path

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

SUMMARY = PROJECT / "results" / "blast_summary" / "blast_summary.tsv"
GENOMES = PROJECT / "genomes" / "extracted"
OUTDIR = PROJECT / "validation" / "genomic_regions"

FLANK = 10000

OUTDIR.mkdir(parents=True, exist_ok=True)

with open(SUMMARY) as f:

    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:

        species = row["Species"]
        gene = row["Gene"]
        scaffold = row["Scaffold"]

        if scaffold == "":
            continue

        try:
            start = int(row["Start"])
            end = int(row["End"])
        except:
            continue

        start = max(1, start - FLANK)
        end = end + FLANK

        genome = list(
            (GENOMES / species).rglob("*.fna")
        )

        if len(genome) == 0:
            print("Genome not found:", species)
            continue

        genome = genome[0]

        outfile = OUTDIR / f"{species}_{gene}.fa"

        region = f"{scaffold}:{start}-{end}"

        cmd = [
            "samtools",
            "faidx",
            str(genome),
            region
        ]

        with open(outfile, "w") as out:

            subprocess.run(
                cmd,
                stdout=out,
                stderr=subprocess.DEVNULL
            )

        print(f"Extracted {species} {gene}")

print("\nFinished.")
