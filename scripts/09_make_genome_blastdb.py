#!/usr/bin/env python3

from pathlib import Path
import subprocess

project = Path("/media/disk2/Divya_Kirti_Project")

genomes = list(project.glob("genomes/extracted/*/ncbi_dataset/data/*/*.fna"))

print(f"Found {len(genomes)} genomes")

blastdb_dir = project / "genomes" / "blastdb"
blastdb_dir.mkdir(exist_ok=True)

for genome in genomes:

    species = genome.parents[3].name

    out = blastdb_dir / species

    if (out.with_suffix(".nin")).exists():
        print(f"Skipping {species}")
        continue

    print(f"Creating BLAST DB: {species}")

    subprocess.run([
        "makeblastdb",
        "-in", str(genome),
        "-dbtype", "nucl",
        "-out", str(out)
    ], check=True)

print("\nFinished.")
