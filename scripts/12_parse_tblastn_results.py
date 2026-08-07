import re
import csv
from pathlib import Path

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

blast_root = PROJECT / "results" / "genome_blast" / "outfmt1"
output_dir = PROJECT / "results" / "blast_summary"
output_dir.mkdir(parents=True, exist_ok=True)

output_file = output_dir / "blast_summary.tsv"

rows = []

for species_dir in sorted(blast_root.iterdir()):

    if not species_dir.is_dir():
        continue

    species = species_dir.name

    for blast_file in sorted(species_dir.glob("*.out1")):

        gene = blast_file.stem

        scaffold = ""
        score = ""
        evalue = ""
        start = ""
        end = ""

        try:
            with open(blast_file) as f:
                lines = f.readlines()

            # Find first significant hit
            
            for i, line in enumerate(lines):

                if "Sequences producing significant alignments" in line:

                    j = i + 2

                    if j < len(lines):

                        hit = lines[j].rstrip()

                        m = re.match(
                            r"\s*(\S+).*?([0-9]+)\s+([0-9eE\-\.+]+)$",
                            hit,
                        )

                        if m:
                            scaffold = m.group(1)
                            score = m.group(2)
                            evalue = m.group(3)

                    break

            # Extract genomic coordinates
            coords = []

            for line in lines:

                if line.startswith("Query_"):
                    continue

                m = re.match(
                    r"^\d+\s+(\d+).+?(\d+)\s*$",
                    line
                )

                if m:
                    coords.append(int(m.group(1)))
                    coords.append(int(m.group(2)))

            if coords:
                start = min(coords)
                end = max(coords)

        except Exception as e:
            print("Error:", blast_file, e)

        rows.append([
            species,
            gene,
            scaffold,
            start,
            end,
            score,
            evalue
        ])

with open(output_file, "w", newline="") as out:

    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "Species",
        "Gene",
        "Scaffold",
        "Start",
        "End",
        "Bitscore",
        "Evalue"
    ])

    writer.writerows(rows)

print("=" * 70)
print("Finished")
print("Results written to:")
print(output_file)
print("Total BLAST reports parsed:", len(rows))
print("=" * 70)
