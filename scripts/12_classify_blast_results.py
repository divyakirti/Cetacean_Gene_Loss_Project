from pathlib import Path
import re
import csv

project = Path("/media/disk2/Divya_Kirti_Project")

blast_dir = project / "results" / "genome_blast" / "outfmt1"
out_dir = project / "validation"
out_dir.mkdir(parents=True, exist_ok=True)

output = out_dir / "blast_validation_status.tsv"

rows = []

for blast_file in sorted(blast_dir.glob("*/*.out1")):

    species = blast_file.parent.name
    gene = blast_file.stem

    text = blast_file.read_text(errors="ignore")

    # Check for explicit no-hit result
    if "No hits found" in text:
        status = "NO_HIT"
        bitscore = ""
        evalue = ""
        scaffold = ""
        start = ""
        end = ""

    else:
        status = "HIT"

        bitscore = ""
        evalue = ""
        scaffold = ""
        start = ""
        end = ""

        # Find first significant alignment line
        lines = text.splitlines()

        for i, line in enumerate(lines):

            if "Sequences producing significant alignments:" in line:

                # Search following lines for an alignment
                for candidate in lines[i+1:i+10]:

                    candidate = candidate.strip()

                    if not candidate:
                        continue

                    # Skip formatting/header lines
                    if candidate.startswith("Query"):
                        continue

                    # Try to extract scaffold, bitscore and e-value
                    match = re.search(
                        r"^(\S+).*?(\d+(?:\.\d+)?)\s+([0-9.eE+-]+)$",
                        candidate
                    )

                    if match:
                        scaffold = match.group(1)
                        bitscore = match.group(2)
                        evalue = match.group(3)
                        break

                break

    rows.append([
        species,
        gene,
        status,
        scaffold,
        bitscore,
        evalue
    ])

with open(output, "w", newline="") as f:

    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Species",
        "Gene",
        "BLAST_status",
        "Scaffold",
        "Bitscore",
        "Evalue"
    ])

    writer.writerows(rows)

print("Created:")
print(output)

print()
print("Total BLAST reports:", len(rows))

print(
    "NO_HIT:",
    sum(1 for r in rows if r[2] == "NO_HIT")
)

print(
    "HIT:",
    sum(1 for r in rows if r[2] == "HIT")
)
