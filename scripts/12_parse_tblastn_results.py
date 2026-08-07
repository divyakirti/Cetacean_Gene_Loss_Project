import re
import csv
from pathlib import Path

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

blast_root = PROJECT / "results" / "genome_blast" / "outfmt1"
output_dir = PROJECT / "results" / "blast_summary"
output_dir.mkdir(parents=True, exist_ok=True)

output_file = output_dir / "blast_summary.tsv"

rows = []


def parse_best_hit(lines):
    """
    Parse the first/best significant BLAST hit and extract
    coordinates belonging to that subject sequence only.
    """

    scaffold = ""
    score = ""
    evalue = ""
    start = ""
    end = ""

    # ---------------------------------------------------------
    # Find the first significant hit
    # ---------------------------------------------------------

    hit_index = None

    for i, line in enumerate(lines):

        if "Sequences producing significant alignments" in line:

            for j in range(i + 1, len(lines)):

                hit = lines[j].strip()

                if not hit:
                    continue

                match = re.match(
                    r"^(\S+).*?(\d+(?:\.\d+)?)\s+([0-9eE.+-]+)$",
                    hit
                )

                if match:
                    scaffold = match.group(1)
                    score = match.group(2)
                    evalue = match.group(3)
                    hit_index = j
                    break

            break

    if hit_index is None:
        return scaffold, start, end, score, evalue

    # ---------------------------------------------------------
    # Find coordinates belonging to the FIRST subject hit
    # ---------------------------------------------------------

    coords = []

    alignment_started = False
    current_subject = None

    for line in lines[hit_index + 1:]:

        # End of BLAST report
        if line.startswith("Lambda"):
            break

        # Start of alignment
        if line.startswith("Query_"):
            alignment_started = True
            continue

        if not alignment_started:
            continue

        # Subject alignment line.
        #
        # Examples:
        #
        # 0        10045399   sequence   10045431
        #
        # 25       55963418   sequence   55963254
        #
        match = re.match(
            r"^\s*(\d+)\s+(\d+)\s+.*?\s+(\d+)\s*$",
            line.rstrip()
        )

        if not match:
            continue

        subject_start = int(match.group(2))
        subject_end = int(match.group(3))

        # -----------------------------------------------------
        # The BLAST alignment output does not explicitly repeat
        # the subject accession on every line. Since we are
        # parsing the first significant hit, retain all HSP
        # coordinates until the next independent hit begins.
        # -----------------------------------------------------

        coords.append(subject_start)
        coords.append(subject_end)

    if coords:
        start = min(coords)
        end = max(coords)

    return scaffold, start, end, score, evalue


# =============================================================
# Parse all BLAST reports
# =============================================================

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

            with open(blast_file, errors="ignore") as f:
                lines = f.readlines()

            # Explicit no-hit report
            if "No hits found" in "".join(lines):

                pass

            else:

                (
                    scaffold,
                    start,
                    end,
                    score,
                    evalue
                ) = parse_best_hit(lines)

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


# =============================================================
# Write summary
# =============================================================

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
