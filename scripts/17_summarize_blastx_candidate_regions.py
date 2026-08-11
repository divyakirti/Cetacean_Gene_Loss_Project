from pathlib import Path
import csv
import re

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

BLAST_DIR = PROJECT / "results" / "genome_blast" / "outfmt7"
OUT_DIR = PROJECT / "results" / "blastx_summary"

OUT_DIR.mkdir(parents=True, exist_ok=True)

outfile = OUT_DIR / "candidate_region_blastx_summary.tsv"

rows = []

for f in sorted(BLAST_DIR.glob("*.blastx.txt")):

    name = f.stem.replace(".blastx", "")

    if "__" not in name:
        continue

    species, gene = name.split("__", 1)

    query = ""
    hits = []

    with open(f) as fh:

        for line in fh:

            line = line.rstrip()

            if line.startswith("# Query:"):
                query = line.split("# Query:", 1)[1].strip()

            if line.startswith("#") or not line:
                continue

            fields = line.split("\t")

            if len(fields) < 12:
                continue

            try:
                subject = fields[1]
                identity = float(fields[2])
                aln_len = int(fields[3])
                evalue = float(fields[10])
                bitscore = float(fields[11])
            except ValueError:
                continue

            hits.append({
                "subject": subject,
                "identity": identity,
                "alignment_length": aln_len,
                "evalue": evalue,
                "bitscore": bitscore
            })

    if hits:

        # Best hit = highest bit score
        best = max(hits, key=lambda x: x["bitscore"])

        rows.append([
            species,
            gene,
            query,
            best["subject"],
            best["identity"],
            best["alignment_length"],
            best["evalue"],
            best["bitscore"],
            len(hits)
        ])

    else:

        rows.append([
            species,
            gene,
            query,
            "",
            "",
            "",
            "",
            "",
            0
        ])

with open(outfile, "w", newline="") as out:

    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "species",
        "gene",
        "candidate_region",
        "best_subject",
        "best_identity",
        "best_alignment_length",
        "best_evalue",
        "best_bitscore",
        "number_of_hits"
    ])

    writer.writerows(rows)

print("=" * 70)
print("BLASTX CANDIDATE REGION SUMMARY")
print("=" * 70)
print("Files processed:", len(rows))
print("Output:", outfile)
print("=" * 70)
