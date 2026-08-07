import csv
import glob
import os
import subprocess

PROJECT = "/media/disk2/Divya_Kirti_Project"

SUMMARY = os.path.join(
    PROJECT,
    "results",
    "blast_summary",
    "candidate_blastx_summary.tsv"
)

QUERY_DIR = os.path.join(
    PROJECT,
    "results",
    "candidate_regions"
)

DB = os.path.join(
    PROJECT,
    "reference",
    "blastdb",
    "reference_proteins"
)

OUTDIR = os.path.join(
    PROJECT,
    "results",
    "genome_blast",
    "rescue_blastx"
)

os.makedirs(OUTDIR, exist_ok=True)

# ------------------------------------------------------------
# Find candidates with NO_BLASTX_HIT
# ------------------------------------------------------------

no_hits = []

with open(SUMMARY, "r") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        if row["BLASTX_Status"] == "NO_BLASTX_HIT":
            no_hits.append(
                (row["Species"], row["Gene"])
            )

print("=" * 70)
print("BLASTX RESCUE")
print("=" * 70)
print("No-hit candidates:", len(no_hits))
print()

# ------------------------------------------------------------
# Run relaxed BLASTX
# ------------------------------------------------------------

completed = 0
failed = 0

for i, (species, gene) in enumerate(no_hits, 1):

    query = os.path.join(
        QUERY_DIR,
        species + "__" + gene + ".fa"
    )

    output = os.path.join(
        OUTDIR,
        species + "__" + gene + ".blastx.tsv"
    )

    print(
        "[{}/{}] {}__{}".format(
            i,
            len(no_hits),
            species,
            gene
        )
    )

    if not os.path.exists(query):
        print("  QUERY MISSING")
        failed += 1
        continue

    cmd = [
        "blastx",
        "-query", query,
        "-db", DB,
        "-out", output,
        "-outfmt",
        "6 qseqid sseqid pident length mismatch gapopen "
        "qstart qend sstart send evalue bitscore",
        "-evalue", "1000",
        "-max_target_seqs", "10",
        "-num_threads", "8"
    ]

    try:
        result = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE
        )

        if result.returncode != 0:
            print("  FAILED")
            failed += 1
            continue

        completed += 1

        # Count hits
        hit_count = 0

        with open(output, "r") as f:
            for line in f:
                if line.strip():
                    hit_count += 1

        print("  Hits:", hit_count)

    except Exception as e:
        print("  ERROR:", e)
        failed += 1

print()
print("=" * 70)
print("RESCUE BLASTX COMPLETE")
print("=" * 70)
print("Candidates:", len(no_hits))
print("Completed :", completed)
print("Failed    :", failed)
print()
print("Output:")
print(OUTDIR)
