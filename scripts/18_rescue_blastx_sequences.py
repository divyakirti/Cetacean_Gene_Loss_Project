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
    "rescue_blastx_sequences"
)

os.makedirs(OUTDIR, exist_ok=True)

cases = []

with open(SUMMARY) as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        if row["BLASTX_Status"] == "NO_BLASTX_HIT":
            cases.append((row["Species"], row["Gene"]))

print("=" * 70)
print("RESCUE BLASTX WITH TRANSLATED SEQUENCES")
print("=" * 70)
print("Cases:", len(cases))
print()

for i, (species, gene) in enumerate(cases, 1):

    query = os.path.join(
        QUERY_DIR,
        species + "__" + gene + ".fa"
    )

    output = os.path.join(
        OUTDIR,
        species + "__" + gene + ".blastx.tsv"
    )

    print("[{}/{}] {}__{}".format(
        i, len(cases), species, gene
    ))

    cmd = [
        "blastx",
        "-query", query,
        "-db", DB,
        "-out", output,
        "-outfmt",
        "6 qseqid sseqid pident length mismatch gapopen "
        "qstart qend sstart send evalue bitscore qseq sseq",
        "-evalue", "1000",
        "-max_target_seqs", "10",
        "-num_threads", "8"
    ]

    subprocess.run(
        cmd,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL
    )

print()
print("=" * 70)
print("COMPLETE")
print("=" * 70)
print(OUTDIR)
