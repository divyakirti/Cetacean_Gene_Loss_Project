#!/usr/bin/env python3

import os
import re
import subprocess
import time

PROJECT = "/media/disk2/Divya_Kirti_Project"

GENE_FILE = os.path.join(PROJECT, "metadata", "genes.tsv")
OUTDIR = os.path.join(PROJECT, "reference", "genes")
LOGDIR = os.path.join(PROJECT, "logs")

os.makedirs(OUTDIR, exist_ok=True)
os.makedirs(LOGDIR, exist_ok=True)

with open(GENE_FILE) as f:
    genes = [line.strip() for line in f.readlines()[1:] if line.strip()]

failed = []

for gene in genes:

    # Use the original gene name unless an alias is present in parentheses
    search_gene = gene

    m = re.search(r"\((.*?)\)", gene)
    if m:
        search_gene = m.group(1).strip()

    print("=" * 60)
    print("Processing:", gene)
    print("Searching as:", search_gene)

    query = (
        '"{}"[Gene] AND Homo sapiens[Organism] '
        'AND srcdb_refseq[PROP] '
        'AND biomol_mrna[PROP]'
    ).format(search_gene)

    cmd = (
        "esearch -db nucleotide -query '{}' "
        "| efetch -format fasta_cds_na"
    ).format(query)

    result = subprocess.run(
        cmd,
        shell=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True
    )

    fasta = result.stdout.strip()

    if fasta.startswith(">"):

        records = fasta.split(">")

        first_record = ">" + records[1].strip() + "\n"

        outfile = os.path.join(OUTDIR, gene + ".fasta")

        with open(outfile, "w") as out:
            out.write(first_record)

        print("Saved:", outfile)

    else:

        print("FAILED")
        failed.append(gene)

    time.sleep(0.4)

print("\nFinished")
print("Downloaded:", len(genes) - len(failed))
print("Failed:", len(failed))

if failed:

    logfile = os.path.join(LOGDIR, "failed_gene_downloads.txt")

    with open(logfile, "w") as f:
        for gene in failed:
            f.write(gene + "\n")

    print("Failure list written to", logfile)
