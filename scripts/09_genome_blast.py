#!/usr/bin/env python3

import os
import subprocess

PROJECT = "/media/disk2/Divya_Kirti_Project"

GENE_DIR = PROJECT + "/reference/genes"
DB_DIR = PROJECT + "/reference/blastdb"

OUT1 = PROJECT + "/results/genome_blast/outfmt1"
OUT7 = PROJECT + "/results/genome_blast/outfmt7"

os.makedirs(OUT1, exist_ok=True)
os.makedirs(OUT7, exist_ok=True)
# --------------------------------------------------
# Find all reference gene FASTA files
# --------------------------------------------------

genes = sorted([
    f for f in os.listdir(GENE_DIR)
    if f.endswith(".fasta")
])

print("Reference genes found :", len(genes))


# --------------------------------------------------
# Find all genome BLAST databases
# --------------------------------------------------

genomes = sorted([
    d for d in os.listdir(DB_DIR)
    if os.path.isdir(os.path.join(DB_DIR, d))
])

print("Genome databases found:", len(genomes))
