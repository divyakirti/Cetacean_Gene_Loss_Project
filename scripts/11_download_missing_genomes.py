import os
import subprocess

input_file="metadata/missing_assemblies.tsv"

outdir="genomes/raw"

os.makedirs(outdir,exist_ok=True)

for line in open(input_file):
    species,assembly=line.strip().split("\t")

    print("Downloading",species,assembly)

    cmd=f"""
datasets download genome accession {assembly} \
--include genome \
--filename {outdir}/{species}.zip
"""

    subprocess.run(cmd,shell=True)
