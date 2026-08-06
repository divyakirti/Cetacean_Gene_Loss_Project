#!/usr/bin/env python3

import subprocess
import csv
import os

project_dir = "/media/disk2/Divya_Kirti_Project"

input_file = os.path.join(project_dir, "metadata", "unique_srx_clean.txt")
output_file = os.path.join(project_dir, "metadata", "srr_accessions.tsv")

with open(output_file, "w", newline="") as outfile:
    writer = csv.writer(outfile, delimiter="\t")
    writer.writerow(["SRX", "SRR"])

    with open(input_file) as infile:
        for srx in infile:
            srx = srx.strip()

            print("Processing", srx)

            cmd = f'esearch -db sra -query {srx} | efetch -format runinfo'

            result = subprocess.run(
                cmd,
                shell=True,
                stdout=subprocess.PIPE,
		stderr=subprocess.PIPE,
		universal_newlines=True
            )

            lines = result.stdout.strip().splitlines()

            if len(lines) < 2:
                print("No SRR found for", srx)
                continue

            reader = csv.DictReader(lines)

            for row in reader:
                writer.writerow([srx, row["Run"]])

print("\nFinished.")
print("Saved:", output_file)
