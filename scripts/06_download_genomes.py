#!/usr/bin/env python3

import subprocess
import pandas as pd
from pathlib import Path
import zipfile
import time

project = Path.home() / "Divya_Kirti_Project"

metadata = project / "metadata" / "reference_assemblies.tsv"
download_dir = project / "genomes" / "raw"

download_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(metadata, sep="\t")
found = df[df["Status"] == "FOUND"]

print("=" * 60)
print("Downloading genomes")
print("=" * 60)


def valid_zip(path):
    if not path.exists():
        return False

    try:
        with zipfile.ZipFile(path, "r") as z:
            return z.testzip() is None
    except Exception:
        return False


for _, row in found.iterrows():

    species = row["Species"]
    accession = row["Assembly"]

    outfile = download_dir / f"{species.replace(' ', '_')}.zip"

    if outfile.exists():
        if valid_zip(outfile):
            print(f"Skipping {species} (already downloaded)")
            continue
        else:
            print(f"Removing corrupted ZIP for {species}")
            outfile.unlink()

    print("\n" + "=" * 60)
    print(f"Downloading: {species}")
    print(f"Assembly: {accession}")

    cmd = [
        str(Path.home() / "software" / "datasets"),
        "download",
        "genome",
        "accession",
        accession,
        "--filename",
        str(outfile)
    ]

    success = False

    for attempt in range(1, 4):

        print(f"Attempt {attempt}/3")

        result = subprocess.run(cmd)

        if result.returncode == 0 and valid_zip(outfile):
            print("✓ Download complete")
            success = True
            break

        print("Download failed")

        if outfile.exists():
            outfile.unlink()

        time.sleep(10)

    if not success:
        print(f"FAILED: {species}")

print("\nAll downloads finished.")
