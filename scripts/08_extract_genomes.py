#!/usr/bin/env python3

import zipfile
from pathlib import Path
import shutil

project = Path.home() / "Divya_Kirti_Project"

zip_dir = project / "genomes" / "raw"
out_dir = project / "genomes" / "extracted"

out_dir.mkdir(parents=True, exist_ok=True)

for zip_file in sorted(zip_dir.glob("*.zip")):

    species = zip_file.stem
    species_dir = out_dir / species

    if species_dir.exists():
        print(f"Skipping {species}")
        continue

    print(f"Extracting {species}")

    with zipfile.ZipFile(zip_file) as z:
        z.extractall(species_dir)

print("\nFinished.")
