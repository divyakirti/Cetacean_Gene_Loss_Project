#!/usr/bin/env python3

import pandas as pd
import subprocess
import json
from pathlib import Path

project = Path.home() / "Divya_Kirti_Project"

species_file = project / "metadata" / "species_mapping.tsv"
output_file = project / "metadata" / "reference_assemblies.tsv"

species_df = pd.read_csv(species_file, sep="\t")

results = []

for species in species_df["Species"]:

    print(f"\nSearching: {species}")

    cmd = [
        str(Path.home() / "software" / "datasets"),
        "summary",
        "genome",
        "taxon",
        species,
        "--assembly-source",
        "RefSeq",
        "--reference"
    ]

    try:

        output = subprocess.check_output(
            cmd,
            stderr=subprocess.DEVNULL
        )

        data = json.loads(output)

        if data.get("total_count", 0) == 0:

            results.append({
                "Species": species,
                "Assembly": "",
                "Assembly_Name": "",
                "Assembly_Level": "",
                "RefSeq_Category": "",
                "Source": "",
                "Status": "NOT_FOUND"
            })

            continue

        report = data["reports"][0]

        assembly = report["accession"]

        info = report["assembly_info"]

        results.append({

            "Species": species,

            "Assembly": assembly,

            "Assembly_Name": info.get("assembly_name", ""),

            "Assembly_Level": info.get("assembly_level", ""),

            "RefSeq_Category": info.get("refseq_category", ""),

            "Source": "RefSeq",

            "Status": "FOUND"

        })

    except Exception:

        results.append({

            "Species": species,

            "Assembly": "",

            "Assembly_Name": "",

            "Assembly_Level": "",

            "RefSeq_Category": "",

            "Source": "",

            "Status": "ERROR"

        })


df = pd.DataFrame(results)

df.to_csv(output_file,
          sep="\t",
          index=False)

print("\n=====================================")
print("Finished")
print("=====================================")

print(df)

print("\nSaved to")

print(output_file)
