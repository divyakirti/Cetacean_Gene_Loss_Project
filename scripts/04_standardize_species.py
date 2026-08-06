#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

project = Path.home() / "Divya_Kirti_Project"

species = pd.read_csv(
    project / "metadata" / "matrix_species.tsv",
    sep="\t"
)

corrections = {
    "Tursiops trunctus": "Tursiops truncatus",
    "Globicephla melas": "Globicephala melas",
    "Antilocapra americano": "Antilocapra americana",
    "Giraffa camelopardolis": "Giraffa camelopardalis",
    "Cervus candensis": "Cervus canadensis",
    "Neophocaena asiaeeorientalis": "Neophocaena asiaeorientalis",
    "Physeter catodon": "Physeter macrocephalus"
}

species["Original_Name"] = species["Species"]
species["Species"] = species["Species"].replace(corrections)

species.to_csv(
    project / "metadata" / "species_mapping.tsv",
    sep="\t",
    index=False
)

print("Species mapping file created.")
print(species)
