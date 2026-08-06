#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

project = Path.home() / "Divya_Kirti_Project"

matrix = pd.read_excel(
    project / "supplementary" / "Cetacean_gene_loss.xlsx",
    sheet_name="Sheet1",
    engine="openpyxl"
)

species = []

for col in matrix.columns:
    if str(col).lower().startswith("species"):
        name = matrix[col].iloc[0]
        if pd.notna(name):
            species.append(name)

species_df = pd.DataFrame({"Species": species})

outfile = project / "metadata" / "matrix_species.tsv"
species_df.to_csv(outfile, sep="\t", index=False)

print("=" * 50)
print("Species extracted from gene-loss matrix")
print("=" * 50)
print()

print(species_df)

print()
print("Total species:", len(species_df))
print()
print("Saved to:", outfile)
