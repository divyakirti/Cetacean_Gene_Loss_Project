#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

project = Path.home() / "Divya_Kirti_Project"

# Load cleaned species
species = pd.read_csv(
    project / "metadata" / "species_mapping.tsv",
    sep="\t"
)

# Load assembly information
assemblies = pd.read_csv(
    project / "metadata" / "genome_assemblies.tsv",
    sep="\t"
)

# Merge using scientific names
matched = species.merge(
    assemblies,
    left_on="Species",
    right_on="Scientific_name",
    how="left"
)

# Save
matched.to_csv(
    project / "metadata" / "species_assembly_mapping.tsv",
    sep="\t",
    index=False
)

print("="*60)
print("Species → Assembly mapping")
print("="*60)

print(matched)

print("\nMatched:", matched["Assembly"].notna().sum())
print("Unmatched:", matched["Assembly"].isna().sum())
