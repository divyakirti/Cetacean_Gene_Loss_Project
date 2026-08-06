#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

# Project directory
project = Path.home() / "Divya_Kirti_Project"
supp_dir = project / "supplementary"

files = [
    "Cetacean_gene_loss.xlsx",
    "aaw6671_tables_s1_to_s5.xlsx"
]

for file in files:

    print("=" * 80)
    print("FILE:", file)
    print("=" * 80)

    excel = pd.ExcelFile(supp_dir / file, engine="openpyxl")

    print("\nSheets found:\n")

    for sheet in excel.sheet_names:

        print(f"---- {sheet} ----")

        df = pd.read_excel(excel, sheet_name=sheet, engine="openpyxl")

        print("Rows :", df.shape[0])
        print("Cols :", df.shape[1])

        print("\nColumn names:")

        for col in df.columns:
            print("  ", col)

        print("\nFirst five rows:\n")

        print(df.head())

        print("\n")
