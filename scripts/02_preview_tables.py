#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

project = Path.home() / "Divya_Kirti_Project"
excel_file = project / "supplementary" / "aaw6671_tables_s1_to_s5.xlsx"

# Preview Table S1
print("=" * 80)
print("TABLE S1")
print("=" * 80)

t1 = pd.read_excel(excel_file, sheet_name="Table S1", header=None, engine="openpyxl")

for i in range(min(20, len(t1))):
    print(f"\nRow {i}")
    print(t1.iloc[i].tolist())

# Preview Table S3
print("\n" + "=" * 80)
print("TABLE S3")
print("=" * 80)

t3 = pd.read_excel(excel_file, sheet_name="Table S3", header=None, engine="openpyxl")

for i in range(min(20, len(t3))):
    print(f"\nRow {i}")
    print(t3.iloc[i].tolist())
