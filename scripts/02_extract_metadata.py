#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

project = Path.home() / "Divya_Kirti_Project"

supp = project / "supplementary"
meta = project / "metadata"

#########################################
# Load Table S1
#########################################

table1 = pd.read_excel(
    supp / "aaw6671_tables_s1_to_s5.xlsx",
    sheet_name="Table S1",
    header=4,
    engine="openpyxl"
)

table1 = table1.iloc[:, 0:3]
table1.columns = ["Assembly", "Species", "Scientific_name"]

table1 = table1.dropna(subset=["Assembly"])

#########################################
# Load Table S3
#########################################

table3 = pd.read_excel(
    supp / "aaw6671_tables_s1_to_s5.xlsx",
    sheet_name="Table S3",
    header=4,
    engine="openpyxl"
)

table3 = table3[["Gene", "Species", "SRA ID"]]

table3 = table3.dropna()

#########################################
# Load Gene Matrix
#########################################

gene_matrix = pd.read_excel(
    supp / "Cetacean_gene_loss.xlsx",
    sheet_name="Sheet1",
    engine="openpyxl"
)

genes = gene_matrix["GENES"].dropna()

#########################################
# Save files
#########################################

table1.to_csv(
    meta / "genome_assemblies.tsv",
    sep="\t",
    index=False
)

table3.to_csv(
    meta / "sra_accessions.tsv",
    sep="\t",
    index=False
)

genes.to_csv(
    meta / "genes.tsv",
    sep="\t",
    index=False,
    header=["Gene"]
)

print("=" * 50)
print("Metadata created")
print("=" * 50)

print()

print("Genome assemblies :", len(table1))
print("Genes            :", len(genes))
print("SRA records      :", len(table3))

print()

print("Saved in:")
print(meta)
