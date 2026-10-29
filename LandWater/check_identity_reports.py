from pathlib import Path
from datetime import datetime

root = Path("cetacean_gene_loss_results")

genes = [
    "ATP13A5", "SPMIP5", "CAPN13", "CPA4", "DGAT2L6", "DSG4",
    "ECT2L", "ELOVL3", "F12", "FABP12", "FAM149A", "GARIN1A",
    "FFAR3", "FMO1", "ADGRG7", "HERC6", "HSD17B11", "ACSM3",
    "IL31RA", "IRGC", "KLK11", "KLKB1", "LYPD5", "MAP3K19",
    "MGST2", "MMP12", "MSS51", "NOX1", "NR1I3", "PGLYRP1",
    "PGLYRP3", "POLM", "PSORS1C2", "REG4", "SEC14L3", "ANKZF1",
    "SLC28A1", "SLC47A1", "SLC4A9", "SLC6A18", "TAS1R3", "TGM5",
    "TGM6", "TRIM14", "TRIM34", "ARHGAP8", "ASIC5"
]

present, missing = [], []

for gene in genes:
    report = root / gene / "gene_loss_master_report.html"
    if report.is_file() and report.stat().st_size > 0:
        present.append(gene)
    else:
        missing.append(gene)

with open("identity_report_status.txt", "w") as out:
    out.write(f"Checked: {datetime.now()}\n")
    out.write(f"Total genes: {len(genes)}\n")
    out.write(f"Reports present: {len(present)}\n")
    out.write(f"Reports missing: {len(missing)}\n\n")
    out.write("=== MISSING REPORTS ===\n")
    out.write("\n".join(missing) if missing else "None")
    out.write("\n\n=== REPORTS PRESENT ===\n")
    out.write("\n".join(present) if present else "None")
    out.write("\n")

print("Status saved to identity_report_status.txt")
print(f"Reports present: {len(present)}")
print(f"Reports missing: {len(missing)}")
