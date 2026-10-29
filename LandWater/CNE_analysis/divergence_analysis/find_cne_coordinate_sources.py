from pathlib import Path
import pandas as pd

base = Path(".")
outdir = base / "divergence_analysis"

genes_df = pd.read_csv(base / "inputs/CNE_priority_gene_coordinates.tsv", sep="\t")
genes = sorted(set(genes_df["gene"].dropna().astype(str).str.strip()))

# Search likely candidate and conservation tables.
terms = ("cne", "phastcons", "conservation", "cluster",
         "priority", "candidate", "conserved", "element")
exts = {".tsv", ".bed", ".csv", ".txt"}

rows = []
for path in base.rglob("*"):
    if not path.is_file() or path.suffix.lower() not in exts:
        continue
    if "divergence_analysis" in path.parts:
        continue
    if not any(term in path.name.lower() for term in terms):
        continue

    hits = set()
    try:
        # Stream files line by line to avoid loading large tables into memory.
        with path.open("r", errors="ignore") as f:
            for line in f:
                fields = line.rstrip("\n").split("\t")
                # Match complete gene-symbol fields rather than arbitrary substrings.
                for field in fields:
                    value = field.strip()
                    if value in genes:
                        hits.add(value)
    except (OSError, UnicodeError):
        continue

    rows.append({
        "file": str(path),
        "gene_symbols_found": ",".join(sorted(hits)),
        "number_of_priority_genes_found": len(hits),
        "size_bytes": path.stat().st_size,
    })

result = pd.DataFrame(rows)
if not result.empty:
    result = result.sort_values(
        ["number_of_priority_genes_found", "size_bytes"],
        ascending=[False, False]
    )

outfile = outdir / "cne_coordinate_source_inventory.tsv"
result.to_csv(outfile, sep="\t", index=False)

print("Potential CNE/conservation files checked:", len(result))
print("Files containing exact priority gene-symbol fields:",
      int((result["number_of_priority_genes_found"] > 0).sum())
      if not result.empty else 0)
print("Inventory saved to:", outfile)

if not result.empty:
    print("\nTop 30 files:")
    print(result.head(30).to_string(index=False))
