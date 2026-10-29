import pandas as pd
from pathlib import Path

base = Path(".")
genes_file = base / "inputs/CNE_priority_gene_coordinates.tsv"
cne_file = base / "results_85gene_v319/high_priority_cne_candidates.tsv"

genes = pd.read_csv(genes_file, sep="\t")
cnes = pd.read_csv(cne_file, sep="\t")

genes.columns = genes.columns.str.strip().str.lower()
cnes.columns = cnes.columns.str.strip().str.lower()

genes["gene"] = genes["gene"].astype(str).str.strip()
cnes["gene"] = cnes["gene"].astype(str).str.strip()

priority = set(genes["gene"])
selected = cnes[cnes["gene"].isin(priority)].copy()

out = base / "divergence_analysis"
out.mkdir(exist_ok=True)

genes.to_csv(out / "priority_35_genes.tsv", sep="\t", index=False)
selected.to_csv(
    out / "priority_gene_cne_candidates.tsv", sep="\t", index=False
)

counts = (
    selected.groupby("gene")
    .size()
    .rename("high_priority_CNE_candidates")
    .reset_index()
)

summary = genes[["gene"]].merge(counts, on="gene", how="left")
summary["high_priority_CNE_candidates"] = (
    summary["high_priority_CNE_candidates"].fillna(0).astype(int)
)
summary.to_csv(
    out / "priority_gene_CNE_counts.tsv", sep="\t", index=False
)

print("Genes in coordinate table:", len(genes))
print("Unique gene symbols:", genes["gene"].nunique())
print("Candidate records matching these genes:", len(selected))
print("Genes with at least one high-priority candidate:",
      (summary["high_priority_CNE_candidates"] > 0).sum())
print("Genes without a high-priority candidate:",
      (summary["high_priority_CNE_candidates"] == 0).sum())

print("\nCandidate counts by gene:")
print(summary.to_string(index=False))

print("\nSaved files:")
print(out / "priority_35_genes.tsv")
print(out / "priority_gene_cne_candidates.tsv")
print(out / "priority_gene_CNE_counts.tsv")
