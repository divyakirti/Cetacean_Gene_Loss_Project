import pandas as pd

candidates_file = "results_35gene_phastCons/cne_candidates_ge100bp.tsv"
genes_file = "inputs/CNE_priority_gene_coordinates.tsv"
output_file = "results_35gene_phastCons/cne_candidates_ge100bp_annotated.tsv"

candidates = pd.read_csv(candidates_file, sep="\t")
genes = pd.read_csv(genes_file, sep="\t")

genes.columns = [c.strip() for c in genes.columns]
candidates.columns = [c.strip() for c in candidates.columns]

required = {"gene", "chrom", "start", "end"}
if not required.issubset(candidates.columns):
    raise ValueError(f"Candidate table missing columns: {required - set(candidates.columns)}")

gene_required = {"gene", "chrom", "start", "end"}
if not gene_required.issubset(genes.columns):
    raise ValueError(
        f"Gene coordinate table columns are {genes.columns.tolist()}; "
        f"expected at least {gene_required}"
    )

gene_coords = genes.set_index("gene").to_dict("index")

def classify(row):
    gene = row["gene"]
    if gene not in gene_coords:
        return "gene_coordinates_missing"

    g = gene_coords[gene]
    if row["chrom"] != g["chrom"]:
        return "chromosome_mismatch"

    # Half-open interval overlap test; exact boundary convention has no
    # practical effect on these long intervals.
    if row["end"] <= g["start"] or row["start"] >= g["end"]:
        return "outside_gene_body"
    if row["start"] >= g["start"] and row["end"] <= g["end"]:
        return "gene_body"
    return "overlaps_gene_body"

candidates["position_class"] = candidates.apply(classify, axis=1)
candidates.to_csv(output_file, sep="\t", index=False)

print("Candidate regions:", len(candidates))
print("\nPosition classes:")
print(candidates["position_class"].value_counts(dropna=False).to_string())

print("\nPosition classes by gene:")
print(pd.crosstab(candidates["gene"], candidates["position_class"]).to_string())

print(f"\nSaved: {output_file}")
