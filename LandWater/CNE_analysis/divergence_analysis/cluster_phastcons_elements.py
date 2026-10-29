import pandas as pd
from pathlib import Path

source = Path("results_35gene_phastCons/all_raw_phastCons100way_elements.tsv")
output = Path("results_35gene_phastCons/cne_clusters_gap50.tsv")
gap_limit = 50

df = pd.read_csv(source, sep="\t")
df = df.sort_values(["gene", "element_chrom", "chromStart", "chromEnd"])

clusters = []

for (gene, chrom), group in df.groupby(["gene", "element_chrom"], sort=False):
    group = group.sort_values(["chromStart", "chromEnd"])
    current = None

    for row in group.itertuples(index=False):
        start = int(row.chromStart)
        end = int(row.chromEnd)

        if current is None or start - current["end"] > gap_limit:
            if current is not None:
                clusters.append(current)

            current = {
                "gene": gene,
                "chrom": chrom,
                "start": start,
                "end": end,
                "element_count": 1,
                "covered_bp": end - start,
                "max_LOD": float(row.LOD),
                "max_score": float(row.score),
                "sum_element_scores": float(row.score),
            }
        else:
            current["covered_bp"] += max(0, end - max(start, current["end"]))
            current["end"] = max(current["end"], end)
            current["element_count"] += 1
            current["max_LOD"] = max(current["max_LOD"], float(row.LOD))
            current["max_score"] = max(current["max_score"], float(row.score))
            current["sum_element_scores"] += float(row.score)

    if current is not None:
        clusters.append(current)

result = pd.DataFrame(clusters)
result["region_length"] = result["end"] - result["start"]
result["gap_limit_bp"] = gap_limit

result = result[
    [
        "gene", "chrom", "start", "end", "region_length",
        "element_count", "covered_bp", "max_LOD",
        "max_score", "sum_element_scores", "gap_limit_bp"
    ]
].sort_values(["gene", "chrom", "start"])

result.to_csv(output, sep="\t", index=False)

print(f"Input elements: {len(df):,}")
print(f"Genes: {df['gene'].nunique()}")
print(f"Candidate clusters: {len(result):,}")
print(f"Output: {output}")

print("\nClusters per gene:")
print(result.groupby("gene").size().sort_values(ascending=False).to_string())

print("\nCluster length summary:")
print(result["region_length"].describe().to_string())

print("\nLargest clusters:")
print(
    result.sort_values("region_length", ascending=False)
    .head(10)
    .to_string(index=False)
)
