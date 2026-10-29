from pathlib import Path
import pandas as pd

input_file = Path(
    "results_35gene_phastCons/cne_candidates_ge100bp_annotated.tsv"
)
out_dir = Path("results_35gene_phastCons")

df = pd.read_csv(input_file, sep="\t")

# Verify that the expected columns are present.
required = {
    "gene", "chrom", "start", "end",
    "element_count", "max_LOD", "position_class"
}
missing = required - set(df.columns)
if missing:
    raise ValueError(f"Missing required columns: {sorted(missing)}")

df["region_length"] = df["end"] - df["start"]

# Group identical genomic intervals while preserving all gene assignments.
keys = ["chrom", "start", "end"]
records = []

for (chrom, start, end), group in df.groupby(keys, sort=False):
    row = group.iloc[0].to_dict()
    row["gene_assignments"] = ";".join(sorted(group["gene"].unique()))
    row["number_of_gene_assignments"] = group["gene"].nunique()
    row["region_length"] = int(end - start)

    # Keep the strongest available conservation evidence for this interval.
    row["max_LOD"] = pd.to_numeric(
        group["max_LOD"], errors="coerce"
    ).max()

    row["element_count"] = pd.to_numeric(
        group["element_count"], errors="coerce"
    ).max()

    records.append(row)

unique = pd.DataFrame(records)

# Primary pilot: >=200 bp. Rank by length and conservation evidence.
pilot = unique[unique["region_length"] >= 200].copy()
pilot = pilot.sort_values(
    ["max_LOD", "region_length", "element_count"],
    ascending=[False, False, False],
    na_position="last"
)
pilot.insert(0, "pilot_rank", range(1, len(pilot) + 1))

unique.to_csv(
    out_dir / "cne_candidates_unique.tsv", sep="\t", index=False
)
pilot.to_csv(
    out_dir / "cne_divergence_pilot_ge200bp.tsv",
    sep="\t", index=False
)

print("Original candidate rows:", len(df))
print("Unique genomic intervals:", len(unique))
print("Unique intervals >=200 bp:", len(pilot))
print("\nPilot candidates by positional class:")
print(pilot["position_class"].value_counts(dropna=False).to_string())
print("\nTop 20 pilot candidates:")
cols = [
    "pilot_rank", "gene_assignments", "chrom", "start", "end",
    "region_length", "element_count", "max_LOD",
    "position_class", "number_of_gene_assignments"
]
print(pilot[cols].head(20).to_string(index=False))

print("\nSaved:")
print(out_dir / "cne_candidates_unique.tsv")
print(out_dir / "cne_divergence_pilot_ge200bp.tsv")
