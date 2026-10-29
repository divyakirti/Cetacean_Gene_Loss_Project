from pathlib import Path
import pandas as pd

source = Path("divergence_analysis/batch_35genes_v1/full_run/all_mapping_hits.tsv")
outdir = Path("divergence_analysis/batch_35genes_v1/query_type_overlap_audit")

df = pd.read_csv(source, sep="\t", dtype=str)

required = {"candidate_id", "species", "query_type"}
if not required.issubset(df.columns):
    raise ValueError(f"Missing columns: {required - set(df.columns)}")

for col in required:
    df[col] = df[col].str.strip()

df["query_type"] = df["query_type"].str.upper()
df = df[df["query_type"].isin(["CNE", "FLANKED"])].copy()

species_order = [
    "Bos_taurus",
    "Eschrichtius_robustus",
    "Hippopotamus_amphibius",
    "Orcinus_orca",
]

summary = []
details = []

for species in species_order:
    sub = df[df["species"] == species]
    cne = set(sub.loc[sub["query_type"] == "CNE", "candidate_id"].dropna())
    flanked = set(sub.loc[sub["query_type"] == "FLANKED", "candidate_id"].dropna())

    both = cne & flanked
    cne_only = cne - flanked
    flanked_only = flanked - cne

    summary.append({
        "species": species,
        "CNE_candidates": len(cne),
        "FLANKED_candidates": len(flanked),
        "both": len(both),
        "CNE_only": len(cne_only),
        "FLANKED_only": len(flanked_only),
    })

    for candidate in sorted(both):
        details.append([species, candidate, "BOTH"])
    for candidate in sorted(cne_only):
        details.append([species, candidate, "CNE_ONLY"])
    for candidate in sorted(flanked_only):
        details.append([species, candidate, "FLANKED_ONLY"])

summary_df = pd.DataFrame(summary)
details_df = pd.DataFrame(
    details, columns=["species", "candidate_id", "category"]
)

summary_df.to_csv(outdir / "query_type_overlap_summary.tsv", sep="\t", index=False)
details_df.to_csv(outdir / "query_type_overlap_all_candidates.tsv", sep="\t", index=False)

unmatched = details_df[details_df["category"] != "BOTH"]
unmatched.to_csv(outdir / "query_type_unmatched_candidates.tsv", sep="\t", index=False)

print("\n========== QUERY-TYPE OVERLAP SUMMARY ==========")
print(summary_df.to_string(index=False))

print("\n========== EXACT UNMATCHED CANDIDATES ==========")
for species in species_order:
    part = unmatched[unmatched["species"] == species]
    print(f"\n{species}")
    for category in ["CNE_ONLY", "FLANKED_ONLY"]:
        ids = part.loc[part["category"] == category, "candidate_id"].tolist()
        print(f"  {category} ({len(ids)}):")
        print("    " + (", ".join(ids) if ids else "None"))

print("\n========== FILES WRITTEN ==========")
print(outdir / "query_type_overlap_summary.tsv")
print(outdir / "query_type_overlap_all_candidates.tsv")
print(outdir / "query_type_unmatched_candidates.tsv")
