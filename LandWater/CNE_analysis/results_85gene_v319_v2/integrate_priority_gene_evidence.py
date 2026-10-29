from pathlib import Path
import pandas as pd

ROOT = Path(".")
OUT = ROOT / "priority_gene_integration"
OUT.mkdir(exist_ok=True)

shortlist_file = ROOT / "high_priority_recurrent_events.tsv"
coverage_file = ROOT / "high_priority_gene_coverage.tsv"
event_key_file = ROOT / "consensus_event_key_diagnostics.tsv"
species_file = ROOT / "consensus_event_summary.tsv"

required = [shortlist_file, coverage_file, event_key_file, species_file]
for path in required:
    if not path.exists():
        raise FileNotFoundError(f"Required input missing: {path}")

short = pd.read_csv(shortlist_file, sep="\t", dtype={"gene": str})
coverage = pd.read_csv(coverage_file, sep="\t", dtype={"gene": str})
event_keys = pd.read_csv(event_key_file, sep="\t", dtype={"gene": str})
species = pd.read_csv(species_file, sep="\t", dtype={"gene": str})

# Normalize identifiers but preserve the original event descriptions.
for df in (short, coverage, event_keys, species):
    df["gene"] = df["gene"].astype(str).str.strip()
    df["event_key"] = (
        df["event_key"].astype(str).str.strip()
        if "event_key" in df.columns else None
    )

# ------------------------------------------------------------
# 1. Gene-level integration overview.
# This summarizes candidate events; it does NOT infer gene loss.
# ------------------------------------------------------------
rows = []

for gene, group in short.groupby("gene", sort=True):
    cov = coverage.loc[coverage["gene"] == gene]

    event_types = sorted(set(
        t.strip()
        for value in group["event_types"].dropna()
        for t in str(value).split(";")
        if t.strip()
    ))

    mrcas = sorted(set(
        t.strip()
        for value in group["mrca_values"].dropna()
        for t in str(value).split(";")
        if t.strip()
    ))

    tiers = sorted(set(
        t.strip()
        for value in group["post_msa_levels"].dropna()
        for t in str(value).split(";")
        if t.strip()
    ))

    rows.append({
        "gene": gene,
        "priority_event_count": len(group),
        "priority_event_keys": " || ".join(group["event_key"].astype(str)),
        "event_types": "; ".join(event_types),
        "maximum_species_count": pd.to_numeric(
            group["species_count"], errors="coerce"
        ).max(),
        "minimum_support_fraction": pd.to_numeric(
            group["support_fraction"], errors="coerce"
        ).min(),
        "maximum_explicit_conflict_rows": pd.to_numeric(
            group["explicit_conflict_true_rows"], errors="coerce"
        ).max(),
        "reported_mrcas": "; ".join(mrcas),
        "reported_post_msa_tiers": "; ".join(tiers),
        "any_event_has_E3_or_E4": group["has_E3_or_E4"].astype(str)
            .str.lower().isin(["true", "1"]).any(),
        "all_events_include_Cetacea_MRCA": group[
            "mrca_includes_Cetacea"
        ].astype(str).str.lower().isin(["true", "1"]).all(),
        "master_report_status": (
            cov["master_report_status"].iloc[0]
            if not cov.empty else "NOT_IN_COVERAGE_TABLE"
        ),
        "consensus_report_status": (
            cov["consensus_report_status"].iloc[0]
            if not cov.empty else "NOT_IN_COVERAGE_TABLE"
        ),
        "provisional_interpretation":
            "EVENT_EVIDENCE_REQUIRES_GENE_LEVEL_REVIEW",
        "gene_loss_conclusion":
            "NOT_ASSIGNED_BY_EVENT_SHORTLIST",
        "recommended_next_step":
            "Review species distribution, intact outgroups, conflicts, "
            "and independent gene-level evidence"
    })

gene_overview = pd.DataFrame(rows)
gene_overview.to_csv(
    OUT / "priority_gene_evidence_integration.tsv",
    sep="\t", index=False
)

# ------------------------------------------------------------
# 2. Preserve species-level evidence for shortlisted event keys.
# The species table is filtered using exact gene + event_key matches.
# ------------------------------------------------------------
short_pairs = short[["gene", "event_key"]].drop_duplicates()

species_evidence = species.merge(
    short_pairs,
    on=["gene", "event_key"],
    how="inner",
    validate="many_to_one"
)

# Add event-level shortlist metrics without discarding species-level flags.
metrics = [
    "species_count", "support_fraction",
    "explicit_conflict_true_rows", "has_E3_or_E4",
    "mrca_includes_Cetacea", "species", "reasons"
]
metrics = [c for c in metrics if c in short.columns]

short_metrics = short[
    ["gene", "event_key"] + metrics
].drop_duplicates(["gene", "event_key"])

species_evidence = species_evidence.merge(
    short_metrics,
    on=["gene", "event_key"],
    how="left",
    suffixes=("_species", "_event")
)

species_evidence.to_csv(
    OUT / "priority_event_species_evidence.tsv",
    sep="\t", index=False
)

# ------------------------------------------------------------
# 3. Explicit review checklist. No automatic loss classification.
# ------------------------------------------------------------
notes = gene_overview[[
    "gene", "priority_event_count", "priority_event_keys",
    "event_types", "maximum_species_count",
    "minimum_support_fraction", "maximum_explicit_conflict_rows",
    "reported_mrcas", "master_report_status",
    "consensus_report_status"
]].copy()

notes["review_question_1"] = (
    "Do species-level calls represent the same orthologous disruption?"
)
notes["review_question_2"] = (
    "Are intact outgroups and alternative assemblies consistent with the call?"
)
notes["review_question_3"] = (
    "Are explicit conflicts, alignment ambiguity, and assembly quality resolved?"
)
notes["review_question_4"] = (
    "Does the phylogenetic distribution support a stem loss or a later event?"
)
notes["review_question_5"] = (
    "Is there independent gene-level evidence for loss of function?"
)
notes["review_status"] = "PENDING_MANUAL_EVIDENCE_REVIEW"
notes["final_gene_loss_call"] = "UNRESOLVED"

notes.to_csv(
    OUT / "priority_gene_review_notes.tsv",
    sep="\t", index=False
)

print("Integration completed.")
print(f"Genes integrated: {len(gene_overview)}")
print(f"Shortlisted event keys: {len(short_pairs)}")
print(f"Species-level evidence rows retained: {len(species_evidence)}")
print(f"\nOutput directory: {OUT.resolve()}")

print("\nGene overview:")
print(gene_overview[
    ["gene", "priority_event_count", "maximum_species_count",
     "minimum_support_fraction", "maximum_explicit_conflict_rows"]
].to_string(index=False))

print("\nCreated:")
for path in sorted(OUT.glob("*.tsv")):
    print(f"  {path.name}: {sum(1 for _ in path.open()) - 1} rows")
