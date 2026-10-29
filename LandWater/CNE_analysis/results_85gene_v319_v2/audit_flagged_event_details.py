from pathlib import Path
import pandas as pd

root = Path("results_85gene_v319_v2")
integration = root / "priority_gene_integration"
outdir = root / "flagged_event_adjudication"
outdir.mkdir(parents=True, exist_ok=True)

input_file = integration / "priority_event_species_evidence.tsv"
summary_file = integration / "flagged_events_species_level_summary_corrected.tsv"

for path in [input_file, summary_file]:
    if not path.exists():
        raise FileNotFoundError(f"Required input not found: {path}")

df = pd.read_csv(input_file, sep="\t", dtype=str).fillna("")
summary = pd.read_csv(summary_file, sep="\t", dtype=str).fillna("")

required_summary = {"gene", "event_type"}
required_evidence = {"gene", "event_key", "event_type", "species_key"}

if not required_summary.issubset(summary.columns):
    raise ValueError(
        f"Summary is missing columns: {required_summary - set(summary.columns)}"
    )

if not required_evidence.issubset(df.columns):
    raise ValueError(
        f"Evidence is missing columns: {required_evidence - set(df.columns)}"
    )

# Normalize Boolean evidence fields.
for col in ["loss_support_event", "msa_explicit_conflict"]:
    if col in df.columns:
        df[col] = df[col].str.strip().str.lower().map(
            {"true": True, "false": False}
        )

# Match exact event keys where the summary provides them.
# Otherwise, recover event keys from the original conflict audit.
key_columns = {"gene", "event_key"}
if key_columns.issubset(summary.columns):
    flagged_keys = set(zip(summary["gene"], summary["event_key"]))
    selected = df[
        df.apply(lambda r: (r["gene"], r["event_key"]) in flagged_keys, axis=1)
    ].copy()
else:
    # A gene + event_type match can select additional events of the same type.
    # Recover the exact keys from the existing conflict-audit table.
    conflict_file = integration / "priority_event_conflict_audit.tsv"

    if not conflict_file.exists():
        raise ValueError(
            "The corrected summary has no event_key column, and "
            f"the conflict audit was not found at {conflict_file}"
        )

    conflict = pd.read_csv(conflict_file, sep="\t", dtype=str).fillna("")
    if not {"gene", "event_key"}.issubset(conflict.columns):
        raise ValueError(
            "Conflict audit must contain gene and event_key columns. "
            "Inspect its header before proceeding."
        )

    # Restrict to the gene/event types flagged in the corrected summary.
    flagged_pairs = set(zip(summary["gene"], summary["event_type"]))
    relevant = conflict[
        conflict.apply(
            lambda r: (r["gene"], r.get("event_type", "")) in flagged_pairs,
            axis=1
        )
    ]

    # If event_type is not present in the conflict audit, use gene/event keys
    # only for genes represented by flagged rows; report counts for verification.
    if relevant.empty and "event_type" not in conflict.columns:
        flagged_genes = set(summary["gene"])
        relevant = conflict[conflict["gene"].isin(flagged_genes)]

    flagged_keys = set(zip(relevant["gene"], relevant["event_key"]))
    selected = df[
        df.apply(lambda r: (r["gene"], r["event_key"]) in flagged_keys, axis=1)
    ].copy()

# Retain one row per species-level record and the original evidence details.
detail_cols = [
    "gene", "event_key", "event_type", "species_key",
    "loss_support_event", "msa_explicit_conflict",
    "pre_msa_level", "post_msa_level",
    "multiref_agreement", "ancestral_reference_support",
    "flank_identity", "clade_purity", "mrca", "reason",
    "source_report"
]
detail_cols = [c for c in detail_cols if c in selected.columns]

details = selected[detail_cols].sort_values(
    ["gene", "event_key", "species_key"]
)
details.to_csv(
    outdir / "flagged_event_species_evidence.tsv",
    sep="\t", index=False
)

rows = []
for (gene, event_key), g in selected.groupby(
    ["gene", "event_key"], dropna=False
):
    support = g["loss_support_event"] if "loss_support_event" in g else pd.Series(
        pd.NA, index=g.index
    )
    conflict_flag = g["msa_explicit_conflict"] if "msa_explicit_conflict" in g else pd.Series(
        pd.NA, index=g.index
    )

    rows.append({
        "gene": gene,
        "event_key": event_key,
        "event_type": g["event_type"].iloc[0],
        "species_rows": len(g),
        "unique_species": g["species_key"].replace("", pd.NA).nunique(),
        "support_true_rows": int(support.eq(True).sum()),
        "support_false_rows": int(support.eq(False).sum()),
        "conflict_true_rows": int(conflict_flag.eq(True).sum()),
        "non_supporting_species": "; ".join(sorted(
            g.loc[support.eq(False), "species_key"].replace("", pd.NA).dropna().unique()
        )),
        "conflicting_species": "; ".join(sorted(
            g.loc[conflict_flag.eq(True), "species_key"].replace("", pd.NA).dropna().unique()
        )),
        "post_msa_levels": "; ".join(sorted(
            x for x in g.get("post_msa_level", pd.Series(dtype=str)).unique() if x
        )),
        "mrca_values": "; ".join(sorted(
            x for x in g.get("mrca", pd.Series(dtype=str)).unique() if x
        )),
        "reasons": " || ".join(sorted(
            x for x in g.get("reason", pd.Series(dtype=str)).unique() if x
        ))
    })

event_summary = pd.DataFrame(rows)

if not event_summary.empty:
    event_summary = event_summary.sort_values(["gene", "event_key"])

event_summary.to_csv(
    outdir / "flagged_event_summary.tsv",
    sep="\t", index=False
)

print("Species-level records:", len(details))
print("Distinct gene/event keys:", len(event_summary))
print("Events with explicit conflicts:",
      int(event_summary["conflict_true_rows"].gt(0).sum()))
print("Events with non-supporting records:",
      int(event_summary["support_false_rows"].gt(0).sum()))
print("\nOutput directory:", outdir)

print("\nEvent summary:")
if not event_summary.empty:
    print(event_summary[
        [
            "gene", "event_type", "species_rows", "support_true_rows",
            "support_false_rows", "conflict_true_rows",
            "non_supporting_species", "conflicting_species"
        ]
    ].to_string(index=False))
