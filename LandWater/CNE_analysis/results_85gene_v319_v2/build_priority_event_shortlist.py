#!/usr/bin/env python3

from pathlib import Path
import csv

BASE = Path("CNE_analysis/results_85gene_v319_v2")

SOURCE = BASE / "consensus_event_key_diagnostics.tsv"
OUTPUT = BASE / "high_priority_recurrent_events.tsv"

# Candidate disruptive event classes.
DISRUPTIVE_TYPES = {
    "candidate_frameshift_deletion",
    "candidate_frameshift_insertion",
    "candidate_large_frameshift_insertion",
    "premature_stop",
    "frameshift_induced_stop",
    "probable_exon_deletion",
    "potential_splice_donor_disruption",
    "potential_splice_acceptor_disruption",
    "compensating_frameshift_damage",
}

MIN_SPECIES = 12
MIN_SUPPORT_FRACTION = 0.80
MAX_CONFLICTS = 1

def number(row, field):
    try:
        return int(float(row.get(field, "") or 0))
    except (ValueError, TypeError):
        return 0

def values(row, field):
    return {
        x.strip()
        for x in row.get(field, "").split(";")
        if x.strip()
    }

with SOURCE.open(encoding="utf-8", newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

selected = []

for row in rows:
    species_count = number(row, "species_count")
    supported = number(row, "loss_support_true_rows")
    conflicts = number(row, "explicit_conflict_true_rows")

    event_types = values(row, "event_types")
    tiers = values(row, "post_msa_levels")
    mrca = values(row, "mrca_values")

    if species_count < MIN_SPECIES:
        continue

    if not event_types.intersection(DISRUPTIVE_TYPES):
        continue

    if supported / species_count < MIN_SUPPORT_FRACTION:
        continue

    if conflicts > MAX_CONFLICTS:
        continue

    result = dict(row)
    result["support_fraction"] = f"{supported / species_count:.3f}"
    result["has_E3_or_E4"] = str(
        bool(tiers.intersection({"E3_VALIDATED", "E4_REPLICATED"}))
    )
    result["mrca_includes_Cetacea"] = str("Cetacea" in mrca)

    selected.append(result)

selected.sort(
    key=lambda r: (
        r["mrca_includes_Cetacea"] == "True",
        r["has_E3_or_E4"] == "True",
        float(r["support_fraction"]),
        int(r["species_count"]),
    ),
    reverse=True,
)

extra = [
    "support_fraction",
    "has_E3_or_E4",
    "mrca_includes_Cetacea",
]

fieldnames = list(rows[0].keys()) + extra if rows else []

with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=fieldnames,
        delimiter="\t",
        extrasaction="ignore",
    )
    writer.writeheader()
    writer.writerows(selected)

print(f"Event keys examined: {len(rows)}")
print(f"Events passing shortlist criteria: {len(selected)}")
print(f"Output: {OUTPUT}")

print("\nTOP 25 CANDIDATES")
for row in selected[:25]:
    print(
        f"{row['gene']}\t"
        f"{row['event_key']}\t"
        f"species={row['species_count']}\t"
        f"support={row['support_fraction']}\t"
        f"conflicts={row['explicit_conflict_true_rows']}\t"
        f"MRCA={row['mrca_values']}\t"
        f"E3/E4={row['has_E3_or_E4']}"
    )
