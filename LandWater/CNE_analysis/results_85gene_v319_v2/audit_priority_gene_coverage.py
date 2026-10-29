#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict
import csv

ROOT = Path("cetacean_gene_loss_results")
BASE = Path("CNE_analysis/results_85gene_v319_v2")

INPUT = BASE / "high_priority_recurrent_events.tsv"
OUTPUT = BASE / "high_priority_gene_coverage.tsv"

with INPUT.open(encoding="utf-8", newline="") as handle:
    events = list(csv.DictReader(handle, delimiter="\t"))

by_gene = defaultdict(list)

for row in events:
    by_gene[row["gene"].strip()].append(row)

output_rows = []

for gene, gene_events in sorted(by_gene.items()):
    gene_dir = ROOT / gene

    master = gene_dir / "gene_loss_master_report.html"
    consensus = gene_dir / "msa_event_consensus_report.html"

    species_counts = []
    support_fractions = []
    conflict_counts = []
    event_types = set()
    mrcas = set()
    tiers = set()

    for row in gene_events:
        try:
            species_counts.append(int(row.get("species_count", 0)))
        except (ValueError, TypeError):
            pass

        try:
            support_fractions.append(float(row.get("support_fraction", 0)))
        except (ValueError, TypeError):
            pass

        try:
            conflict_counts.append(
                int(row.get("explicit_conflict_true_rows", 0))
            )
        except (ValueError, TypeError):
            pass

        event_types.update(
            x.strip() for x in row.get("event_types", "").split(";")
            if x.strip()
        )
        mrcas.update(
            x.strip() for x in row.get("mrca_values", "").split(";")
            if x.strip()
        )
        tiers.update(
            x.strip() for x in row.get("post_msa_levels", "").split(";")
            if x.strip()
        )

    if master.exists():
        master_status = "MASTER_REPORT_AVAILABLE"
    else:
        master_status = "NO_MASTER_REPORT"

    if consensus.exists():
        consensus_status = "CONSENSUS_REPORT_AVAILABLE"
    else:
        consensus_status = "NO_CONSENSUS_REPORT"

    if master.exists():
        integration_status = "CHECK_GENE_LEVEL_INTERPRETATION"
    elif consensus.exists():
        integration_status = "EVENT_EVIDENCE_AVAILABLE_GENE_LEVEL_INTEGRATION_NEEDED"
    else:
        integration_status = "BOTH_REPORTS_MISSING"

    output_rows.append({
        "gene": gene,
        "priority_event_count": len(gene_events),
        "maximum_species_count": max(species_counts, default=0),
        "minimum_support_fraction": min(support_fractions, default=0),
        "maximum_conflict_rows": max(conflict_counts, default=0),
        "event_types": ";".join(sorted(event_types)),
        "reported_mrcas": ";".join(sorted(mrcas)),
        "reported_post_msa_tiers": ";".join(sorted(tiers)),
        "master_report_status": master_status,
        "consensus_report_status": consensus_status,
        "next_action": integration_status,
    })

fieldnames = [
    "gene",
    "priority_event_count",
    "maximum_species_count",
    "minimum_support_fraction",
    "maximum_conflict_rows",
    "event_types",
    "reported_mrcas",
    "reported_post_msa_tiers",
    "master_report_status",
    "consensus_report_status",
    "next_action",
]

with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(output_rows)

print(f"Priority events examined: {len(events)}")
print(f"Genes represented: {len(output_rows)}")
print(f"Output: {OUTPUT}")

print("\nGENE-LEVEL COVERAGE")
for row in output_rows:
    print(
        f"{row['gene']}\t"
        f"events={row['priority_event_count']}\t"
        f"master={row['master_report_status']}\t"
        f"consensus={row['consensus_report_status']}\t"
        f"action={row['next_action']}"
    )

print("\nSUMMARY")
for field in ("master_report_status", "consensus_report_status", "next_action"):
    counts = {}
    for row in output_rows:
        value = row[field]
        counts[value] = counts.get(value, 0) + 1
    print(f"\n{field}")
    for key, count in sorted(counts.items()):
        print(f"  {key}: {count}")
