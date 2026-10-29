#!/usr/bin/env python3

from pathlib import Path
from collections import defaultdict, Counter
import csv

BASE = Path("CNE_analysis/results_85gene_v319_v2")
INPUT = BASE / "consensus_event_summary.tsv"

def is_true(value):
    return value.strip().lower() in {
        "true", "1", "yes", "y", "supported"
    }

def is_false(value):
    return value.strip().lower() in {
        "false", "0", "no", "n", "unsupported"
    }

def distinct_values(rows, field):
    return sorted({
        row.get(field, "").strip()
        for row in rows
        if row.get(field, "").strip()
    })

def join_values(rows, field):
    return ";".join(distinct_values(rows, field))

with INPUT.open(encoding="utf-8", newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

by_gene = defaultdict(list)
by_event = defaultdict(list)

for row in rows:
    gene = row["gene"].strip()
    event = row["event_key"].strip()
    by_gene[gene].append(row)

    if event:
        # Event keys are summarized within each gene.
        by_event[(gene, event)].append(row)

gene_output = []

for gene in sorted(by_gene):
    items = by_gene[gene]

    loss_true = sum(is_true(r["loss_support_event"]) for r in items)
    loss_false = sum(is_false(r["loss_support_event"]) for r in items)
    conflict_true = sum(is_true(r["msa_explicit_conflict"]) for r in items)

    event_keys = {
        r["event_key"].strip()
        for r in items
        if r["event_key"].strip()
    }

    species = {
        r["species_key"].strip()
        for r in items
        if r["species_key"].strip()
    }

    gene_output.append({
        "gene": gene,
        "event_rows": len(items),
        "unique_event_keys": len(event_keys),
        "species_represented": len(species),
        "loss_support_true_rows": loss_true,
        "loss_support_false_rows": loss_false,
        "loss_support_other_or_blank_rows":
            len(items) - loss_true - loss_false,
        "explicit_conflict_true_rows": conflict_true,
        "event_types": join_values(items, "event_type"),
        "pre_msa_levels": join_values(items, "pre_msa_level"),
        "post_msa_levels": join_values(items, "post_msa_level"),
        "multiref_agreement_values":
            join_values(items, "multiref_agreement"),
        "ancestral_reference_support_values":
            join_values(items, "ancestral_reference_support"),
        "clade_purity_values": join_values(items, "clade_purity"),
        "mrca_values": join_values(items, "mrca"),
        "gene_level_conclusion": "NOT_ESTABLISHED_BY_EVENT_COUNTS",
    })

gene_fields = list(gene_output[0].keys()) if gene_output else []

with (BASE / "consensus_event_diagnostics.tsv").open(
    "w", encoding="utf-8", newline=""
) as handle:
    writer = csv.DictWriter(
        handle, fieldnames=gene_fields, delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(gene_output)

event_output = []

for (gene, event_key), items in sorted(by_event.items()):
    species = sorted({
        r["species_key"].strip()
        for r in items
        if r["species_key"].strip()
    })

    event_output.append({
        "gene": gene,
        "event_key": event_key,
        "rows_for_event": len(items),
        "species_count": len(species),
        "species": ";".join(species),
        "event_types": join_values(items, "event_type"),
        "loss_support_true_rows":
            sum(is_true(r["loss_support_event"]) for r in items),
        "loss_support_false_rows":
            sum(is_false(r["loss_support_event"]) for r in items),
        "explicit_conflict_true_rows":
            sum(is_true(r["msa_explicit_conflict"]) for r in items),
        "pre_msa_levels": join_values(items, "pre_msa_level"),
        "post_msa_levels": join_values(items, "post_msa_level"),
        "multiref_agreement_values":
            join_values(items, "multiref_agreement"),
        "ancestral_reference_support_values":
            join_values(items, "ancestral_reference_support"),
        "flank_identity_values": join_values(items, "flank_identity"),
        "clade_purity_values": join_values(items, "clade_purity"),
        "mrca_values": join_values(items, "mrca"),
        "reasons": join_values(items, "reason"),
    })

event_fields = list(event_output[0].keys()) if event_output else []

with (BASE / "consensus_event_key_diagnostics.tsv").open(
    "w", encoding="utf-8", newline=""
) as handle:
    writer = csv.DictWriter(
        handle, fieldnames=event_fields, delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(event_output)

# Report the actual values found in the source data.
print("=== INPUT ===")
print(f"Rows read: {len(rows)}")
print(f"Genes represented: {len(by_gene)}")
print(f"Unique gene/event-key combinations: {len(by_event)}")

print("\n=== BOOLEAN VALUE AUDIT ===")
for field in ("loss_support_event", "msa_explicit_conflict"):
    counts = Counter(
        row.get(field, "").strip() or "[blank]"
        for row in rows
    )
    print(f"\n{field}")
    for value, count in sorted(counts.items()):
        print(f"  {value}: {count}")

print("\n=== MULTI-SPECIES EVENT KEYS ===")
multi = [
    row for row in event_output
    if row["species_count"] > 1
]
print(f"Event keys seen in >1 species: {len(multi)}")
print("gene\tevent_key\tspecies_count\tloss_support_true_rows\t"
      "explicit_conflict_true_rows\tmrca_values")

for row in sorted(
    multi,
    key=lambda x: (-int(x["species_count"]), x["gene"], x["event_key"])
)[:60]:
    print(
        f'{row["gene"]}\t{row["event_key"]}\t{row["species_count"]}\t'
        f'{row["loss_support_true_rows"]}\t'
        f'{row["explicit_conflict_true_rows"]}\t'
        f'{row["mrca_values"]}'
    )

print("\n=== OUTPUTS ===")
print(BASE / "consensus_event_diagnostics.tsv")
print(BASE / "consensus_event_key_diagnostics.tsv")
