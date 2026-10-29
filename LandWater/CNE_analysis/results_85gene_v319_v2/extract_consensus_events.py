#!/usr/bin/env python3

from pathlib import Path
from html.parser import HTMLParser
from collections import Counter, defaultdict
import csv
import re

ROOT = Path("cetacean_gene_loss_results")
OUT = Path("CNE_analysis/results_85gene_v319_v2")
OUT.mkdir(parents=True, exist_ok=True)

EXPECTED_COLUMNS = [
    "species_key",
    "event_key",
    "event_type",
    "pre_msa_level",
    "post_msa_level",
    "loss_support_event",
    "msa_explicit_conflict",
    "multiref_agreement",
    "ancestral_reference_support",
    "flank_identity",
    "clade_purity",
    "mrca",
    "reason",
]


class TableParser(HTMLParser):
    """Extract HTML table rows while preserving cell text."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.rows = []
        self.row = None
        self.cell = None
        self.cell_tag = None
        self.in_table = False
        self.table_depth = 0

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.table_depth += 1
            self.in_table = True
        elif self.in_table and tag == "tr":
            self._finish_row()
            self.row = []
        elif self.in_table and tag in ("th", "td"):
            if self.row is None:
                self.row = []
            self.cell = []
            self.cell_tag = tag
        elif self.in_table and tag == "br" and self.cell is not None:
            self.cell.append(" ")

    def handle_data(self, data):
        if self.in_table and self.cell is not None:
            self.cell.append(data)

    def handle_endtag(self, tag):
        if self.in_table and tag in ("th", "td") and self.cell is not None:
            value = re.sub(
                r"\s+", " ", "".join(self.cell)
            ).strip()
            self.row.append(value)
            self.cell = None
            self.cell_tag = None

        elif tag == "tr" and self.in_table:
            self._finish_row()

        elif tag == "table" and self.table_depth:
            self._finish_row()
            self.table_depth -= 1
            self.in_table = self.table_depth > 0

    def _finish_row(self):
        if self.row is not None:
            if any(value.strip() for value in self.row):
                self.rows.append(self.row)
            self.row = None
        self.cell = None
        self.cell_tag = None


def read_report(path):
    parser = TableParser()
    parser.feed(path.read_text(errors="replace"))

    if not parser.rows:
        return [], "NO_TABLE_ROWS"

    # Locate the header row instead of assuming it is the first row.
    header_index = None
    headers = None

    for i, row in enumerate(parser.rows):
        normalized = [
            re.sub(r"\s+", "_", x.strip().lower())
            for x in row
        ]
        if (
            "species_key" in normalized
            and "event_key" in normalized
            and "event_type" in normalized
        ):
            header_index = i
            headers = normalized
            break

    if header_index is None:
        return [], "EXPECTED_HEADER_NOT_FOUND"

    records = []

    for row in parser.rows[header_index + 1:]:
        if not row or all(not x.strip() for x in row):
            continue

        # Skip repeated table headers if present.
        normalized_row = [
            re.sub(r"\s+", "_", x.strip().lower())
            for x in row
        ]
        if "species_key" in normalized_row and "event_key" in normalized_row:
            continue

        values = row[:len(headers)]
        values += [""] * (len(headers) - len(values))

        records.append(dict(zip(headers, values)))

    return records, "OK"


def truthy(value):
    return value.strip().lower() in {
        "true", "1", "yes", "y", "supported"
    }


def unique_values(records, field):
    values = sorted({
        r.get(field, "").strip()
        for r in records
        if r.get(field, "").strip()
    })
    return ";".join(values)


# Genes without master reports: extract consensus reports where available.
master_genes = {
    p.parent.name
    for p in ROOT.glob("*/gene_loss_master_report.html")
}

all_gene_dirs = sorted(
    p for p in ROOT.iterdir() if p.is_dir()
)

no_master_genes = [
    p.name for p in all_gene_dirs
    if p.name not in master_genes
]

all_events = []
inventory = []
gene_summary = []

for gene in no_master_genes:
    report = ROOT / gene / "msa_event_consensus_report.html"

    if not report.exists():
        inventory.append({
            "gene": gene,
            "report_path": str(report),
            "report_status": "MISSING",
            "event_rows_extracted": 0,
            "unique_event_keys": 0,
            "notes": "No master report or consensus report found",
        })
        gene_summary.append({
            "gene": gene,
            "consensus_report_status": "MISSING",
            "event_rows": 0,
            "unique_event_keys": 0,
            "event_types": "",
            "loss_support_true_rows": 0,
            "explicit_conflict_true_rows": 0,
            "multiref_agreement_values": "",
            "pre_msa_levels": "",
            "post_msa_levels": "",
            "mrca_values": "",
            "reasons": "",
            "gene_level_conclusion": "NOT_ESTABLISHED",
        })
        continue

    records, status = read_report(report)

    for record in records:
        record["gene"] = gene
        record["source_report"] = str(report)
        all_events.append(record)

    inventory.append({
        "gene": gene,
        "report_path": str(report),
        "report_status": status,
        "event_rows_extracted": len(records),
        "unique_event_keys": len({
            r.get("event_key", "").strip()
            for r in records
            if r.get("event_key", "").strip()
        }),
        "notes": (
            ""
            if status == "OK"
            else "Inspect report structure before interpreting"
        ),
    })

    loss_true = sum(
        truthy(r.get("loss_support_event", ""))
        for r in records
    )
    conflict_true = sum(
        truthy(r.get("msa_explicit_conflict", ""))
        for r in records
    )

    gene_summary.append({
        "gene": gene,
        "consensus_report_status": status,
        "event_rows": len(records),
        "unique_event_keys": len({
            r.get("event_key", "").strip()
            for r in records
            if r.get("event_key", "").strip()
        }),
        "event_types": unique_values(records, "event_type"),
        "loss_support_true_rows": loss_true,
        "explicit_conflict_true_rows": conflict_true,
        "multiref_agreement_values": unique_values(
            records, "multiref_agreement"
        ),
        "pre_msa_levels": unique_values(records, "pre_msa_level"),
        "post_msa_levels": unique_values(records, "post_msa_level"),
        "mrca_values": unique_values(records, "mrca"),
        "reasons": unique_values(records, "reason"),
        # Event-level evidence alone does not establish gene-level loss.
        "gene_level_conclusion": "NOT_ESTABLISHED",
    })


def write_tsv(path, rows, columns):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


# Preserve the original report terminology and values.
event_columns = [
    "gene",
    *EXPECTED_COLUMNS,
    "source_report",
]

write_tsv(
    OUT / "consensus_event_summary.tsv",
    all_events,
    event_columns,
)

write_tsv(
    OUT / "consensus_report_inventory.tsv",
    inventory,
    [
        "gene",
        "report_path",
        "report_status",
        "event_rows_extracted",
        "unique_event_keys",
        "notes",
    ],
)

write_tsv(
    OUT / "consensus_gene_summary.tsv",
    gene_summary,
    [
        "gene",
        "consensus_report_status",
        "event_rows",
        "unique_event_keys",
        "event_types",
        "loss_support_true_rows",
        "explicit_conflict_true_rows",
        "multiref_agreement_values",
        "pre_msa_levels",
        "post_msa_levels",
        "mrca_values",
        "reasons",
        "gene_level_conclusion",
    ],
)

# Create a transparent event-type count table.
type_counts = Counter(
    (
        r.get("gene", ""),
        r.get("event_type", "").strip() or "UNSPECIFIED",
    )
    for r in all_events
)

write_tsv(
    OUT / "consensus_event_type_counts.tsv",
    [
        {"gene": gene, "event_type": event_type, "row_count": count}
        for (gene, event_type), count in sorted(type_counts.items())
    ],
    ["gene", "event_type", "row_count"],
)

# Record extraction provenance.
manifest = OUT / "consensus_extraction_manifest.txt"
with manifest.open("w", encoding="utf-8") as handle:
    handle.write("v3.19 consensus-report extraction\n")
    handle.write(f"Input root: {ROOT.resolve()}\n")
    handle.write(f"Output directory: {OUT.resolve()}\n")
    handle.write(f"Gene directories: {len(all_gene_dirs)}\n")
    handle.write(f"Master-report genes: {len(master_genes)}\n")
    handle.write(f"Genes without master reports: {len(no_master_genes)}\n")
    handle.write(f"Event rows extracted: {len(all_events)}\n")
    handle.write(
        "Interpretation rule: consensus events alone do not establish "
        "gene-level loss.\n"
    )

print("\n=== EXTRACTION SUMMARY ===")
print(f"Gene directories: {len(all_gene_dirs)}")
print(f"Genes with master reports: {len(master_genes)}")
print(f"Genes without master reports: {len(no_master_genes)}")
print(f"Genes with consensus reports: "
      f"{sum(x['report_status'] == 'OK' for x in inventory)}")
print(f"Genes missing consensus reports: "
      f"{sum(x['report_status'] == 'MISSING' for x in inventory)}")
print(f"Genes with unrecognized report structure: "
      f"{sum(x['report_status'] != 'OK' and x['report_status'] != 'MISSING' for x in inventory)}")
print(f"Event rows extracted: {len(all_events)}")
print("\nOutputs:")
for name in [
    "consensus_event_summary.tsv",
    "consensus_gene_summary.tsv",
    "consensus_event_type_counts.tsv",
    "consensus_report_inventory.tsv",
    "consensus_extraction_manifest.txt",
]:
    print(f"  {OUT / name}")
