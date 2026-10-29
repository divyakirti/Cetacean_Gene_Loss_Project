#!/usr/bin/env python3
import csv
import re
from collections import defaultdict
from pathlib import Path

CANDIDATES = Path(
    "../results_35gene_phastCons/cne_candidates_unique.tsv"
)
GFF = Path(
    "annotations/Homo_sapiens/human_GRCh38_annotation/"
    "ncbi_dataset/data/GCF_000001405.40/genomic.gff"
)
OUT = Path("human_cne_annotation_overlap_audit.tsv")

# GRCh38 RefSeq chromosome accessions
CHROM_MAP = {
    f"chr{i}": f"NC_{i:06d}.{version}"
    for i, version in {
        1:11, 2:12, 3:12, 4:12, 5:10, 6:12, 7:14,
        8:11, 9:12, 10:11, 11:10, 12:12, 13:11,
        14:9, 15:10, 16:10, 17:11, 18:10, 19:10,
        20:11, 21:9, 22:11
    }.items()
}
CHROM_MAP.update({
    "chrX": "NC_000023.11",
    "chrY": "NC_000024.10",
    "chrM": "NC_012920.1",
})

def parse_attrs(s):
    attrs = {}
    for item in s.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k] = v
    return attrs

def merge_intervals(intervals):
    """Merge overlapping/adjacent 1-based inclusive intervals."""
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = []
    a, b = intervals[0]
    for c, d in intervals[1:]:
        if c <= b + 1:
            b = max(b, d)
        else:
            merged.append((a, b))
            a, b = c, d
    merged.append((a, b))
    return merged

def overlap_bp(start, end, intervals):
    total = 0
    for a, b in merge_intervals(intervals):
        total += max(0, min(end, b) - max(start, a) + 1)
    return total

def feature_gene(attrs):
    # Prefer the gene name recorded directly on the feature.
    if attrs.get("gene"):
        return attrs["gene"]
    # Otherwise recover gene names from Parent where possible.
    return attrs.get("Name", attrs.get("gene_id", ""))

# Read candidates and convert chromosome names to GFF accessions.
candidates = []
with CANDIDATES.open() as f:
    reader = csv.DictReader(f, delimiter="\t")
    required = {"gene", "chrom", "start", "end"}
    if not required.issubset(reader.fieldnames or []):
        raise SystemExit(f"Missing candidate columns: {required}")

    for row in reader:
        chrom = CHROM_MAP.get(row["chrom"], row["chrom"])
        candidates.append({
            **row,
            "_gff_chrom": chrom,
            "_start": int(row["start"]) + 1,
            "_end": int(row["end"]),
        })

# Index candidates by chromosome so we don't compare every GFF feature
# with every candidate.
by_chrom = defaultdict(list)
for i, c in enumerate(candidates):
    by_chrom[c["_gff_chrom"]].append(i)

# Store only feature intervals that overlap candidate intervals.
features = defaultdict(lambda: defaultdict(list))
genes = defaultdict(set)
matched_candidates = set()

with GFF.open() as f:
    for line in f:
        if not line or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            continue

        chrom, _, feature, s, e, _, _, _, attr_text = fields
        if chrom not in by_chrom:
            continue
        if feature not in {"gene", "exon", "CDS"}:
            continue

        start, end = int(s), int(e)
        attrs = parse_attrs(attr_text)
        gene_name = feature_gene(attrs)

        for i in by_chrom[chrom]:
            c = candidates[i]
            if start > c["_end"] or end < c["_start"]:
                continue

            matched_candidates.add(i)
            if feature == "gene":
                if gene_name:
                    genes[i].add(gene_name)
            else:
                # Coordinates are deduplicated/merged later, across isoforms.
                features[i][feature].append((start, end))

# Write the summary report.
columns = [
    "gene", "chrom", "start", "end", "region_length",
    "annotated_gene_names", "gene_overlap",
    "exon_union_bp", "exon_overlap_pct",
    "CDS_union_bp", "CDS_overlap_pct",
    "exon_nonCDS_bp", "nonexonic_bp", "classification",
    "annotation_status",
]

with OUT.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t")
    writer.writeheader()

    for i, c in enumerate(candidates):
        start, end = c["_start"], c["_end"]
        length = int(c["end"]) - int(c["start"])

        exon_intervals = merge_intervals(features[i]["exon"])
        cds_intervals = merge_intervals(features[i]["CDS"])

        exon_bp = overlap_bp(start, end, exon_intervals)
        cds_bp = overlap_bp(start, end, cds_intervals)

        # Exonic bases not overlapping CDS, using interval subtraction.
        exon_non_cds = 0
        for a, b in exon_intervals:
            left, right = max(start, a), min(end, b)
            if left <= right:
                exon_non_cds += right - left + 1
        # Exon/CDS overlap is subtracted only once from the exon union.
        exon_non_cds = max(0, exon_bp - cds_bp)

        gene_names = sorted(genes[i])
        has_gene = bool(gene_names)
        has_exon = exon_bp > 0
        has_cds = cds_bp > 0

        if i not in matched_candidates:
            classification = "NO_OVERLAPPING_ANNOTATED_FEATURE"
            status = "CHECK_CHROMOSOME_MAPPING_OR_ANNOTATION"
        elif has_cds:
            classification = "CDS_OVERLAP"
            status = "ANNOTATED"
        elif has_exon:
            classification = "OTHER_EXON_OVERLAP"
            status = "ANNOTATED"
        elif has_gene:
            classification = "INTRAGENIC_NONEXONIC"
            status = "ANNOTATED"
        else:
            classification = "INTERGENIC_OR_UNANNOTATED"
            status = "ANNOTATED_FEATURES_CHECKED"

        writer.writerow({
            "gene": c["gene"],
            "chrom": c["chrom"],
            "start": c["start"],
            "end": c["end"],
            "region_length": length,
            "annotated_gene_names": ",".join(gene_names),
            "gene_overlap": "yes" if has_gene else "no",
            "exon_union_bp": exon_bp,
            "exon_overlap_pct": round(100 * exon_bp / length, 2),
            "CDS_union_bp": cds_bp,
            "CDS_overlap_pct": round(100 * cds_bp / length, 2),
            "exon_nonCDS_bp": exon_non_cds,
            "nonexonic_bp": max(0, length - exon_bp),
            "classification": classification,
            "annotation_status": status,
        })

print(f"Candidates processed: {len(candidates)}")
print(f"Candidates with overlapping gene/exon/CDS feature: {len(matched_candidates)}")
print(f"Report: {OUT}")
