#!/usr/bin/env python3
import csv
from pathlib import Path
from collections import Counter, defaultdict

BASE = Path(".")
GFF = BASE / "annotations/Homo_sapiens/human_GRCh38_annotation/ncbi_dataset/data/GCF_000001405.40/genomic.gff"

INPUTS = [
    BASE / "shortlist_intragenic_nonexonic.tsv",
    BASE / "shortlist_no_overlapping_feature.tsv",
]

def parse_attrs(s):
    out = {}
    for item in s.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out

def chrom_aliases(chrom):
    c = chrom.strip()
    aliases = {c}
    if c.startswith("chr"):
        bare = c[3:]
    else:
        bare = c
    aliases.add(bare)
    if bare.isdigit():
        aliases.add(f"NC_{int(bare):06d}.10")
        aliases.add(f"NC_{int(bare):06d}.11")
    if bare == "X":
        aliases.update(["NC_000023.10", "NC_000023.11"])
    elif bare == "Y":
        aliases.update(["NC_000024.9", "NC_000024.10"])
    elif bare in ("M", "MT"):
        aliases.update(["NC_012920.1", "chrM", "MT"])
    return aliases

def load_candidates(path):
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for i, row in enumerate(rows, 1):
        row["_source"] = path.name
        row["_id"] = f"{path.stem}:{i}"
        row["_start0"] = int(row["start"])
        row["_end0"] = int(row["end"])
        row["_aliases"] = chrom_aliases(row["chrom"])
    return rows

candidates = []
for p in INPUTS:
    if not p.exists():
        print(f"WARNING: input not found: {p}")
        continue
    candidates.extend(load_candidates(p))

if not GFF.exists():
    raise SystemExit(f"ERROR: GFF not found: {GFF}")

# Group candidates by possible chromosome accession to avoid comparing
# every candidate with every GFF record.
by_chrom = defaultdict(list)
for c in candidates:
    for alias in c["_aliases"]:
        by_chrom[alias].append(c)

hits = defaultdict(list)
seen = set()

with GFF.open() as fh:
    for line in fh:
        if not line or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            continue
        seqid, source, typ, start, end, score, strand, phase, attrstr = fields
        if typ not in {"exon", "CDS"}:
            continue
        relevant = by_chrom.get(seqid, [])
        if not relevant:
            continue

        # GFF: 1-based inclusive. Candidate: 0-based half-open.
        feat_start0 = int(start) - 1
        feat_end0 = int(end)
        attrs = parse_attrs(attrstr)
        gene = attrs.get("gene", "")
        product = attrs.get("product", "")
        transcript = attrs.get("transcript_id", attrs.get("Parent", ""))

        for c in relevant:
            if c["_start0"] < feat_end0 and feat_start0 < c["_end0"]:
                overlap = min(c["_end0"], feat_end0) - max(c["_start0"], feat_start0)
                key = (c["_id"], seqid, typ, start, end, transcript)
                if key in seen:
                    continue
                seen.add(key)
                hits[c["_id"]].append({
                    "target_gene": c.get("target_gene", c.get("gene", "")),
                    "chrom": c["chrom"],
                    "start": c["start"],
                    "end": c["end"],
                    "source_shortlist": c["_source"],
                    "feature_type": typ,
                    "feature_start": start,
                    "feature_end": end,
                    "overlap_bp": overlap,
                    "annotated_gene": gene,
                    "product": product,
                    "transcript": transcript,
                })

out = BASE / "direct_cne_exon_cds_overlap_hits.tsv"
fields = [
    "target_gene", "chrom", "start", "end", "source_shortlist",
    "feature_type", "feature_start", "feature_end", "overlap_bp",
    "annotated_gene", "product", "transcript"
]
with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader()
    for c in candidates:
        for h in hits.get(c["_id"], []):
            w.writerow(h)

summary_path = BASE / "direct_cne_exon_cds_overlap_summary.tsv"
with summary_path.open("w", newline="") as f:
    fields2 = [
        "candidate_id", "target_gene", "chrom", "start", "end", "length_bp",
        "source_shortlist", "exon_overlap", "CDS_overlap",
        "number_of_exon_CDS_features", "overlapping_annotation_genes"
    ]
    w = csv.DictWriter(f, fieldnames=fields2, delimiter="\t")
    w.writeheader()
    for c in candidates:
        hs = hits.get(c["_id"], [])
        genes = sorted({h["annotated_gene"] for h in hs if h["annotated_gene"]})
        w.writerow({
            "candidate_id": c["_id"],
            "target_gene": c.get("target_gene", c.get("gene", "")),
            "chrom": c["chrom"],
            "start": c["start"],
            "end": c["end"],
            "length_bp": c["_end0"] - c["_start0"],
            "source_shortlist": c["_source"],
            "exon_overlap": "YES" if any(h["feature_type"] == "exon" for h in hs) else "NO",
            "CDS_overlap": "YES" if any(h["feature_type"] == "CDS" for h in hs) else "NO",
            "number_of_exon_CDS_features": len(hs),
            "overlapping_annotation_genes": ",".join(genes),
        })

counts = Counter()
for c in candidates:
    hs = hits.get(c["_id"], [])
    has_exon = any(h["feature_type"] == "exon" for h in hs)
    has_cds = any(h["feature_type"] == "CDS" for h in hs)
    counts[("EXON_OVERLAP" if has_exon else "NO_EXON_OVERLAP")] += 1
    counts[("CDS_OVERLAP" if has_cds else "NO_CDS_OVERLAP")] += 1

print(f"Candidates checked: {len(candidates)}")
print(f"Candidates with any exon overlap: {sum(1 for c in candidates if any(h['feature_type']=='exon' for h in hits.get(c['_id'], [])))}")
print(f"Candidates with any CDS overlap: {sum(1 for c in candidates if any(h['feature_type']=='CDS' for h in hits.get(c['_id'], [])))}")
print(f"Feature-level overlap table: {out}")
print(f"Per-candidate summary: {summary_path}")
