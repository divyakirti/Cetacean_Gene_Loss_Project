import csv
from collections import defaultdict

INPUT = "ACSM3_remaining_candidates_feature_audit.tsv"
GFF = (
    "annotations/Homo_sapiens/human_GRCh38_annotation/"
    "ncbi_dataset/data/GCF_000001405.40/genomic.gff"
)
OUTPUT = "ACSM3_remaining_candidates_feature_audit_v2.tsv"

# Recover distinct candidates from the previous audit.
candidates = {}
with open(INPUT) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for r in reader:
        key = (
            r["gene"], r["chrom"], int(r["start"]),
            int(r["end"]), int(r["region_length"])
        )
        candidates[key] = {
            "gene": key[0], "chrom": key[1],
            "start": key[2], "end": key[3], "region_length": key[4]
        }

wanted = {
    "gene", "pseudogene", "exon", "CDS", "mRNA", "transcript",
    "lnc_RNA", "ncRNA", "rRNA", "tRNA", "enhancer",
    "regulatory_region", "transcriptional_cis_regulatory_region",
    "biological_region", "promoter", "silencer"
}

features = defaultdict(list)

with open(GFF) as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) != 9 or p[2] not in wanted:
            continue
        if p[0] != "NC_000016.10":
            continue
        try:
            s, e = int(p[3]), int(p[4])
        except ValueError:
            continue

        features[p[0]].append({
            "start": s, "end": e, "type": p[2],
            "strand": p[6], "attributes": p[8]
        })

fields = [
    "gene", "chrom", "start", "end", "region_length",
    "annotation_feature", "feature_start", "feature_end",
    "overlap_bp", "strand", "feature_attributes"
]

with open(OUTPUT, "w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
    writer.writeheader()

    for c in sorted(candidates.values(), key=lambda x: x["start"]):
        # BED 0-based half-open -> GFF 1-based inclusive.
        cs, ce = c["start"] + 1, c["end"]

        for ft in features["NC_000016.10"]:
            overlap = min(ce, ft["end"]) - max(cs, ft["start"]) + 1
            if overlap <= 0:
                continue
            writer.writerow({
                **c,
                "annotation_feature": ft["type"],
                "feature_start": ft["start"],
                "feature_end": ft["end"],
                "overlap_bp": overlap,
                "strand": ft["strand"],
                "feature_attributes": ft["attributes"]
            })

print(f"Distinct candidates: {len(candidates)}")
print(f"Features loaded on NC_000016.10: {len(features['NC_000016.10'])}")
print(f"Output written: {OUTPUT}")
