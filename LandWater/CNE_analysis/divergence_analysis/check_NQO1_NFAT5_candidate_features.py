from pathlib import Path
import csv

BASE = Path("annotations")
OUT = Path("NQO1_candidate_feature_overlap.tsv")

# Coordinates are 1-based inclusive.
candidates = {
    "Homo_sapiens": ("NC_000016.10", 69646323, 69647891),
    "Orcinus_orca": ("NC_064578.1", 17158402, 17159621),
    "Eschrichtius_robustus": ("NC_090842.1", 17849441, 17850661),
    "Bos_taurus_hit1": ("NC_037345.1", 36731851, 36732159),
    "Bos_taurus_hit2": ("NC_037345.1", 36732443, 36733031),
    "Hippopotamus_amphibius": ("NC_080201.1", 17164559, 17165751),
}

gffs = {
    "Homo_sapiens": BASE / "Homo_sapiens/human_GRCh38_annotation/ncbi_dataset/data/GCF_000001405.40/genomic.gff",
    "Orcinus_orca": BASE / "Orcinus_orca/ncbi_dataset/data/GCF_937001465.1/genomic.gff",
    "Eschrichtius_robustus": BASE / "Eschrichtius_robustus/ncbi_dataset/data/GCF_028021215.1/genomic.gff",
    "Bos_taurus": BASE / "Bos_taurus/ncbi_dataset/data/GCF_002263795.3/genomic.gff",
    "Hippopotamus_amphibius": BASE / "Hippopotamus_amphibius/ncbi_dataset/data/GCF_030028045.1/genomic.gff",
}

def attrs(text):
    result = {}
    for item in text.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            result[k] = v
    return result

rows = []

for label, (seqid, start, end) in candidates.items():
    species = label.split("_hit")[0] if "_hit" in label else label
    gff = gffs[species]

    if not gff.exists():
        print(f"WARNING: missing annotation: {gff}")
        continue

    with gff.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[0] != seqid:
                continue

            feature = fields[2]
            fs, fe = int(fields[3]), int(fields[4])

            if fs > end or fe < start:
                continue

            a = attrs(fields[8])
            overlap = min(end, fe) - max(start, fs) + 1

            # Retain gene, transcript, exon, CDS and UTR features.
            if feature not in {"gene", "mRNA", "transcript", "exon", "CDS",
                               "five_prime_UTR", "three_prime_UTR"}:
                continue

            rows.append({
                "candidate": label,
                "seqid": seqid,
                "candidate_start": start,
                "candidate_end": end,
                "feature": feature,
                "feature_start": fs,
                "feature_end": fe,
                "overlap_bp": overlap,
                "strand": fields[6],
                "gene": a.get("gene", a.get("Name", "")),
                "gene_id": a.get("GeneID", a.get("gene_id", "")),
                "feature_id": a.get("ID", ""),
                "parent": a.get("Parent", ""),
                "product": a.get("product", a.get("description", "")),
            })

columns = [
    "candidate", "seqid", "candidate_start", "candidate_end",
    "feature", "feature_start", "feature_end", "overlap_bp",
    "strand", "gene", "gene_id", "feature_id", "parent", "product"
]

with OUT.open("w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

print(f"Saved: {OUT}")
print(f"Overlapping annotation features: {len(rows)}")
print("\n===== SUMMARY BY CANDIDATE AND FEATURE TYPE =====")
for label in candidates:
    subset = [r for r in rows if r["candidate"] == label]
    print(f"\n{label}:")
    if not subset:
        print("  No overlapping gene/transcript/exon/CDS/UTR features found.")
    else:
        for r in subset:
            print(
                f"  {r['feature']}: {r['feature_start']}-{r['feature_end']} "
                f"overlap={r['overlap_bp']} bp strand={r['strand']} "
                f"gene={r['gene']} ID={r['feature_id']} Parent={r['parent']}"
            )
