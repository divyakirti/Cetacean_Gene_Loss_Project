import csv
from pathlib import Path

gff = Path(
    "annotations/Homo_sapiens/human_GRCh38_annotation/"
    "ncbi_dataset/data/GCF_000001405.40/genomic.gff"
)

# Coordinates in the shortlist are 0-based, half-open.
candidates = [
    ("FMO1", "chr1", 171269457, 171271688),
    ("ELOVL3", "chr10", 102280373, 102281367),
    ("MGST2", "chr4", 139697603, 139698557),
    ("TGM5", "chr15", 43140147, 43141088),
    ("CCDC129", "chr7", 31601861, 31602786),
    ("PPP3R2", "chr9", 101558498, 101559370),
    ("NQO1", "chr16", 69756105, 69757948),
    ("FABP12", "chr8", 81616969, 81618328),
    ("LYPD5", "chr19", 43861915, 43862704),
    ("CCDC129", "chr7", 31478162, 31478852),
]

chrom_map = {
    "chr1": "NC_000001.11", "chr2": "NC_000002.12",
    "chr3": "NC_000003.12", "chr4": "NC_000004.12",
    "chr5": "NC_000005.10", "chr6": "NC_000006.12",
    "chr7": "NC_000007.14", "chr8": "NC_000008.11",
    "chr9": "NC_000009.12", "chr10": "NC_000010.11",
    "chr11": "NC_000011.10", "chr12": "NC_000012.12",
    "chr13": "NC_000013.11", "chr14": "NC_000014.9",
    "chr15": "NC_000015.10", "chr16": "NC_000016.10",
    "chr17": "NC_000017.11", "chr18": "NC_000018.10",
    "chr19": "NC_000019.10", "chr20": "NC_000020.11",
    "chr21": "NC_000021.9", "chr22": "NC_000022.11",
    "chrX": "NC_000023.11", "chrY": "NC_000024.10",
    "chrM": "NC_012920.1",
}

def attrs(s):
    d = {}
    for item in s.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
    return d

def overlap(start0, end0, start1, end1):
    # Convert GFF [start1,end1] to BED [start1-1,end1].
    return start0 < end1 and end0 > start1 - 1

out = Path("shortlisted_candidate_all_feature_overlaps.tsv")
with out.open("w", newline="") as fh:
    fields = [
        "target_gene", "chrom", "candidate_start", "candidate_end",
        "candidate_length", "feature_type", "feature_start", "feature_end",
        "strand", "feature_name", "gene", "product", "overlap_bp"
    ]
    w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
    w.writeheader()

    with gff.open() as gf:
        for line in gf:
            if not line or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                continue
            seqid, source, typ, ss, ee, score, strand, phase, atext = f
            start1, end1 = int(ss), int(ee)
            a = attrs(atext)

            for target, chrom, start0, end0 in candidates:
                if seqid != chrom_map[chrom]:
                    continue
                if not overlap(start0, end0, start1, end1):
                    continue

                # Exclude generic low-level alignment records from this
                # first feature-context report.
                if typ in {"match", "cDNA_match", "EST_match"}:
                    continue

                ov = max(0, min(end0, end1) - max(start0, start1 - 1))
                w.writerow({
                    "target_gene": target,
                    "chrom": chrom,
                    "candidate_start": start0,
                    "candidate_end": end0,
                    "candidate_length": end0 - start0,
                    "feature_type": typ,
                    "feature_start": start1,
                    "feature_end": end1,
                    "strand": strand,
                    "feature_name": a.get("Name", ""),
                    "gene": a.get("gene", ""),
                    "product": a.get("product", a.get("description", "")),
                    "overlap_bp": ov,
                })

print(f"Saved all-feature overlap report: {out}")
