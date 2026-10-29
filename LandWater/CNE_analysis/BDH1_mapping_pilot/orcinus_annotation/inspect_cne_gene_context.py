from Bio import SeqIO
from pathlib import Path

gbff = Path(
    "BDH1_mapping_pilot/orcinus_annotation/extracted/"
    "ncbi_dataset/data/GCA_937001465.1/genomic.gbff"
)

regions = {
    "CNE1_CNE2_chr10": ("OW443370.1", 17715000, 17740000),
    "CNE3_CNE4_CNE5_chr3": ("OW443362.1", 184970000, 184990000),
}

print("region\tcontig\tfeature\tstart\tend\tstrand\tgene\tproduct\tlocus_tag")

for record in SeqIO.parse(str(gbff), "genbank"):
    for region_name, (target, left, right) in regions.items():
        if record.id != target and record.name != target:
            continue

        for feature in record.features:
            if feature.type not in {"gene", "mRNA", "CDS"}:
                continue

            start = int(feature.location.start) + 1
            end = int(feature.location.end)

            if end < left - 100000 or start > right + 100000:
                continue

            q = feature.qualifiers
            gene = ",".join(q.get("gene", [""]))
            product = ",".join(q.get("product", [""]))
            locus = ",".join(q.get("locus_tag", [""]))
            strand = feature.location.strand

            print(
                f"{region_name}\t{record.id}\t{feature.type}\t"
                f"{start}\t{end}\t{strand}\t{gene}\t{product}\t{locus}"
            )
