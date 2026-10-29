#!/usr/bin/env python3

import csv
from pathlib import Path
from urllib.parse import unquote
from collections import defaultdict

ROOT = Path(".")
PILOT = Path(
    "LandWater/CNE_analysis/divergence_analysis/mapping_pilot_v1"
)
MASTER = PILOT / "master_mapping_audit"
OUTDIR = MASTER / "gene_context"
OUTDIR.mkdir(parents=True, exist_ok=True)

BEST_HITS = MASTER / "master_12CNE_best_hits_by_method.tsv"

GFFS = {
    "Orcinus_orca": ROOT / (
        "genomes/annotation_downloads/"
        "Orcinus_orca_GCF_937001465.1/"
        "ncbi_dataset/data/GCF_937001465.1/genomic.gff"
    ),
    "Eschrichtius_robustus": ROOT / (
        "genomes/annotation_downloads/GCF_028021215.1/genomic.gff"
    ),
    "Hippopotamus_amphibius": ROOT / (
        "genomes/annotation_downloads/GCF_030028045.1/genomic.gff"
    ),
    "Bos_taurus": ROOT / (
        "genomes/annotation_downloads/GCF_002263795.3/genomic.gff"
    ),
}

WINDOW_BP = 100_000
MAX_NEARBY_GENES = 10


def parse_attributes(text):
    """Parse GFF3 attributes into a dictionary."""
    result = {}
    for item in text.strip().split(";"):
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        result[unquote(key)] = unquote(value)
    return result


def load_gene_features(gff_path):
    """Load gene features, indexed by target contig."""
    genes_by_contig = defaultdict(list)
    total = 0

    with gff_path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue

            contig = fields[0]

            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError:
                continue

            attrs = parse_attributes(fields[8])

            gene_record = {
                "contig": contig,
                "start": start,
                "end": end,
                "strand": fields[6],
                "gene_id": attrs.get("ID", ""),
                "gene_name": (
                    attrs.get("Name")
                    or attrs.get("gene")
                    or attrs.get("gene_name")
                    or ""
                ),
                "gene_type": (
                    attrs.get("gene_biotype")
                    or attrs.get("biotype")
                    or ""
                ),
                "description": attrs.get("description", ""),
            }

            genes_by_contig[contig].append(gene_record)
            total += 1

    for contig in genes_by_contig:
        genes_by_contig[contig].sort(
            key=lambda g: (g["start"], g["end"])
        )

    print(f"  Loaded {total:,} gene features")
    print(f"  Contigs with gene features: {len(genes_by_contig):,}")

    return genes_by_contig


def distance_between(hit_start, hit_end, gene_start, gene_end):
    """
    Coordinates here are 1-based inclusive.
    Return zero for overlapping intervals; otherwise the number
    of bases separating them.
    """
    if gene_end < hit_start:
        return hit_start - gene_end
    if gene_start > hit_end:
        return gene_start - hit_end
    return 0


def main():
    if not BEST_HITS.is_file():
        raise FileNotFoundError(BEST_HITS)

    with BEST_HITS.open(newline="") as handle:
        hits = list(csv.DictReader(handle, delimiter="\t"))

    if not hits:
        raise RuntimeError("The best-hit table contains no data rows.")

    required = {
        "candidate_id", "gene", "species", "mapping_method",
        "target_contig", "target_start_0based", "target_end_0based",
        "target_strand", "MAPQ", "approx_identity_pct",
        "query_coverage_pct", "orthology_status",
    }
    missing = required - set(hits[0].keys())
    if missing:
        raise ValueError(f"Required columns missing from master table: {missing}")

    context_rows = []
    summary_rows = []

    # Load each species annotation only once.
    annotations = {}

    for species, gff_path in GFFS.items():
        print(f"\n========== {species} ==========")

        if not gff_path.is_file():
            print(f"WARNING: GFF not found: {gff_path}")
            continue

        annotations[species] = load_gene_features(gff_path)

    for hit in hits:
        species = hit["species"]
        if species not in annotations:
            continue

        contig = hit["target_contig"]
        contig_genes = annotations[species].get(contig, [])

        # PAF target coordinates are 0-based, half-open.
        # Convert to GFF-compatible 1-based inclusive coordinates.
        hit_start = int(hit["target_start_0based"]) + 1
        hit_end = int(hit["target_end_0based"])

        nearby = []

        for gene in contig_genes:
            distance = distance_between(
                hit_start, hit_end, gene["start"], gene["end"]
            )

            if distance <= WINDOW_BP:
                record = {
                    **hit,
                    "hit_start_1based": hit_start,
                    "hit_end_1based": hit_end,
                    "gene_id": gene["gene_id"],
                    "gene_name": gene["gene_name"],
                    "gene_type": gene["gene_type"],
                    "gene_description": gene["description"],
                    "gene_contig": gene["contig"],
                    "gene_start_1based": gene["start"],
                    "gene_end_1based": gene["end"],
                    "gene_strand": gene["strand"],
                    "distance_bp": distance,
                    "overlaps_gene": "YES" if distance == 0 else "NO",
                }
                nearby.append(record)

        nearby.sort(
            key=lambda r: (
                int(r["distance_bp"]),
                r["gene_start_1based"],
                r["gene_end_1based"],
            )
        )

        overlapping = [r for r in nearby if r["overlaps_gene"] == "YES"]
        nearest = nearby[:MAX_NEARBY_GENES]

        summary_rows.append({
            "candidate_id": hit["candidate_id"],
            "gene": hit["gene"],
            "species": species,
            "mapping_method": hit["mapping_method"],
            "target_contig": contig,
            "hit_start_1based": hit_start,
            "hit_end_1based": hit_end,
            "target_strand": hit["target_strand"],
            "MAPQ": hit["MAPQ"],
            "approx_identity_pct": hit["approx_identity_pct"],
            "query_coverage_pct": hit["query_coverage_pct"],
            "overlapping_gene_count_within_gene_features": len(overlapping),
            "overlapping_gene_names": ";".join(
                r["gene_name"] or r["gene_id"] for r in overlapping
            ),
            "nearest_gene_name": (
                nearest[0]["gene_name"] or nearest[0]["gene_id"]
                if nearest else ""
            ),
            "nearest_gene_id": nearest[0]["gene_id"] if nearest else "",
            "nearest_gene_distance_bp": (
                nearest[0]["distance_bp"] if nearest else ""
            ),
            "genes_within_100kb": len(nearby),
            "orthology_status": hit["orthology_status"],
        })

        # Save up to 10 nearest genes per mapped interval.
        for rank, record in enumerate(nearest, start=1):
            record["neighbour_rank"] = rank
            context_rows.append(record)

    summary_path = OUTDIR / "best_hit_gene_context_summary.tsv"
    detailed_path = OUTDIR / "best_hit_nearby_genes.tsv"

    summary_fields = list(summary_rows[0].keys()) if summary_rows else []
    detail_fields = [
        "candidate_id", "gene", "species", "mapping_method",
        "target_contig", "hit_start_1based", "hit_end_1based",
        "target_strand", "MAPQ", "approx_identity_pct",
        "query_coverage_pct", "neighbour_rank",
        "gene_name", "gene_id", "gene_type", "gene_description",
        "gene_contig", "gene_start_1based", "gene_end_1based",
        "gene_strand", "distance_bp", "overlaps_gene",
        "orthology_status",
    ]

    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=summary_fields, delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    with detailed_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=detail_fields,
            delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(context_rows)

    print("\n========== AUDIT COMPLETE ==========")
    print(f"Input best-hit rows: {len(hits)}")
    print(f"Rows with available annotations: {len(summary_rows)}")
    print(f"Summary: {summary_path}")
    print(f"Nearby genes: {detailed_path}")


if __name__ == "__main__":
    main()
