#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import Counter, defaultdict

BASE = Path("divergence_analysis/mapping_pilot_v1")
MANIFEST = BASE / "pilot12_region_manifest.tsv"

ORIGINAL_DIR = BASE / "mappings"
SENSITIVE_DIR = (
    BASE / "missing_cne_diagnostic" / "sensitive_mapping"
)

OUTDIR = BASE / "master_mapping_audit"
OUTDIR.mkdir(parents=True, exist_ok=True)

# Load and validate the human CNE manifest.
with MANIFEST.open(newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    manifest_fields = reader.fieldnames
    manifest_rows = list(reader)

if not manifest_fields or not manifest_rows:
    raise SystemExit(f"ERROR: Empty or invalid manifest: {MANIFEST}")

manifest = {r["candidate_id"]: r for r in manifest_rows}

if len(manifest) != 12:
    raise SystemExit(
        f"Expected 12 unique candidates; found {len(manifest)}"
    )

# These eight candidates were mapped using CNE-only queries.
sensitive_candidates = {
    "CNE00001", "CNE00192", "CNE00327", "CNE00488",
    "CNE00578", "CNE00607", "CNE00818", "CNE01082",
}

records = []
file_audit = []

def parse_paf_directory(directory, method, expected_candidates=None):
    if not directory.exists():
        print(f"WARNING: Directory not found: {directory}")
        return

    paf_files = sorted(directory.glob("*.paf"))

    for paf in paf_files:
        species = paf.stem
        line_count = 0
        parsed_count = 0

        with paf.open() as handle:
            for line_number, line in enumerate(handle, 1):
                if not line.strip():
                    continue

                line_count += 1
                f = line.rstrip("\n").split("\t")

                if len(f) < 12:
                    print(f"WARNING: Malformed PAF: {paf}:{line_number}")
                    continue

                # PAF names may be CNE00001 or CNE00001|ACSM3.
                candidate_id = f[0].split("|", 1)[0]

                if candidate_id not in manifest:
                    continue

                if (
                    expected_candidates is not None
                    and candidate_id not in expected_candidates
                ):
                    continue

                qlen = int(f[1])
                qstart = int(f[2])
                qend = int(f[3])
                tname = f[5]
                tlen = int(f[6])
                tstart = int(f[7])
                tend = int(f[8])
                matches = int(f[9])
                block = int(f[10])
                mapq = int(f[11])

                coverage = (
                    100 * (qend - qstart) / qlen if qlen else 0
                )
                identity = 100 * matches / block if block else 0

                m = manifest[candidate_id]

                records.append({
                    "candidate_id": candidate_id,
                    "gene": m["gene"],
                    "species": species,
                    "mapping_method": method,
                    "query_name": f[0],
                    "query_length": qlen,
                    "query_start_0based": qstart,
                    "query_end_0based": qend,
                    "query_coverage_pct": round(coverage, 3),
                    "approx_identity_pct": round(identity, 3),
                    "paf_matches": matches,
                    "paf_block_length": block,
                    "MAPQ": mapq,
                    "target_contig": tname,
                    "target_length": tlen,
                    "target_start_0based": tstart,
                    "target_end_0based": tend,
                    "target_strand": f[4],
                    "human_chrom_accession": m["chrom_accession"],
                    "human_candidate_start_1based": m["candidate_start"],
                    "human_candidate_end_1based": m["candidate_end"],
                    "human_candidate_length": m["candidate_length"],
                    "human_query_length_manifest": m["query_length"],
                    "orthology_status": "NOT_YET_VALIDATED",
                })
                parsed_count += 1

        file_audit.append({
            "paf_file": str(paf),
            "mapping_method": method,
            "species": species,
            "nonempty_lines": line_count,
            "parsed_candidate_hits": parsed_count,
            "file_size_bytes": paf.stat().st_size,
        })

# Original flanked-query results.
parse_paf_directory(
    ORIGINAL_DIR,
    "original_flanked_query",
)

# Sensitive CNE-only results. Restrict these to the eight intended candidates.
parse_paf_directory(
    SENSITIVE_DIR,
    "sensitive_CNE_only",
    expected_candidates=sensitive_candidates,
)

if not records:
    raise SystemExit("ERROR: No PAF alignments were parsed.")

fields = [
    "candidate_id", "gene", "species", "mapping_method",
    "query_name", "query_length", "query_start_0based",
    "query_end_0based", "query_coverage_pct",
    "approx_identity_pct", "paf_matches", "paf_block_length",
    "MAPQ", "target_contig", "target_length",
    "target_start_0based", "target_end_0based", "target_strand",
    "human_chrom_accession", "human_candidate_start_1based",
    "human_candidate_end_1based", "human_candidate_length",
    "human_query_length_manifest", "orthology_status",
]

# Keep every reported alignment in the full master table.
records.sort(key=lambda r: (
    r["candidate_id"],
    r["species"],
    r["mapping_method"],
    -r["MAPQ"],
    -r["query_coverage_pct"],
    -r["approx_identity_pct"],
))

all_path = OUTDIR / "master_12CNE_all_hits.tsv"

with all_path.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(records)

# Also produce a compact best-hit table, ranked within each
# candidate + species + mapping method. This keeps methods separate.
groups = defaultdict(list)

for r in records:
    groups[
        (r["candidate_id"], r["species"], r["mapping_method"])
    ].append(r)

best_records = []

for key, hits in groups.items():
    hits.sort(key=lambda r: (
        -r["MAPQ"],
        -r["query_coverage_pct"],
        -r["approx_identity_pct"],
    ))
    best_records.append(hits[0])

best_records.sort(key=lambda r: (
    r["candidate_id"], r["species"], r["mapping_method"]
))

best_path = OUTDIR / "master_12CNE_best_hits_by_method.tsv"

with best_path.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(best_records)

# Write an inventory of the input PAF files.
audit_path = OUTDIR / "paf_input_audit.tsv"

with audit_path.open("w", newline="") as handle:
    audit_fields = [
        "paf_file", "mapping_method", "species",
        "nonempty_lines", "parsed_candidate_hits", "file_size_bytes",
    ]
    writer = csv.DictWriter(
        handle, fieldnames=audit_fields, delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(file_audit)

# Count whether each candidate/species pair has any reported hit
# in either mapping approach. This does not establish orthology.
species_names = sorted({
    r["species"] for r in records
})

presence = Counter(
    (r["candidate_id"], r["species"]) for r in records
)

coverage_path = OUTDIR / "candidate_species_mapping_coverage.tsv"

with coverage_path.open("w", newline="") as handle:
    coverage_fields = [
        "candidate_id", "gene", "species",
        "n_reported_alignments", "has_reported_hit",
    ]
    writer = csv.DictWriter(
        handle, fieldnames=coverage_fields, delimiter="\t"
    )
    writer.writeheader()

    for cid, m in manifest.items():
        for species in species_names:
            n = presence[(cid, species)]
            writer.writerow({
                "candidate_id": cid,
                "gene": m["gene"],
                "species": species,
                "n_reported_alignments": n,
                "has_reported_hit": "YES" if n else "NO",
            })

print("Master mapping audit created.")
print("Total alignments:", len(records))
print("Best hits by candidate/species/method:", len(best_records))
print("All hits:", all_path)
print("Best hits:", best_path)
print("Input audit:", audit_path)
print("Candidate/species coverage:", coverage_path)
