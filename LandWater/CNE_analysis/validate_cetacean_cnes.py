#!/usr/bin/env python3
"""
Conservative 12-CNE comparative validation pipeline.

Purpose
-------
1. Validate human CNE coordinates against a human genome FASTA and GFF3.
2. Extract exact human CNE sequences plus flanking query sequences.
3. Map both query types to target genomes with minimap2.
4. Assess target hits using mapping quality, coverage, CNE/flank locus consistency,
   and conserved nearby gene symbols.
5. Classify each candidate/species as HIGH_CONFIDENCE, PROVISIONAL, or UNRESOLVED.
6. Extract target CNE sequences only for HIGH_CONFIDENCE intervals.
7. Align each candidate's human + accepted target sequences with MAFFT.
8. Calculate human-versus-target divergence over aligned A/C/G/T columns only.

Important
---------
- This script does NOT interpret failure to map as biological loss.
- Synteny checks based on exact gene symbols are conservative but imperfect.
- High-confidence calls should still be reviewed in the output tables/alignments.
- Requires minimap2, samtools, MAFFT, and Python 3.9+.
- No Python third-party packages are required.

Run from the project root, for example:
python validate_cetacean_cnes.py \
  --manifest LandWater/CNE_analysis/divergence_analysis/mapping_pilot_v1/pilot12_region_manifest.tsv \
  --human-fasta /path/to/GRCh38_genomic.fna \
  --human-gff /path/to/GRCh38_genomic.gff \
  --threads 8

By default, the four target FASTA/GFF paths are set to the project paths described
in the working notes. Override with --targets-tsv if your paths differ.

Targets TSV columns:
species<TAB>fasta<TAB>gff
Orcinus_orca<TAB>/path/to/orca.fna<TAB>/path/to/orca.gff
Eschrichtius_robustus<TAB>/path/to/gray_whale.fna<TAB>/path/to/gray_whale.gff
Hippopotamus_amphibius<TAB>/path/to/hippo.fna<TAB>/path/to/hippo.gff
Bos_taurus<TAB>/path/to/cattle.fna<TAB>/path/to/cattle.gff
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

DNA = set("ACGT")
DEFAULT_TARGETS = {
    "Orcinus_orca": (
        "genomes/fasta/ncbi_dataset/data/GCF_937001465.1/"
        "GCF_937001465.1_mOrcOrc1.1_genomic.fna",
        "genomes/annotation_downloads/Orcinus_orca_GCF_937001465.1/"
        "ncbi_dataset/data/GCF_937001465.1/genomic.gff",
    ),
    "Eschrichtius_robustus": (
        "genomes/fasta/ncbi_dataset/data/GCF_028021215.1/"
        "GCF_028021215.1_mEscRob2.pri_genomic.fna",
        "genomes/annotation_downloads/GCF_028021215.1/genomic.gff",
    ),
    "Hippopotamus_amphibius": (
        "genomes/fasta/ncbi_dataset/data/GCF_030028045.1/"
        "GCF_030028045.1_mHipAmp2.hap2_genomic.fna",
        "genomes/annotation_downloads/GCF_030028045.1/genomic.gff",
    ),
    "Bos_taurus": (
        "genomes/fasta/ncbi_dataset/data/GCF_002263795.3/"
        "GCF_002263795.3_ARS-UCD2.0_genomic.fna",
        "genomes/annotation_downloads/GCF_002263795.3/genomic.gff",
    ),
}

# Flexible manifest-column aliases. The script reports the detected columns.
ALIASES = {
    "id": [
        "cne_id", "candidate_id", "cne", "region_id", "id"
    ],
    "gene": [
        "gene", "gene_symbol", "associated_gene", "human_gene", "symbol"
    ],
    "chrom": [
        "human_chrom_accession", "chromosome_accession",
        "chrom_accession", "chrom", "seqid",
        "human_chrom", "chromosome"
    ],
    "start": [
        "human_candidate_start_1based", "human_start_1based",
        "candidate_start", "query_start",
        "start_1based", "start", "cne_start"
    ],
    "end": [
        "human_candidate_end_1based", "human_end_1based",
        "candidate_end", "query_end",
        "end_1based", "end", "cne_end"
    ],
    "length": [
        "human_candidate_length", "cne_length", "length_bp",
        "length", "cne_length_bp"
    ],
}


def say(message):
    print(message, flush=True)


def norm_key(value):
    return re.sub(r"[^a-z0-9]", "", value.lower())


def find_column(fieldnames, role):
    norm_map = {norm_key(name): name for name in fieldnames}
    for alias in ALIASES[role]:
        found = norm_map.get(norm_key(alias))
        if found:
            return found
    return None


def read_tsv(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"No header found in TSV: {path}")
        return reader.fieldnames, list(reader)


def parse_gff_attributes(text):
    attrs = {}
    for item in text.strip().split(";"):
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        attrs[unquote(key)] = unquote(value)
    return attrs


def load_gene_features(gff_path):
    genes_by_contig = defaultdict(list)
    if not Path(gff_path).is_file():
        raise FileNotFoundError(f"GFF not found: {gff_path}")
    count = 0
    with Path(gff_path).open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError:
                continue
            attrs = parse_gff_attributes(fields[8])
            name = (
                attrs.get("Name") or attrs.get("gene")
                or attrs.get("gene_name") or attrs.get("gene_synonym") or ""
            )
            # Prefer a gene symbol/name over a generated gene ID for synteny.
            gene = {
                "contig": fields[0],
                "start": start,
                "end": end,
                "strand": fields[6],
                "id": attrs.get("ID", ""),
                "name": name,
                "biotype": attrs.get("gene_biotype", attrs.get("biotype", "")),
                "description": attrs.get("description", ""),
            }
            genes_by_contig[fields[0]].append(gene)
            count += 1
    for contig in genes_by_contig:
        genes_by_contig[contig].sort(key=lambda x: (x["start"], x["end"]))
    say(f"  Loaded {count:,} gene features from {gff_path}")
    return genes_by_contig


def require_tool(name):
    path = shutil.which(name)
    if not path:
        raise RuntimeError(
            f"Required executable '{name}' was not found on PATH. "
            f"Activate the correct conda environment or install {name}."
        )
    return path


def run_command(command, stdout_path=None):
    say("+ " + " ".join(map(str, command)))
    if stdout_path:
        with Path(stdout_path).open("w") as out:
            subprocess.run(command, check=True, stdout=out)
    else:
        subprocess.run(command, check=True)


def ensure_fai(fasta):
    fai = Path(str(fasta) + ".fai")
    if not fai.exists():
        say(f"Creating FASTA index: {fai}")
        run_command([require_tool("samtools"), "faidx", str(fasta)])
    return fai


def read_fai(fasta):
    fai = ensure_fai(fasta)
    lengths = {}
    with fai.open() as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                lengths[parts[0]] = int(parts[1])
    return lengths


def faidx_extract(fasta, contig, start_1, end_1):
    """Extract a 1-based inclusive region with samtools faidx."""
    if start_1 < 1 or end_1 < start_1:
        raise ValueError(f"Invalid extraction coordinates: {contig}:{start_1}-{end_1}")
    region = f"{contig}:{start_1}-{end_1}"
    proc = subprocess.run(
        [require_tool("samtools"), "faidx", str(fasta), region],
        check=True, text=True, stdout=subprocess.PIPE
    )
    seq_lines = []
    for line in proc.stdout.splitlines():
        if line.startswith(">"):
            continue
        seq_lines.append(line.strip())
    seq = "".join(seq_lines).upper()
    expected = end_1 - start_1 + 1
    if len(seq) != expected:
        raise RuntimeError(
            f"FASTA extraction length mismatch for {region}: "
            f"expected {expected}, got {len(seq)}. Check accession/coordinates."
        )
    return seq


def write_fasta(path, records):
    with Path(path).open("w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i:i + 80] + "\n")


def read_fasta(path):
    records = {}
    name = None
    seq = []
    with Path(path).open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(seq).upper()
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)
    if name is not None:
        records[name] = "".join(seq).upper()
    return records


def reverse_complement(seq):
    return seq.translate(str.maketrans(
        "ACGTNacgtn", "TGCANtgcan"
    ))[::-1].upper()


def load_manifest(path):
    fields, rows = read_tsv(path)
    cols = {role: find_column(fields, role) for role in ALIASES}
    missing = [role for role, col in cols.items() if role != "length" and not col]
    if missing:
        raise ValueError(
            "Could not identify required manifest columns: "
            + ", ".join(missing)
            + f"\nAvailable columns: {fields}\n"
            "Edit ALIASES near the top of the script to match your manifest."
        )

    normalized = []
    for line_num, row in enumerate(rows, start=2):
        try:
            start = int(row[cols["start"]])
            end = int(row[cols["end"]])
        except (TypeError, ValueError):
            raise ValueError(
                f"Invalid coordinates at manifest line {line_num}: {row}"
            )
        declared_length = None
        if cols["length"] and row.get(cols["length"], "").strip():
            try:
                declared_length = int(float(row[cols["length"]]))
            except ValueError:
                declared_length = None
        normalized.append({
            "candidate_id": row[cols["id"]].strip(),
            "gene": row[cols["gene"]].strip(),
            "chrom": row[cols["chrom"]].strip(),
            "start": start,
            "end": end,
            "declared_length": declared_length,
            "manifest_line": line_num,
        })
    return normalized, cols


def validate_and_extract_human(candidates, human_fasta, human_gff,
                               outdir, flank_bp):
    fai_lengths = read_fai(human_fasta)
    human_genes = load_gene_features(human_gff)
    cne_records, flank_records = [], []
    validation_rows = []
    human_neighbour_rows = []

    for c in candidates:
        chrom, start, end = c["chrom"], c["start"], c["end"]
        calculated_length = end - start + 1
        errors = []

        if start < 1 or end < start:
            errors.append("INVALID_COORDINATES")
        if c["declared_length"] is not None and c["declared_length"] != calculated_length:
            errors.append("DECLARED_LENGTH_MISMATCH")
        if chrom not in fai_lengths:
            errors.append("CHROM_NOT_IN_HUMAN_FASTA")
        elif end > fai_lengths[chrom]:
            errors.append("END_EXCEEDS_CHROM_LENGTH")
        if chrom not in human_genes:
            errors.append("CHROM_NOT_IN_HUMAN_GFF")

        seq = ""
        flank_seq = ""
        if not any(e in errors for e in (
            "INVALID_COORDINATES", "CHROM_NOT_IN_HUMAN_FASTA",
            "END_EXCEEDS_CHROM_LENGTH"
        )):
            seq = faidx_extract(human_fasta, chrom, start, end)
            left = max(1, start - flank_bp)
            right = min(fai_lengths[chrom], end + flank_bp)
            flank_seq = faidx_extract(human_fasta, chrom, left, right)

            if len(seq) != calculated_length:
                errors.append("EXTRACTED_LENGTH_MISMATCH")
            if not seq or not set(seq) <= set("ACGTN"):
                errors.append("UNEXPECTED_SEQUENCE_SYMBOLS")

        validation_rows.append({
            "candidate_id": c["candidate_id"],
            "gene": c["gene"],
            "chrom": chrom,
            "start_1based": start,
            "end_1based": end,
            "calculated_length": calculated_length,
            "declared_length": (
                c["declared_length"] if c["declared_length"] is not None else ""
            ),
            "human_fasta_contig_length": fai_lengths.get(chrom, ""),
            "cne_sequence_extracted": "YES" if seq else "NO",
            "validation_status": "PASS" if not errors else "CHECK",
            "validation_notes": ";".join(errors) if errors else "OK",
        })

        if seq:
            cne_records.append((c["candidate_id"], seq))
            flank_records.append((c["candidate_id"] + "__FLANKED", flank_seq))

        for g in human_genes.get(chrom, []):
            distance = interval_distance(start, end, g["start"], g["end"])
            if distance <= 100_000:
                human_neighbour_rows.append({
                    "candidate_id": c["candidate_id"],
                    "candidate_gene": c["gene"],
                    "human_chrom": chrom,
                    "cne_start_1based": start,
                    "cne_end_1based": end,
                    "gene_name": g["name"],
                    "gene_id": g["id"],
                    "gene_start_1based": g["start"],
                    "gene_end_1based": g["end"],
                    "gene_strand": g["strand"],
                    "distance_bp": distance,
                    "overlaps_cne": "YES" if distance == 0 else "NO",
                    "gene_description": g["description"],
                })

    write_tsv(outdir / "human_coordinate_validation.tsv", validation_rows)
    write_tsv(outdir / "human_nearby_genes.tsv", human_neighbour_rows)
    write_fasta(outdir / "human_cne_queries.fa", cne_records)
    write_fasta(outdir / "human_flanked_queries.fa", flank_records)
    return cne_records, flank_records, human_neighbour_rows, validation_rows


def interval_distance(start, end, other_start, other_end):
    if other_end < start:
        return start - other_end
    if other_start > end:
        return other_start - end
    return 0


def write_tsv(path, rows, fieldnames=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t",
            extrasaction="ignore"
        )
        if fieldnames:
            writer.writeheader()
            writer.writerows(rows)


def load_targets(targets_tsv, root):
    if targets_tsv:
        fields, rows = read_tsv(targets_tsv)
        norm = {norm_key(f): f for f in fields}
        required = ("species", "fasta", "gff")
        for name in required:
            if norm_key(name) not in norm:
                raise ValueError(
                    f"Targets TSV must contain columns: {required}; got {fields}"
                )
        result = {}
        for row in rows:
            species = row[norm[norm_key("species")]].strip()
            fasta = Path(row[norm[norm_key("fasta")]].strip())
            gff = Path(row[norm[norm_key("gff")]].strip())
            result[species] = (fasta, gff)
        return result

    return {
        species: (root / fasta, root / gff)
        for species, (fasta, gff) in DEFAULT_TARGETS.items()
    }


def map_queries(combined_query_fasta, targets, outdir, threads, preset):
    minimap2 = require_tool("minimap2")
    paf_paths = {}
    for species, (fasta, gff) in targets.items():
        if not fasta.is_file():
            say(f"WARNING: target FASTA missing for {species}: {fasta}")
            continue
        if not gff.is_file():
            say(f"WARNING: target GFF missing for {species}: {gff}")
            continue
        paf = outdir / "paf" / f"{species}.paf"
        paf.parent.mkdir(parents=True, exist_ok=True)
        command = [
            minimap2, "-x", preset, "-c", "--cs=long",
            "-N", "20", "-t", str(threads),
            str(fasta), str(combined_query_fasta)
        ]
        run_command(command, paf)
        paf_paths[species] = paf
    return paf_paths


def parse_paf(path):
    """Return PAF records with mandatory fields and optional tags."""
    rows = []
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            tags = {}
            for tag in f[12:]:
                parts = tag.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]
            qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
            tlen, ts, te = int(f[6]), int(f[7]), int(f[8])
            rows.append({
                "query": f[0],
                "query_length": qlen,
                "query_start": qs,
                "query_end": qe,
                "strand": f[4],
                "target_contig": f[5],
                "target_length": tlen,
                "target_start": ts,
                "target_end": te,
                "matches": int(f[9]),
                "block_length": int(f[10]),
                "mapq": int(f[11]),
                "tags": tags,
                "query_coverage_pct": 100.0 * (qe - qs) / qlen if qlen else 0.0,
                "approx_identity_pct": 100.0 * int(f[9]) / int(f[10]) if int(f[10]) else 0.0,
                "paf_line": line.rstrip("\n"),
            })
    return rows


def gene_symbols_near(genes_by_contig, contig, start_1, end_1, window):
    results = []
    for g in genes_by_contig.get(contig, []):
        dist = interval_distance(start_1, end_1, g["start"], g["end"])
        if dist <= window:
            symbol = g["name"].strip()
            if symbol:
                results.append({
                    "symbol": symbol,
                    "distance": dist,
                    "start": g["start"],
                    "end": g["end"],
                    "strand": g["strand"],
                    "gene_id": g["id"],
                    "description": g["description"],
                })
    results.sort(key=lambda x: (x["distance"], x["start"]))
    return results


def hit_row(hit, candidate_id, species, query_type):
    return {
        "candidate_id": candidate_id,
        "species": species,
        "query_type": query_type,
        "query_name": hit["query"],
        "query_length": hit["query_length"],
        "query_start_0based": hit["query_start"],
        "query_end_0based": hit["query_end"],
        "query_coverage_pct": round(hit["query_coverage_pct"], 3),
        "approx_identity_pct": round(hit["approx_identity_pct"], 3),
        "paf_matches": hit["matches"],
        "paf_block_length": hit["block_length"],
        "MAPQ": hit["mapq"],
        "target_contig": hit["target_contig"],
        "target_length": hit["target_length"],
        "target_start_0based": hit["target_start"],
        "target_end_0based": hit["target_end"],
        "target_strand": hit["strand"],
    }


def analyse_target_hits(candidates, human_neighbours, paf_paths, targets,
                        cne_records, flank_records, outdir,
                        flank_bp, min_mapq, min_cne_coverage,
                        min_flank_coverage, synteny_window):
    cne_lengths = {name: len(seq) for name, seq in cne_records}
    flank_lengths = {name.removesuffix("__FLANKED"): len(seq)
                     for name, seq in flank_records}

    # Expected human neighbourhood symbols by candidate, ignoring unnamed genes.
    human_symbols = defaultdict(set)
    for row in human_neighbours:
        symbol = row["gene_name"].strip()
        if symbol:
            human_symbols[row["candidate_id"]].add(symbol)

    # Queries are mapped in one combined FASTA: candidate ID for CNE, ID__FLANKED for flank.
    all_hits = []
    paf_by_species = {}
    for species, paf in paf_paths.items():
        parsed = parse_paf(paf)
        paf_by_species[species] = parsed
        for h in parsed:
            if h["query"].endswith("__FLANKED"):
                cid, qtype = h["query"][:-len("__FLANKED")], "FLANKED"
            else:
                cid, qtype = h["query"], "CNE"
            if cid not in cne_lengths:
                continue
            all_hits.append(hit_row(h, cid, species, qtype))

    write_tsv(outdir / "all_mapping_hits.tsv", all_hits)

    summary = []
    target_context_rows = []
    accepted_loci = defaultdict(dict)

    for candidate in candidates:
        cid = candidate["candidate_id"]
        human_expected = human_symbols.get(cid, set())

        for species in targets:
            if species not in paf_by_species:
                summary.append({
                    "candidate_id": cid, "gene": candidate["gene"],
                    "species": species, "status": "UNRESOLVED",
                    "reason": "MAPPING_OR_ANNOTATION_INPUT_MISSING",
                })
                continue

            hits = paf_by_species[species]
            cne_hits = [h for h in hits if h["query"] == cid]
            flank_hits = [h for h in hits if h["query"] == cid + "__FLANKED"]

            # Rank hits by MAPQ, query coverage, then approximate identity.
            cne_hits.sort(
                key=lambda h: (h["mapq"], h["query_coverage_pct"],
                               h["approx_identity_pct"], h["matches"]),
                reverse=True
            )
            flank_hits.sort(
                key=lambda h: (h["mapq"], h["query_coverage_pct"],
                               h["approx_identity_pct"], h["matches"]),
                reverse=True
            )

            best_cne = cne_hits[0] if cne_hits else None
            best_flank = flank_hits[0] if flank_hits else None

            # Candidate CNE hit should be at/near a mapped flanked locus.
            consistent_pairs = []
            for ch in cne_hits:
                for fh in flank_hits:
                    if ch["target_contig"] != fh["target_contig"]:
                        continue
                    # The target interval for the flanked alignment may include indels,
                    # so use a generous bounded interval-overlap check, not exact boundaries.
                    pad = max(1000, flank_bp)
                    overlap = not (
                        ch["target_end"] < fh["target_start"] - pad
                        or ch["target_start"] > fh["target_end"] + pad
                    )
                    if overlap:
                        consistent_pairs.append((ch, fh))
            consistent_pairs.sort(
                key=lambda pair: (
                    pair[0]["mapq"] + pair[1]["mapq"],
                    pair[0]["query_coverage_pct"] + pair[1]["query_coverage_pct"],
                    pair[0]["approx_identity_pct"] + pair[1]["approx_identity_pct"],
                ),
                reverse=True
            )

            chosen_cne = consistent_pairs[0][0] if consistent_pairs else best_cne
            chosen_flank = consistent_pairs[0][1] if consistent_pairs else best_flank

            if chosen_cne:
                contig = chosen_cne["target_contig"]
                # CNE-only PAF interval: 0-based half-open -> GFF 1-based inclusive.
                cstart, cend = chosen_cne["target_start"] + 1, chosen_cne["target_end"]
                context = gene_symbols_near(
                    targets_gene_cache[species], contig, cstart, cend,
                    synteny_window
                )
            else:
                contig, cstart, cend, context = "", "", "", []

            target_symbols = {x["symbol"] for x in context}
            shared_symbols = sorted(human_expected & target_symbols)
            nearest = context[0] if context else None
            context_match_count = len(shared_symbols)

            reasons = []
            if not chosen_cne:
                reasons.append("NO_CNE_ALIGNMENT")
            else:
                if chosen_cne["mapq"] < min_mapq:
                    reasons.append("LOW_CNE_MAPQ")
                if chosen_cne["query_coverage_pct"] < min_cne_coverage:
                    reasons.append("LOW_CNE_COVERAGE")

            if not chosen_flank:
                reasons.append("NO_FLANK_ALIGNMENT")
            else:
                if chosen_flank["mapq"] < min_mapq:
                    reasons.append("LOW_FLANK_MAPQ")
                if chosen_flank["query_coverage_pct"] < min_flank_coverage:
                    reasons.append("LOW_FLANK_COVERAGE")

            if not consistent_pairs:
                reasons.append("CNE_FLANK_LOCUS_NOT_CONFIRMED")
            if context_match_count == 0:
                reasons.append("NO_SHARED_NEARBY_GENE_SYMBOLS")
            elif context_match_count == 1:
                reasons.append("ONLY_ONE_SHARED_NEARBY_GENE_SYMBOL")

            # Conservative classification:
            # require both CNE and flank hits, good coverage/MAPQ, their loci consistent,
            # and at least two exact gene-symbol matches within the neighbourhood.
            strong = (
                chosen_cne is not None
                and chosen_flank is not None
                and chosen_cne["mapq"] >= min_mapq
                and chosen_flank["mapq"] >= min_mapq
                and chosen_cne["query_coverage_pct"] >= min_cne_coverage
                and chosen_flank["query_coverage_pct"] >= min_flank_coverage
                and bool(consistent_pairs)
                and context_match_count >= 2
            )

            if strong:
                status = "HIGH_CONFIDENCE"
                reason = "CNE_AND_FLANK_ALIGNMENTS_CONSISTENT; >=2_SHARED_NEARBY_GENE_SYMBOLS"
                # Store sequence extraction interval from CNE-only PAF.
                accepted_loci[cid][species] = {
                    "contig": chosen_cne["target_contig"],
                    "start_1based": chosen_cne["target_start"] + 1,
                    "end_1based": chosen_cne["target_end"],
                    "strand": chosen_cne["strand"],
                    "mapq": chosen_cne["mapq"],
                    "coverage_pct": chosen_cne["query_coverage_pct"],
                    "identity_pct": chosen_cne["approx_identity_pct"],
                    "shared_symbols": ";".join(shared_symbols),
                }
            elif chosen_cne and chosen_flank and consistent_pairs and (
                chosen_cne["mapq"] >= min_mapq
                and chosen_cne["query_coverage_pct"] >= min_cne_coverage
            ):
                status = "PROVISIONAL"
                reason = ";".join(reasons) if reasons else "SYNTENY_SUPPORT_INSUFFICIENT"
            else:
                status = "UNRESOLVED"
                reason = ";".join(reasons) if reasons else "INSUFFICIENT_EVIDENCE"

            summary.append({
                "candidate_id": cid,
                "gene": candidate["gene"],
                "species": species,
                "status": status,
                "reason": reason,
                "human_nearby_gene_symbols": ";".join(sorted(human_expected)),
                "shared_nearby_gene_symbols": ";".join(shared_symbols),
                "shared_gene_symbol_count": context_match_count,
                "cne_best_contig": best_cne["target_contig"] if best_cne else "",
                "cne_best_start_0based": best_cne["target_start"] if best_cne else "",
                "cne_best_end_0based": best_cne["target_end"] if best_cne else "",
                "cne_best_MAPQ": best_cne["mapq"] if best_cne else "",
                "cne_best_coverage_pct": round(best_cne["query_coverage_pct"], 3) if best_cne else "",
                "cne_best_identity_pct": round(best_cne["approx_identity_pct"], 3) if best_cne else "",
                "flank_best_contig": best_flank["target_contig"] if best_flank else "",
                "flank_best_start_0based": best_flank["target_start"] if best_flank else "",
                "flank_best_end_0based": best_flank["target_end"] if best_flank else "",
                "flank_best_MAPQ": best_flank["mapq"] if best_flank else "",
                "flank_best_coverage_pct": round(best_flank["query_coverage_pct"], 3) if best_flank else "",
                "chosen_cne_contig": contig,
                "chosen_cne_start_1based": cstart,
                "chosen_cne_end_1based": cend,
                "nearest_target_gene": nearest["symbol"] if nearest else "",
                "nearest_target_gene_distance_bp": nearest["distance"] if nearest else "",
            })

            for rank, item in enumerate(context[:20], start=1):
                target_context_rows.append({
                    "candidate_id": cid,
                    "gene": candidate["gene"],
                    "species": species,
                    "hit_contig": contig,
                    "hit_start_1based": cstart,
                    "hit_end_1based": cend,
                    "neighbour_rank": rank,
                    "target_gene_symbol": item["symbol"],
                    "target_gene_id": item["gene_id"],
                    "target_gene_start_1based": item["start"],
                    "target_gene_end_1based": item["end"],
                    "target_gene_strand": item["strand"],
                    "distance_bp": item["distance"],
                    "description": item["description"],
                    "matches_human_neighbourhood": "YES" if item["symbol"] in human_expected else "NO",
                })

    write_tsv(outdir / "orthology_review.tsv", summary)
    write_tsv(outdir / "target_nearby_genes.tsv", target_context_rows)
    return summary, accepted_loci


def extract_align_and_measure(candidates, cne_records, accepted_loci,
                              targets, outdir, min_comparable_fraction):
    mafft = require_tool("mafft")
    human_sequences = dict(cne_records)
    extraction_dir = outdir / "extracted_sequences"
    alignment_dir = outdir / "alignments"
    extraction_dir.mkdir(parents=True, exist_ok=True)
    alignment_dir.mkdir(parents=True, exist_ok=True)

    # Store a clear sequence provenance table.
    provenance = []
    divergence_rows = []

    for candidate in candidates:
        cid = candidate["candidate_id"]
        human_seq = human_sequences.get(cid)
        if not human_seq:
            continue

        records = [(cid + "|Homo_sapiens", human_seq)]
        target_seq_count = 0

        for species, loci in accepted_loci.get(cid, {}).items():
            locus = loci
            fasta = targets[species][0]
            try:
                seq = faidx_extract(
                    fasta, locus["contig"],
                    int(locus["start_1based"]), int(locus["end_1based"])
                )
            except Exception as exc:
                provenance.append({
                    "candidate_id": cid, "species": species,
                    "sequence_status": "EXTRACTION_FAILED",
                    "detail": str(exc),
                })
                continue

            if locus["strand"] == "-":
                seq = reverse_complement(seq)

            records.append((cid + "|" + species, seq))
            target_seq_count += 1
            provenance.append({
                "candidate_id": cid,
                "species": species,
                "sequence_status": "EXTRACTED_HIGH_CONFIDENCE_LOCUS",
                "contig": locus["contig"],
                "start_1based": locus["start_1based"],
                "end_1based": locus["end_1based"],
                "strand": locus["strand"],
                "length_bp": len(seq),
                "MAPQ": locus["mapq"],
                "query_coverage_pct": round(locus["coverage_pct"], 3),
                "approx_identity_pct": round(locus["identity_pct"], 3),
                "shared_nearby_gene_symbols": locus["shared_symbols"],
                "detail": "",
            })

        if target_seq_count == 0:
            continue

        raw_fasta = extraction_dir / f"{cid}.fa"
        aln_path = alignment_dir / f"{cid}.mafft.fa"
        write_fasta(raw_fasta, records)

        # MAFFT uses the same human reference sequence for all target comparisons.
        run_command([mafft, "--auto", "--quiet", str(raw_fasta)], aln_path)
        aligned = read_fasta(aln_path)
        human_key = cid + "|Homo_sapiens"
        aligned_human = aligned.get(human_key)
        if not aligned_human:
            say(f"WARNING: human sequence missing from alignment {aln_path}")
            continue

        for name, target_aligned in aligned.items():
            if name == human_key:
                continue

            species = name.split("|", 1)[1]
            comparable = 0
            differences = 0
            human_acgt = 0
            target_acgt = 0
            for hb, tb in zip(aligned_human, target_aligned):
                if hb in DNA:
                    human_acgt += 1
                if tb in DNA:
                    target_acgt += 1
                if hb in DNA and tb in DNA:
                    comparable += 1
                    if hb != tb:
                        differences += 1

            coverage = comparable / len(human_seq) if human_seq else 0.0
            p_distance = differences / comparable if comparable else None
            status = (
                "PASS"
                if comparable and coverage >= min_comparable_fraction
                else "LOW_COMPARABLE_COVERAGE"
            )
            divergence_rows.append({
                "candidate_id": cid,
                "gene": candidate["gene"],
                "species": species,
                "human_cne_length_bp": len(human_seq),
                "target_aligned_length_bp_including_gaps": len(target_aligned),
                "comparable_unambiguous_columns": comparable,
                "human_cne_comparable_coverage_pct": round(coverage * 100, 3),
                "mismatches_at_comparable_columns": differences,
                "p_distance_pct": round(p_distance * 100, 3) if p_distance is not None else "",
                "interpretation_status": status,
                "note": (
                    "Only aligned A/C/G/T versus A/C/G/T columns counted; "
                    "gaps and ambiguous bases excluded."
                ),
            })

    write_tsv(outdir / "sequence_provenance.tsv", provenance)
    write_tsv(outdir / "cne_divergence.tsv", divergence_rows)


def main():
    parser = argparse.ArgumentParser(
        description="Conservative validation and divergence analysis for 12 CNEs."
    )
    parser.add_argument(
        "--manifest", required=True,
        help="12-candidate TSV manifest with human chromosome/start/end and gene."
    )
    parser.add_argument("--human-fasta", required=True, help="GRCh38 genome FASTA.")
    parser.add_argument("--human-gff", required=True, help="GRCh38 GFF3 annotation.")
    parser.add_argument(
        "--targets-tsv", default=None,
        help="Optional TSV with species, fasta, gff columns; otherwise project defaults."
    )
    parser.add_argument(
        "--project-root", default=".",
        help="Project root for default target paths (default: current directory)."
    )
    parser.add_argument(
        "--outdir",
        default="LandWater/CNE_analysis/divergence_analysis/cne_validation_v1",
        help="Output directory."
    )
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--flank-bp", type=int, default=5000)
    parser.add_argument(
        "--minimap-preset", default="asm20",
        choices=["asm5", "asm10", "asm20"],
        help="minimap2 assembly preset; asm20 is the sensitive default for distant mammals."
    )
    parser.add_argument("--min-mapq", type=int, default=20)
    parser.add_argument("--min-cne-coverage", type=float, default=80.0)
    parser.add_argument("--min-flank-coverage", type=float, default=50.0)
    parser.add_argument("--synteny-window", type=int, default=100000)
    parser.add_argument("--min-comparable-fraction", type=float, default=0.50)
    args = parser.parse_args()

    root = Path(args.project_root).resolve()
    outdir = Path(args.outdir)
    if not outdir.is_absolute():
        outdir = (root / outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    human_fasta = Path(args.human_fasta).resolve()
    human_gff = Path(args.human_gff).resolve()
    manifest = Path(args.manifest)
    if not manifest.is_absolute():
        manifest = (root / manifest).resolve()

    for path in (human_fasta, human_gff, manifest):
        if not path.is_file():
            raise FileNotFoundError(path)

    require_tool("samtools")
    require_tool("minimap2")
    require_tool("mafft")

    say("========== 1. READ MANIFEST ==========")
    candidates, detected_columns = load_manifest(manifest)
    say(f"Candidates read: {len(candidates)}")
    say(f"Detected manifest columns: {detected_columns}")
    if len(candidates) != 12:
        say(f"WARNING: expected 12 candidates, found {len(candidates)}")

    say("\n========== 2. VALIDATE HUMAN COORDINATES ==========")
    cne_records, flank_records, human_neighbours, validation_rows = (
        validate_and_extract_human(
            candidates, human_fasta, human_gff, outdir, args.flank_bp
        )
    )
    valid_ids = {name for name, seq in cne_records}
    candidates = [c for c in candidates if c["candidate_id"] in valid_ids]
    if not candidates:
        raise RuntimeError(
            "No CNE sequences were extracted. Inspect human_coordinate_validation.tsv "
            "and fix the human FASTA/manifest accession or coordinates."
        )

    combined_records = cne_records + flank_records
    combined_fasta = outdir / "combined_human_cne_and_flanks.fa"
    write_fasta(combined_fasta, combined_records)

    say("\n========== 3. LOAD TARGET ANNOTATIONS ==========")
    targets = load_targets(args.targets_tsv, root)
    global targets_gene_cache
    targets_gene_cache = {}
    usable_targets = {}
    for species, (fasta, gff) in targets.items():
        if not Path(fasta).is_file() or not Path(gff).is_file():
            say(f"WARNING: skipping {species}; missing FASTA or GFF: {fasta} / {gff}")
            continue
        targets_gene_cache[species] = load_gene_features(gff)
        usable_targets[species] = (Path(fasta), Path(gff))
    targets = usable_targets
    if not targets:
        raise RuntimeError("No target species have both a readable FASTA and GFF.")

    say("\n========== 4. MAP CNEs AND FLANKS ==========")
    paf_paths = map_queries(
        combined_fasta, targets, outdir, args.threads, args.minimap_preset
    )
    if not paf_paths:
        raise RuntimeError("No PAF files were generated.")

    say("\n========== 5. ASSESS ORTHOLOGY / SYNTENY ==========")
    summary, accepted_loci = analyse_target_hits(
        candidates, human_neighbours, paf_paths, targets,
        cne_records, flank_records, outdir,
        args.flank_bp, args.min_mapq, args.min_cne_coverage,
        args.min_flank_coverage, args.synteny_window
    )

    say("\n========== 6. EXTRACT, ALIGN, AND CALCULATE DIVERGENCE ==========")
    extract_align_and_measure(
        candidates, cne_records, accepted_loci, targets, outdir,
        args.min_comparable_fraction
    )

    say("\n========== COMPLETE ==========")
    say(f"Output directory: {outdir}")
    say("Key outputs:")
    say(f"  {outdir / 'human_coordinate_validation.tsv'}")
    say(f"  {outdir / 'human_nearby_genes.tsv'}")
    say(f"  {outdir / 'all_mapping_hits.tsv'}")
    say(f"  {outdir / 'orthology_review.tsv'}")
    say(f"  {outdir / 'target_nearby_genes.tsv'}")
    say(f"  {outdir / 'sequence_provenance.tsv'}")
    say(f"  {outdir / 'cne_divergence.tsv'}")
    say(f"  {outdir / 'alignments'}")
    say("\nInterpretation: UNRESOLVED means insufficient evidence, not biological absence/loss.")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        sys.exit(f"ERROR: external command failed (exit {exc.returncode}): {exc}")
    except Exception as exc:
        sys.exit(f"ERROR: {exc}")
