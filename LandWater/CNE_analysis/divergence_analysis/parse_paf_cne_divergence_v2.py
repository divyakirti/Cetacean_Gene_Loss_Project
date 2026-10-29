#!/usr/bin/env python3

import csv
import re
import sys
from pathlib import Path

BASE = Path("divergence_analysis/mapping_pilot_v1")
PAF_DIR = BASE / "mappings"
MANIFEST = BASE / "pilot12_region_manifest.tsv"

OUT = BASE / "cne_specific_divergence_v2.tsv"
AUDIT = BASE / "cne_alignment_audit_v2.tsv"

# Minimap2 long-form cs operations.
CS_PATTERN = re.compile(
    r'=([A-Za-z]+)'
    r'|:([0-9]+)'
    r'|\*([A-Za-z]{2})'
    r'|([+-])([A-Za-z]+)'
    r'|~([A-Za-z]{2})([0-9]+)([A-Za-z]{2})'
)

def read_tsv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

def write_tsv(path, rows):
    if not rows:
        print(f"WARNING: no rows to write to {path}")
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved: {path} ({len(rows)} rows)")

def parse_cs(cs):
    """Return all cs operations, failing if any character is unparsed."""
    operations = []
    pos = 0

    while pos < len(cs):
        m = CS_PATTERN.match(cs, pos)
        if m is None:
            raise ValueError(
                f"Unparsed cs at offset {pos}: {cs[pos:pos+60]!r}"
            )
        operations.append(m)
        pos = m.end()

    return operations

def analyse_row(fields, species, manifest):
    qname = fields[0]
    qlen, qs, qe = map(int, fields[1:4])
    strand = fields[4]
    target = fields[5]
    tlen, ts, te = map(int, fields[6:9])
    paf_matches, paf_block, mapq = map(int, fields[9:12])

    tags = {}
    for field in fields[12:]:
        parts = field.split(":", 2)
        if len(parts) == 3:
            tags[parts[0]] = parts[2]

    if "cs" not in tags:
        raise ValueError("PAF row has no cs tag")

    meta = manifest[qname]

    # Manifest query coordinates are 1-based inclusive.
    cstart = int(meta["candidate_start_in_query"]) - 1
    cend = int(meta["candidate_end_in_query"])
    clen = int(meta["candidate_length"])

    if cend - cstart != clen:
        raise ValueError(
            f"Manifest coordinate/length mismatch: "
            f"{cend-cstart} != {clen}"
        )

    operations = parse_cs(tags["cs"])

    # Query coordinates always advance from qs to qe.
    qpos = qs

    # Target cursor follows alignment orientation.
    # On '-', tpos is the upper edge of the unconsumed target interval.
    tpos = ts if strand == "+" else te

    matches = substitutions = insertions = deletions = 0
    intron_bases = 0

    cmatch = csub = cins = cdel = 0
    target_intervals = []

    def overlap(a, b, lo, hi):
        return max(0, min(b, hi) - max(a, lo))

    def add_target_interval(start, end):
        if end > start:
            target_intervals.append((start, end))

    for m in operations:
        exact = m.group(1)
        match_len = m.group(2)
        sub = m.group(3)
        indel_sign = m.group(4)
        indel_seq = m.group(5)
        intron_len = m.group(7)

        if exact is not None or match_len is not None:
            n = len(exact) if exact is not None else int(match_len)
            left = max(qpos, cstart)
            right = min(qpos + n, cend)
            k = max(0, right - left)

            matches += n
            cmatch += k

            if k:
                a, b = left - qpos, right - qpos
                if strand == "+":
                    add_target_interval(tpos + a, tpos + b)
                else:
                    add_target_interval(tpos - b, tpos - a)

            qpos += n
            tpos += n if strand == "+" else -n

        elif sub is not None:
            substitutions += 1
            if cstart <= qpos < cend:
                csub += 1
                if strand == "+":
                    add_target_interval(tpos, tpos + 1)
                else:
                    add_target_interval(tpos - 1, tpos)

            qpos += 1
            tpos += 1 if strand == "+" else -1

        elif indel_sign == "+":
            n = len(indel_seq)
            insertions += n
            cmatch_insertion = overlap(qpos, qpos + n, cstart, cend)
            cins += cmatch_insertion
            qpos += n

        elif indel_sign == "-":
            n = len(indel_seq)
            deletions += n

            # Assign a target deletion to the CNE if its query boundary
            # falls inside the CNE. This convention is reported explicitly.
            if cstart <= qpos < cend:
                cdel += n
                if strand == "+":
                    add_target_interval(tpos, tpos + n)
                else:
                    add_target_interval(tpos - n, tpos)

            tpos += n if strand == "+" else -n

        else:
            n = int(intron_len)
            intron_bases += n
            tpos += n if strand == "+" else -n

    q_consumed = qpos - qs
    t_consumed = abs(tpos - (ts if strand == "+" else te))
    q_span = qe - qs
    t_span = te - ts

    aligned_cne_bp = overlap(qs, qe, cstart, cend)
    coverage = 100 * aligned_cne_bp / clen if clen else 0

    paired = cmatch + csub
    paired_identity = 100 * cmatch / paired if paired else None
    sub_pct = 100 * csub / paired if paired else None

    columns = cmatch + csub + cins + cdel
    col_identity = 100 * cmatch / columns if columns else None
    col_divergence = 100 - col_identity if col_identity is not None else None

    target_start = min((x[0] for x in target_intervals), default=None)
    target_end = max((x[1] for x in target_intervals), default=None)

    # Independent alignment-wide consistency checks.
    checks = {
        "query_span": q_consumed == q_span,
        "target_span": t_consumed == t_span,
        "matching_bases": matches == paf_matches,
        "block_length": (
            matches + substitutions + insertions + deletions == paf_block
        ),
    }

    audit = {
        "species": species,
        "candidate_id": qname,
        "target": target,
        "strand": strand,
        "cs_parsed": "YES",
        "query_span_check": "PASS" if checks["query_span"] else "FAIL",
        "target_span_check": "PASS" if checks["target_span"] else "FAIL",
        "matching_bases_check": (
            "PASS" if checks["matching_bases"] else "FAIL"
        ),
        "block_length_check": (
            "PASS" if checks["block_length"] else "FAIL"
        ),
        "query_consumed_cs": q_consumed,
        "query_span_paf": q_span,
        "target_consumed_cs": t_consumed,
        "target_span_paf": t_span,
        "cs_matching_bases": matches,
        "paf_matching_bases": paf_matches,
        "cs_block_length": (
            matches + substitutions + insertions + deletions
        ),
        "paf_block_length": paf_block,
        "substitutions_alignment_wide": substitutions,
        "insertions_alignment_wide": insertions,
        "deletions_alignment_wide": deletions,
        "intron_bases": intron_bases,
    }

    row = {
        "species": species,
        "candidate_id": qname,
        "gene": meta["gene"],
        "cne_length_bp": clen,
        "cne_query_start0": cstart,
        "cne_query_end0": cend,
        "query_aligned_cne_bp": aligned_cne_bp,
        "query_cne_coverage_pct": round(coverage, 3),
        "exact_matches_in_cne": cmatch,
        "substitutions_in_cne": csub,
        "query_insertions_in_cne": cins,
        "target_deletions_in_cne": cdel,
        "paired_bases": paired,
        "identity_pct_paired_bases": (
            round(paired_identity, 3) if paired_identity is not None else "NA"
        ),
        "substitution_pct_paired_bases": (
            round(sub_pct, 3) if sub_pct is not None else "NA"
        ),
        "alignment_columns_in_cne": columns,
        "alignment_column_identity_pct": (
            round(col_identity, 3) if col_identity is not None else "NA"
        ),
        "alignment_column_divergence_pct": (
            round(col_divergence, 3)
            if col_divergence is not None else "NA"
        ),
        "target": target,
        "target_cne_start0": target_start if target_start is not None else "NA",
        "target_cne_end0": target_end if target_end is not None else "NA",
        "strand": strand,
        "mapq": mapq,
        "cs_tag_parsed": "YES",
        "all_alignment_checks_pass": (
            "YES" if all(checks.values()) else "NO"
        ),
        "deletion_assignment_rule": "query_boundary_inside_CNE",
    }

    return row, audit

def main():
    manifest_rows = read_tsv(MANIFEST)
    manifest = {r["candidate_id"]: r for r in manifest_rows}

    paf_files = sorted(PAF_DIR.glob("*.paf"))
    paf_files = [p for p in paf_files if p.name != ""]

    results = []
    audits = []
    errors = []

    for paf in paf_files:
        species = paf.stem
        print(f"\nProcessing {species}: {paf.name}")

        with paf.open() as handle:
            for line_no, line in enumerate(handle, 1):
                if not line.strip():
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 12:
                    errors.append(
                        f"{paf}:{line_no}: fewer than 12 PAF fields"
                    )
                    continue

                qname = fields[0]
                if qname not in manifest:
                    continue

                try:
                    row, audit = analyse_row(fields, species, manifest)
                    results.append(row)
                    audits.append(audit)

                    if audit["query_span_check"] != "PASS" or \
                       audit["target_span_check"] != "PASS" or \
                       audit["matching_bases_check"] != "PASS" or \
                       audit["block_length_check"] != "PASS":
                        errors.append(
                            f"{paf}:{line_no}: consistency check failed "
                            f"for {qname}"
                        )

                except Exception as exc:
                    errors.append(f"{paf}:{line_no} ({qname}): {exc}")

    write_tsv(OUT, results)
    write_tsv(AUDIT, audits)

    print("\n===== SUMMARY =====")
    print(f"Parsed result rows: {len(results)}")
    print(f"Rows passing all alignment checks: "
          f"{sum(r['all_alignment_checks_pass'] == 'YES' for r in results)}")
    print(f"Rows with failed checks: "
          f"{sum(r['all_alignment_checks_pass'] == 'NO' for r in results)}")

    if errors:
        error_path = BASE / "cne_divergence_v2_errors.log"
        error_path.write_text("\n".join(errors) + "\n")
        print(f"Warnings/errors: {len(errors)}")
        print(f"Details: {error_path}")
        for error in errors[:10]:
            print("WARNING:", error)
    else:
        print("No parsing or consistency errors.")

    print(f"\nResults: {OUT}")
    print(f"Audit:   {AUDIT}")

if __name__ == "__main__":
    main()
