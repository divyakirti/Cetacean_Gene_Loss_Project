#!/usr/bin/env python3
"""
CNE pilot end-to-end audit pipeline (v1.0).

Purpose:
  Reuse the existing 12-CNE human query manifest, target-assembly manifest,
  PAF mappings, and GFF annotations to produce one consolidated result set:
    FINAL_CNE_SUMMARY.tsv
    ORTHOLOGY_CONTEXT.tsv
    QC_REPORT.tsv
    report.html

Important:
  - This is a mapping/divergence *screen*, not automatic proof of orthology.
  - Divergence is computed from each PAF `cs` tag over the CNE query interval.
  - If a PAF lacks a cs tag, divergence is marked unavailable rather than guessed.
  - Run from any directory; paths default to this user's known project layout.
"""
from __future__ import annotations
import argparse
import csv
import html
import re
import shutil
import subprocess
import sys
from pathlib import Path
from collections import defaultdict

DEFAULT_BASE = Path("/media/disk2/Dissertation/Divya_Kirti_Project/LandWater/CNE_analysis")
DEFAULT_MANIFEST = Path("divergence_analysis/mapping_pilot_v1/pilot12_region_manifest.tsv")
DEFAULT_PAF_DIR = Path("divergence_analysis/mapping_pilot_v1/mappings")
DEFAULT_ASSEMBLIES = Path("divergence_analysis/mapping_pilot_v1/mappings/pilot_target_assemblies_v2.tsv")
DEFAULT_ANNOTATIONS = Path("divergence_analysis/annotations")
DEFAULT_OUT = Path("divergence_analysis/one_run_pipeline_v1")

def read_tsv(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write_tsv(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in fields})

def first_existing(paths):
    for p in paths:
        if p and Path(p).is_file():
            return Path(p)
    return None

def parse_attributes(text):
    d = {}
    for item in text.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
    return d

def parse_cs(cs):
    """Parse minimap2 PAF cs short/long tags into ops: (op, ref, query).
    :n / =seq exact matches; *xy substitutions (reference x, query y);
    +seq query insertion; -seq target deletion; ~... intron.
    """
    ops = []
    i = 0
    while i < len(cs):
        c = cs[i]
        if c == ":":
            m = re.match(r":(\d+)", cs[i:])
            if not m: raise ValueError(f"bad cs match at {i}: {cs[i:i+20]}")
            n = int(m.group(1)); ops.append(("match", n, "")); i += len(m.group(0))
        elif c == "=":
            m = re.match(r"=([A-Za-z]+)", cs[i:])
            if not m: raise ValueError(f"bad cs exact sequence at {i}")
            s = m.group(1).upper(); ops.append(("exact", s, s)); i += len(m.group(0))
        elif c == "*":
            if i + 2 >= len(cs): raise ValueError(f"bad cs substitution at {i}")
            ops.append(("sub", cs[i+1].upper(), cs[i+2].upper())); i += 3
        elif c == "+":
            m = re.match(r"\+([A-Za-z]+)", cs[i:])
            if not m: raise ValueError(f"bad cs insertion at {i}")
            s = m.group(1).upper(); ops.append(("ins", "", s)); i += len(m.group(0))
        elif c == "-":
            m = re.match(r"-([A-Za-z]+)", cs[i:])
            if not m: raise ValueError(f"bad cs deletion at {i}")
            s = m.group(1).upper(); ops.append(("del", s, "")); i += len(m.group(0))
        elif c == "~":
            # minimap2 intron token: ~[acgtn]{2}\d+[acgtn]{2}
            m = re.match(r"~([A-Za-z]{2})(\d+)([A-Za-z]{2})", cs[i:])
            if not m: raise ValueError(f"bad cs intron at {i}: {cs[i:i+20]}")
            ops.append(("intron", int(m.group(2)), "")); i += len(m.group(0))
        else:
            raise ValueError(f"unrecognized cs token at {i}: {cs[i:i+30]}")
    return ops

def cs_divergence_for_interval(cs, strand, qstart, qend, cne_start0, cne_end0):
    """Divergence statistics restricted to CNE query bases.
    PAF qstart/qend and CNE positions are 0-based half-open query coordinates.
    """
    ops = parse_cs(cs)
    qpos = qstart if strand == "+" else qend
    comparable = mismatches = insertions = deletions = exact = 0
    introns = 0
    for typ, ref, qry in ops:
        if typ in ("match", "exact"):
            n = int(ref) if typ == "match" else len(ref)
            for k in range(n):
                p = qpos + k if strand == "+" else qpos - 1 - k
                if cne_start0 <= p < cne_end0:
                    comparable += 1; exact += 1
            qpos += n if strand == "+" else -n
        elif typ == "sub":
            p = qpos if strand == "+" else qpos - 1
            if cne_start0 <= p < cne_end0:
                comparable += 1; mismatches += 1
            qpos += 1 if strand == "+" else -1
        elif typ == "ins":
            n = len(qry)
            for k in range(n):
                p = qpos + k if strand == "+" else qpos - 1 - k
                if cne_start0 <= p < cne_end0:
                    insertions += 1
            qpos += n if strand == "+" else -n
        elif typ == "del":
            # Target bases absent from query. Attribute to the CNE when the
            # current query boundary falls within its interval.
            boundary = qpos if strand == "+" else qpos
            if cne_start0 <= boundary <= cne_end0:
                deletions += len(ref)
        elif typ == "intron":
            introns += 1
            # PAF cs intron consumes target but not query.
    denom = comparable + insertions + deletions
    return {
        "comparable_bases": comparable,
        "exact_matches": exact,
        "substitutions": mismatches,
        "query_insertions": insertions,
        "target_deletions": deletions,
        "intron_ops": introns,
        "divergence_paired_pct": round(100*mismatches/comparable, 4) if comparable else "",
        "divergence_alignment_pct": round(100*(mismatches+insertions+deletions)/denom, 4) if denom else "",
        "identity_paired_pct": round(100*exact/comparable, 4) if comparable else "",
    }

def target_interval_for_query(cs, strand, qstart, qend, tstart, cne_start0, cne_end0):
    """Map CNE query bases to target coordinates using the PAF cs operations.
    Returns a 0-based half-open target span, or None if cs cannot map bases.
    """
    ops = parse_cs(cs)
    qpos = qstart if strand == "+" else qend
    tpos = tstart
    mapped = []
    for typ, ref, qry in ops:
        if typ in ("match", "exact"):
            n = int(ref) if typ == "match" else len(ref)
            for k in range(n):
                qp = qpos + k if strand == "+" else qpos - 1 - k
                if cne_start0 <= qp < cne_end0:
                    mapped.append(tpos + k)
            qpos += n if strand == "+" else -n
            tpos += n
        elif typ == "sub":
            qp = qpos if strand == "+" else qpos - 1
            if cne_start0 <= qp < cne_end0:
                mapped.append(tpos)
            qpos += 1 if strand == "+" else -1
            tpos += 1
        elif typ == "ins":
            n = len(qry)
            qpos += n if strand == "+" else -n
        elif typ == "del":
            # Include target-only bases if the deletion occurs inside the CNE query span.
            if cne_start0 <= qpos <= cne_end0:
                mapped.extend(range(tpos, tpos + len(ref)))
            tpos += len(ref)
        elif typ == "intron":
            tpos += int(ref)
    if not mapped:
        return None
    return min(mapped), max(mapped) + 1


def read_paf(path):
    rows = []
    if not path or not path.is_file():
        return rows
    with open(path, encoding="utf-8") as f:
        for line in f:
            if not line.strip(): continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 12: continue
            tags = {}
            for t in a[12:]:
                parts = t.split(":", 2)
                if len(parts) == 3: tags[parts[0]] = (parts[1], parts[2])
            cs = tags.get("cs", ("", ""))[1]
            rows.append({
                "query": a[0], "qlen": int(a[1]), "qstart": int(a[2]), "qend": int(a[3]),
                "strand": a[4], "target": a[5], "tlen": int(a[6]), "tstart": int(a[7]),
                "tend": int(a[8]), "matches": int(a[9]), "block": int(a[10]), "mapq": int(a[11]),
                "cs": cs, "tp": tags.get("tp", ("", ""))[1],
            })
    return rows

def find_paf(paf_dir, species):
    candidates = [paf_dir / f"{species}.paf"]
    return first_existing(candidates)

def get_gene_context(gff_path, contig, start1, end1, window):
    """Return annotated gene/pseudogene features overlapping/near CNE interval."""
    found = []
    if not gff_path or not gff_path.is_file():
        return found
    lo, hi = max(1, start1-window), end1+window
    with open(gff_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line or line.startswith("#"): continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or a[0] != contig: continue
            typ = a[2]
            if typ not in ("gene", "pseudogene", "ncRNA_gene"): continue
            try: s, e = int(a[3]), int(a[4])
            except ValueError: continue
            if e < lo or s > hi: continue
            attr = parse_attributes(a[8])
            dist = 0 if (s <= end1 and e >= start1) else (start1-e if e < start1 else s-end1)
            found.append({
                "feature_type": typ, "gene": attr.get("gene") or attr.get("Name") or attr.get("gene_name") or "",
                "gene_id": attr.get("GeneID") or attr.get("gene_id") or attr.get("ID") or "",
                "start": s, "end": e, "strand": a[6], "distance_bp": dist,
                "overlaps_cne": "YES" if dist == 0 else "NO",
                "product": attr.get("description") or attr.get("product") or "",
            })
    found.sort(key=lambda x: (x["distance_bp"], x["start"]))
    return found

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=Path, default=DEFAULT_BASE)
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    ap.add_argument("--paf-dir", type=Path, default=DEFAULT_PAF_DIR)
    ap.add_argument("--assemblies", type=Path, default=DEFAULT_ASSEMBLIES)
    ap.add_argument("--annotations", type=Path, default=DEFAULT_ANNOTATIONS)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--context-window", type=int, default=100000)
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--min-cne-coverage", type=float, default=0.80)
    args = ap.parse_args()

    base = args.base.resolve()
    def resolve(p):
        p = Path(p)
        return p.resolve() if p.is_absolute() else (base / p).resolve()
    manifest_path, paf_dir, assemblies_path, annot_dir, out_dir = map(
        resolve, [args.manifest, args.paf_dir, args.assemblies, args.annotations, args.out])
    out_dir.mkdir(parents=True, exist_ok=True)

    if not manifest_path.is_file():
        sys.exit(f"ERROR: manifest not found: {manifest_path}")
    if not assemblies_path.is_file():
        sys.exit(f"ERROR: target assembly manifest not found: {assemblies_path}")

    manifest = read_tsv(manifest_path)
    assembly_rows = read_tsv(assemblies_path)
    assembly_map = {r.get("species_id", ""): r for r in assembly_rows}
    if not manifest:
        sys.exit("ERROR: manifest has no data rows")
    required = ["candidate_id", "gene", "chrom_accession", "candidate_start", "candidate_end",
                "candidate_length", "candidate_start_in_query", "candidate_end_in_query"]
    missing = [k for k in required if k not in manifest[0]]
    if missing:
        sys.exit("ERROR: manifest missing columns: " + ", ".join(missing))

    # Annotation folder structure is <annotations>/<species>/.../genomic.gff
    gff_map = {}
    for species in assembly_map:
        gff_map[species] = first_existing([
            annot_dir / species / "ncbi_dataset" / "data" / assembly_map[species].get("assembly_accession", "") / "genomic.gff",
            annot_dir / species / "human_GRCh38_annotation" / "ncbi_dataset" / "data" / "GCF_000001405.40" / "genomic.gff",
        ])
    gff_map["Homo_sapiens"] = first_existing([
        annot_dir / "Homo_sapiens" / "human_GRCh38_annotation" / "ncbi_dataset" / "data" / "GCF_000001405.40" / "genomic.gff",
        annot_dir / "Homo_sapiens" / "ncbi_dataset" / "data" / "GCF_000001405.40" / "genomic.gff",
    ])

    paf_cache = {}
    summary, context, qc = [], [], []
    species_list = list(assembly_map.keys())
    for m in manifest:
        cid = m["candidate_id"]
        gene = m.get("gene", "")
        qstart1 = int(m["candidate_start_in_query"])
        qend1 = int(m["candidate_end_in_query"])
        cne_start0, cne_end0 = qstart1 - 1, qend1  # 1-based inclusive -> 0-based half-open
        cne_len = int(m.get("candidate_length") or (qend1-qstart1+1))
        human_chrom = m.get("chrom_accession", "")
        human_start = int(m["candidate_start"]); human_end = int(m["candidate_end"])
        # Human reference is included as the reference row; target PAF rows are searched by query name.
        summary.append({
            "candidate_id": cid, "gene": gene, "species": "Homo_sapiens",
            "assembly_accession": "GCF_000001405.40", "target_contig": human_chrom,
            "target_start": human_start, "target_end": human_end, "strand": "+",
            "mapping_status": "REFERENCE", "mapq": "", "cne_query_coverage_pct": 100,
            "cne_length_bp": cne_len, "comparable_bases": cne_len, "exact_matches": cne_len,
            "substitutions": 0, "query_insertions": 0, "target_deletions": 0,
            "divergence_paired_pct": 0, "divergence_alignment_pct": 0,
            "identity_paired_pct": 100, "context_nearest_gene": "", "context_distance_bp": "",
            "synteny_needs_review": "YES",
        })
        for species in species_list:
            if species not in paf_cache:
                paf_path = find_paf(paf_dir, species)
                paf_cache[species] = (paf_path, read_paf(paf_path))
            paf_path, paf_rows = paf_cache[species]
            hits = [p for p in paf_rows if p["query"] == cid]
            if not hits:
                row = {"candidate_id": cid, "gene": gene, "species": species,
                       "assembly_accession": assembly_map[species].get("assembly_accession", ""),
                       "target_contig": "", "target_start": "", "target_end": "", "strand": "",
                       "mapping_status": "NO_PAF_HIT", "mapq": "", "cne_query_coverage_pct": 0,
                       "cne_length_bp": cne_len, "comparable_bases": "", "exact_matches": "",
                       "substitutions": "", "query_insertions": "", "target_deletions": "",
                       "divergence_paired_pct": "", "divergence_alignment_pct": "",
                       "identity_paired_pct": "", "context_nearest_gene": "", "context_distance_bp": "",
                       "synteny_needs_review": "YES"}
                summary.append(row)
                qc.append({"candidate_id": cid, "gene": gene, "species": species, "severity": "ERROR",
                           "issue": "NO_PAF_HIT", "detail": f"No PAF alignment for {cid} in {paf_path or 'missing PAF file'}"})
                continue
            # Rank by overlap of the PAF query interval with the CNE, then MAPQ and block length.
            def ov(p): return max(0, min(p["qend"], cne_end0)-max(p["qstart"], cne_start0))
            hits.sort(key=lambda p: (ov(p), p["mapq"], p["block"]), reverse=True)
            p = hits[0]
            coverage = min(100.0, 100.0*ov(p)/cne_len)
            status = "MAPPED"
            if p["mapq"] < args.min_mapq: status = "LOW_MAPQ"
            elif coverage < 100.0*args.min_cne_coverage: status = "LOW_CNE_COVERAGE"
            div = {}
            if p["cs"]:
                try:
                    div = cs_divergence_for_interval(p["cs"], p["strand"], p["qstart"], p["qend"], cne_start0, cne_end0)
                except Exception as e:
                    div = {}
                    qc.append({"candidate_id": cid, "gene": gene, "species": species, "severity": "ERROR",
                               "issue": "CS_PARSE_ERROR", "detail": str(e)})
            else:
                qc.append({"candidate_id": cid, "gene": gene, "species": species, "severity": "WARNING",
                           "issue": "CS_TAG_MISSING", "detail": "PAF has no cs tag; divergence not calculated"})
            if len(hits) > 1 and ov(hits[1]) >= 0.8*cne_len and hits[1]["mapq"] >= p["mapq"]-5:
                qc.append({"candidate_id": cid, "gene": gene, "species": species, "severity": "WARNING",
                           "issue": "POTENTIAL_MULTIMAPPING", "detail": f"{len(hits)} PAF hits; multiple strong CNE-overlapping hits need review"})
                status = "AMBIGUOUS_MULTIHIT"
            # Derive the target span corresponding to the CNE itself, not the
            # entire flanked PAF alignment. If cs is absent/unparseable, keep
            # the broader alignment coordinates but flag context as approximate.
            cne_target = None
            if p["cs"]:
                try:
                    cne_target = target_interval_for_query(
                        p["cs"], p["strand"], p["qstart"], p["qend"], p["tstart"],
                        cne_start0, cne_end0)
                except Exception:
                    cne_target = None
            if cne_target:
                ts, te = cne_target[0] + 1, cne_target[1]
                context_coordinate_basis = "CNE_INTERVAL_FROM_CS"
            else:
                ts, te = p["tstart"] + 1, p["tend"]
                context_coordinate_basis = "FULL_PAF_ALIGNMENT_APPROXIMATE"
                qc.append({"candidate_id": cid, "gene": gene, "species": species, "severity": "WARNING",
                           "issue": "CNE_TARGET_COORDINATES_APPROXIMATE",
                           "detail": "Could not project CNE interval from cs tag; context uses full PAF alignment interval"})
            gff = gff_map.get(species)
            near = get_gene_context(gff, p["target"], ts, te, args.context_window)
            genes = []
            seen = set()
            for g in near:
                if g["gene"] and g["gene"] not in seen:
                    genes.append(g); seen.add(g["gene"])
                    context.append({"candidate_id": cid, "gene_of_interest": gene, "species": species,
                                    "target_contig": p["target"], "cne_start": ts, "cne_end": te,
                                    **g, "annotation_file": str(gff) if gff else "",
                                    "context_coordinate_basis": context_coordinate_basis})
            nearest = genes[0] if genes else {}
            row = {
                "candidate_id": cid, "gene": gene, "species": species,
                "assembly_accession": assembly_map[species].get("assembly_accession", ""),
                "target_contig": p["target"], "target_start": ts, "target_end": te,
                "strand": p["strand"], "mapping_status": status, "mapq": p["mapq"],
                "cne_query_coverage_pct": round(coverage, 3), "cne_length_bp": cne_len,
                "comparable_bases": div.get("comparable_bases", ""),
                "exact_matches": div.get("exact_matches", ""), "substitutions": div.get("substitutions", ""),
                "query_insertions": div.get("query_insertions", ""), "target_deletions": div.get("target_deletions", ""),
                "divergence_paired_pct": div.get("divergence_paired_pct", ""),
                "divergence_alignment_pct": div.get("divergence_alignment_pct", ""),
                "identity_paired_pct": div.get("identity_paired_pct", ""),
                "context_nearest_gene": nearest.get("gene", ""),
                "context_distance_bp": nearest.get("distance_bp", ""),
                "synteny_needs_review": "YES",
            }
            summary.append(row)
            if status != "MAPPED":
                qc.append({"candidate_id": cid, "gene": gene, "species": species, "severity": "WARNING",
                           "issue": status, "detail": f"MAPQ={p['mapq']}; CNE query coverage={coverage:.1f}%; target={p['target']}:{ts}-{te}"})
            if not gff:
                qc.append({"candidate_id": cid, "gene": gene, "species": species, "severity": "WARNING",
                           "issue": "GFF_MISSING", "detail": "Annotation GFF not found; genomic context unavailable"})
            elif not genes:
                qc.append({"candidate_id": cid, "gene": gene, "species": species, "severity": "WARNING",
                           "issue": "NO_NEARBY_GENE_FEATURES", "detail": f"No gene/pseudogene features found within +/-{args.context_window} bp"})
            # Missing cs is explicitly blank in the divergence fields.
    summary_fields = [
        "candidate_id","gene","species","assembly_accession","target_contig","target_start","target_end","strand",
        "mapping_status","mapq","cne_query_coverage_pct","cne_length_bp","comparable_bases","exact_matches",
        "substitutions","query_insertions","target_deletions","divergence_paired_pct","divergence_alignment_pct",
        "identity_paired_pct","context_nearest_gene","context_distance_bp","synteny_needs_review"]
    context_fields = ["candidate_id","gene_of_interest","species","target_contig","cne_start","cne_end",
                      "feature_type","gene","gene_id","start","end","strand","distance_bp","overlaps_cne","product","annotation_file","context_coordinate_basis"]
    qc_fields = ["candidate_id","gene","species","severity","issue","detail"]
    write_tsv(out_dir/"FINAL_CNE_SUMMARY.tsv", summary, summary_fields)
    write_tsv(out_dir/"ORTHOLOGY_CONTEXT.tsv", context, context_fields)
    write_tsv(out_dir/"QC_REPORT.tsv", qc, qc_fields)

    # Simple self-contained HTML overview
    counts = defaultdict(int)
    for r in summary:
        counts[r.get("mapping_status","")] += 1
    rows_html = []
    for r in summary:
        rows_html.append("<tr>" + "".join(f"<td>{html.escape(str(r.get(k,'')))}</td>" for k in
            ["candidate_id","gene","species","mapping_status","mapq","cne_query_coverage_pct",
             "divergence_paired_pct","divergence_alignment_pct","context_nearest_gene"]) + "</tr>")
    report = f"""<!doctype html><html><head><meta charset="utf-8"><title>CNE pilot report</title>
<style>body{{font:14px system-ui,Arial;margin:24px}}table{{border-collapse:collapse;width:100%;font-size:12px}}
th,td{{border:1px solid #ccc;padding:5px;text-align:left}}th{{background:#eee;position:sticky;top:0}}
.note{{max-width:1000px;line-height:1.5}}</style></head><body>
<h1>CNE pilot: consolidated mapping and divergence report</h1>
<p class="note"><b>Interpretation:</b> mapping and sequence divergence are evidence, not proof of orthology.
Review all QC flags and verify synteny before reporting final biological conclusions. Divergence values are
computed only where the PAF includes a parseable cs tag. The paired divergence excludes insertions/deletions;
alignment divergence includes substitutions, query insertions and target deletions over the corresponding
counted CNE bases. The reference row is 0% divergence by definition.</p>
<p>Rows: {len(summary)} | QC flags: {len(qc)} | Status counts: {html.escape(str(dict(counts)))}</p>
<table><thead><tr>{''.join('<th>'+h+'</th>' for h in
["CNE","Gene","Species","Status","MAPQ","CNE coverage %","Paired divergence %","Alignment divergence %","Nearest annotated gene"])}</tr></thead>
<tbody>{''.join(rows_html)}</tbody></table>
<p>Full tables: FINAL_CNE_SUMMARY.tsv, ORTHOLOGY_CONTEXT.tsv, QC_REPORT.tsv</p></body></html>"""
    (out_dir/"report.html").write_text(report, encoding="utf-8")

    print("CNE pilot pipeline finished.")
    print(f"Input manifest : {manifest_path}")
    print(f"PAF directory  : {paf_dir}")
    print(f"Output folder  : {out_dir}")
    print(f"Summary rows   : {len(summary)}")
    print(f"Context rows   : {len(context)}")
    print(f"QC flags       : {len(qc)}")
    print("Outputs:")
    for name in ("FINAL_CNE_SUMMARY.tsv","ORTHOLOGY_CONTEXT.tsv","QC_REPORT.tsv","report.html"):
        print(f"  {out_dir/name}")
    if not any((out_dir/"FINAL_CNE_SUMMARY.tsv").read_text().splitlines()[1:]):
        print("WARNING: summary appears to contain no data rows.")

if __name__ == "__main__":
    main()
