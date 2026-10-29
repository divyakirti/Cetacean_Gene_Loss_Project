#!/usr/bin/env python3
"""
Batch CNE/phastCons analysis for the Dissertation project.

Reads:
  1) CNE_priority_gene_coordinates.tsv
  2) all_raw_phastCons100way_elements.tsv

Writes a NEW output directory (default: results_cne_batch_v1) containing:
  - cne_gene_summary.tsv
  - cne_elements_annotated.tsv
  - cne_regions_merged.tsv
  - cne_analysis_report.html
  - run_manifest.json

This script deliberately does not delete, overwrite, or rename any previous results.
Run it first into a new output directory, inspect the report and summary, and only
then decide whether old result folders can be archived/removed.

Coordinates are treated as 1-based inclusive unless a column explicitly says BED.
"""
from __future__ import annotations

import argparse
import html
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


COORD_ALIASES = {
    "gene": ["gene", "gene_symbol", "symbol", "gene_name", "target_gene"],
    "chrom": ["chrom", "chr", "chromosome", "seqname", "seqid", "contig", "element_chrom"],
    "start": ["start", "gene_start", "tx_start", "start_position", "begin"],
    "end": ["end", "gene_end", "tx_end", "end_position", "stop"],
    "strand": ["strand", "gene_strand", "orientation"],
}
ELEM_ALIASES = {
    "gene": ["gene", "gene_symbol", "symbol", "gene_name", "target_gene"],
    "chrom": [
        "chrom", "chr", "chromosome", "seqname", "seqid",
        "contig", "element_chrom"
    ],
    "start": [
        "start", "element_start", "region_start",
        "chrom_start", "chromstart", "begin"
    ],
    "end": [
        "end", "element_end", "region_end",
        "chrom_end", "chromend", "stop"
    ],
    "score": ["score", "phastcons_score", "lod", "lod_score", "conservation_score"],
    "length": ["length", "element_length", "region_length", "size"],
}
EXON_COLS = ["exon_overlap", "overlaps_exon", "exonic", "exon"]
INTRON_COLS = ["intron_overlap", "overlaps_intron", "intronic", "intron"]


def norm_col(s):
    return re.sub(r"[^a-z0-9]+", "_", str(s).strip().lower()).strip("_")


def norm_chrom(value):
    return re.sub(r"^chr", "", str(value).strip(), flags=re.IGNORECASE)


def resolve_columns(df, aliases, required, label):
    by_norm = {norm_col(c): c for c in df.columns}
    resolved = {}
    for key in required:
        found = None
        for alias in aliases.get(key, [key]):
            if norm_col(alias) in by_norm:
                found = by_norm[norm_col(alias)]
                break
        if found is None:
            raise ValueError(
                f"{label}: cannot identify required '{key}' column. "
                f"Available columns: {list(df.columns)}"
            )
        resolved[key] = found
    return resolved


def read_table(path):
    # TSV is the expected format; delimiter inference helps with CSV exports too.
    return pd.read_csv(path, sep="\t", comment="#")


def truthy(v):
    if pd.isna(v):
        return False
    return str(v).strip().lower() in {"1", "true", "yes", "y", "exonic", "intronic"}


def to_1based(start, end, bed=False):
    start, end = int(start), int(end)
    # BED uses 0-based half-open coordinates; convert to 1-based inclusive.
    if bed:
        return start + 1, end
    return start, end


def merge_intervals(rows, gap):
    """Merge intervals per gene/chromosome when next_start - current_end - 1 <= gap."""
    output = []
    if rows.empty:
        return pd.DataFrame(columns=[
            "gene", "chrom", "start", "end", "length", "n_elements",
            "max_score", "mean_score", "max_lod", "mean_lod"
        ])
    for (gene, chrom), grp in rows.groupby(["gene", "chrom"], dropna=False):
        grp = grp.sort_values(["start", "end"])
        current = None
        for _, r in grp.iterrows():
            score = r.get("score_numeric", float("nan"))
            lod = r.get("lod_numeric", float("nan"))
            if current is None or int(r["start"]) - current["end"] - 1 > gap:
                if current is not None:
                    output.append(current)
                current = {
                    "gene": gene, "chrom": chrom, "start": int(r["start"]),
                    "end": int(r["end"]), "n_elements": 1,
                    "_scores": [score], "_lods": [lod],
                }
            else:
                current["end"] = max(current["end"], int(r["end"]))
                current["n_elements"] += 1
                current["_scores"].append(score)
                current["_lods"].append(lod)
        if current is not None:
            output.append(current)
    for r in output:
        r["length"] = r["end"] - r["start"] + 1

        scores = [float(x) for x in r.pop("_scores") if pd.notna(x)]
        lods = [float(x) for x in r.pop("_lods") if pd.notna(x)]

        r["max_score"] = max(scores) if scores else None
        r["mean_score"] = sum(scores) / len(scores) if scores else None
        r["max_lod"] = max(lods) if lods else None
        r["mean_lod"] = sum(lods) / len(lods) if lods else None
    return pd.DataFrame(output)


def classify_relation(row, coord):
    if str(row["chrom"]) != str(coord["chrom"]):
        return "different_contig"
    s, e = int(row["start"]), int(row["end"])
    gs, ge = int(coord["start"]), int(coord["end"])
    if s <= ge and e >= gs:
        # Use exon/intron annotations if present; otherwise gene-body overlap only.
        if row.get("_exon_flag", False):
            return "exonic_overlap"
        if row.get("_intron_flag", False):
            return "intronic_overlap"
        return "gene_body_overlap_unresolved"
    strand = str(coord.get("strand", "+")).strip()
    if strand not in {"+", "-"}:
        strand = "+"
    if e < gs:
        return "upstream" if strand == "+" else "downstream"
    if s > ge:
        return "downstream" if strand == "+" else "upstream"
    return "intergenic"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--coordinates", required=True, help="Gene coordinate TSV")
    p.add_argument("--elements", required=True, help="Master raw phastCons element TSV")
    p.add_argument("--outdir", required=True, help="New output directory; must not already contain results")
    p.add_argument("--merge-gap", type=int, default=10, help="Maximum gap between elements to merge (default: 10 bp)")
    p.add_argument("--upstream-downstream", type=int, default=100000,
                   help="Distance window around each gene for near-gene elements (default: 100000 bp)")
    p.add_argument("--strong-score", type=float, default=500,
                   help="Strong-candidate score threshold (default: 500; interpreted only if score column exists)")
    p.add_argument("--strong-length", type=int, default=20,
                   help="Minimum merged-region length for strong candidates (default: 20 bp)")
    p.add_argument("--coordinates-bed", action="store_true", help="Coordinates input uses BED 0-based half-open coordinates")
    p.add_argument("--elements-bed", action="store_true", help="Element input uses BED 0-based half-open coordinates")
    p.add_argument("--force-empty-outdir", action="store_true",
                   help="Allow an existing empty output directory; non-empty output directories are always rejected")
    args = p.parse_args()

    coord_path, elem_path, outdir = map(Path, [args.coordinates, args.elements, args.outdir])
    for path in [coord_path, elem_path]:
        if not path.is_file():
            p.error(f"Input file does not exist: {path}")
    if args.merge_gap < 0 or args.upstream_downstream < 0:
        p.error("merge-gap and upstream-downstream must be non-negative")

    if outdir.exists():
        if not outdir.is_dir():
            p.error(f"Output path exists and is not a directory: {outdir}")
        if any(outdir.iterdir()):
            p.error(f"Output directory is not empty; refusing to overwrite: {outdir}")
        if not args.force_empty_outdir:
            p.error(f"Output directory already exists. Use a fresh directory or --force-empty-outdir for an empty one: {outdir}")
    else:
        outdir.mkdir(parents=True)

    coords_raw = read_table(coord_path)
    elems_raw = read_table(elem_path)
    ccols = resolve_columns(coords_raw, COORD_ALIASES, ["gene", "chrom", "start", "end"], "Coordinates")
    ecols = resolve_columns(elems_raw, ELEM_ALIASES, ["gene", "chrom", "start", "end"], "Elements")

    coords = pd.DataFrame({
        "gene": coords_raw[ccols["gene"]].astype(str).str.strip(),
        "chrom": coords_raw[ccols["chrom"]].astype(str).str.strip(),
        "start": pd.to_numeric(coords_raw[ccols["start"]], errors="coerce"),
        "end": pd.to_numeric(coords_raw[ccols["end"]], errors="coerce"),
        "strand": coords_raw[ccols["strand"]].astype(str).str.strip() if "strand" in ccols else "+",
    })
    coords["chrom"] = coords["chrom"].map(norm_chrom)
    coords = coords.dropna(subset=["start", "end"])
    if args.coordinates_bed:
        coords[["start", "end"]] = coords.apply(
            lambda r: pd.Series(to_1based(r["start"], r["end"], True)), axis=1
        )
    coords["start"] = coords["start"].astype(int)
    coords["end"] = coords["end"].astype(int)
    coords = coords.drop_duplicates(subset=["gene", "chrom", "start", "end"])
    if coords.empty:
        p.error("No valid gene coordinates found.")

    # Element table may be a master table with a gene column or a generic track.
    elems = pd.DataFrame({
        "gene": elems_raw[ecols["gene"]].astype(str).str.strip() if "gene" in ecols else "",
        "chrom": elems_raw[ecols["chrom"]].astype(str).str.strip(),
        "start": pd.to_numeric(elems_raw[ecols["start"]], errors="coerce"),
        "end": pd.to_numeric(elems_raw[ecols["end"]], errors="coerce"),
    })
    elems["chrom"] = elems["chrom"].map(norm_chrom)
    # Resolve the conservation score independently of required columns.
    # Prefer the actual phastCons "score" column over LOD.
    score_col = next(
        (c for c in elems_raw.columns
         if norm_col(c) in {"score", "phastcons_score", "conservation_score"}),
        None
    )
    elems["score_numeric"] = (
        pd.to_numeric(elems_raw[score_col], errors="coerce")
        if score_col is not None
        else float("nan")
    )
    lod_col = next((c for c in elems_raw.columns if norm_col(c) in {"lod", "lod_score"}), None)
    elems["lod_numeric"] = pd.to_numeric(elems_raw[lod_col], errors="coerce") if lod_col else float("nan")
    if "length" in ecols:
        elems["source_length"] = pd.to_numeric(elems_raw[ecols["length"]], errors="coerce")
    else:
        elems["source_length"] = elems["end"] - elems["start"] + 1
    if args.elements_bed:
        elems[["start", "end"]] = elems.apply(
            lambda r: pd.Series(to_1based(r["start"], r["end"], True)), axis=1
        )
    elems = elems.dropna(subset=["start", "end"])
    elems["start"] = elems["start"].astype(int)
    elems["end"] = elems["end"].astype(int)
    elems = elems[elems["end"] >= elems["start"]].copy()

    # Map coordinate records by gene. If the element file is gene-specific, honour that.
    coord_by_gene = {r["gene"]: r for _, r in coords.iterrows()}
    mapped = []
    for _, er in elems.iterrows():
        candidate_genes = [er["gene"]] if er["gene"] and er["gene"] in coord_by_gene else list(coord_by_gene)
        for gene in candidate_genes:
            cr = coord_by_gene[gene]
            if str(er["chrom"]) != str(cr["chrom"]):
                continue
            es, ee = int(er["start"]), int(er["end"])
            gs, ge = int(cr["start"]), int(cr["end"])
            dist = 0 if es <= ge and ee >= gs else min(abs(es - ge), abs(gs - ee))
            if dist > args.upstream_downstream:
                continue
            row = er.to_dict()
            row["gene"] = gene
            row["distance_to_gene_bp"] = dist
            row["_exon_flag"] = False
            row["_intron_flag"] = False
            # Preserve any precomputed overlap flags if available.
            for original in elems_raw.columns:
                n = norm_col(original)
                if n in [norm_col(x) for x in EXON_COLS]:
                    row["_exon_flag"] = truthy(elems_raw.loc[er.name, original])
                if n in [norm_col(x) for x in INTRON_COLS]:
                    row["_intron_flag"] = truthy(elems_raw.loc[er.name, original])
            row["relation"] = classify_relation(row, cr)
            mapped.append(row)

    annotated = pd.DataFrame(mapped)
    if annotated.empty:
        annotated = pd.DataFrame(columns=[
            "gene", "chrom", "start", "end", "source_length", "score_numeric",
            "lod_numeric", "distance_to_gene_bp", "relation"
        ])
    else:
        annotated["length"] = annotated["end"] - annotated["start"] + 1
        annotated["strong_candidate"] = (
            (annotated["length"] >= args.strong_length) &
            (annotated["score_numeric"].fillna(float("-inf")) >= args.strong_score)
        )
        annotated = annotated.drop(columns=["_exon_flag", "_intron_flag"], errors="ignore")
    annotated.to_csv(outdir / "cne_elements_annotated.tsv", sep="\t", index=False)

    merge_input = annotated.copy()
    if not merge_input.empty:
        merge_input["score_numeric"] = pd.to_numeric(merge_input["score_numeric"], errors="coerce")
        merge_input["lod_numeric"] = pd.to_numeric(merge_input["lod_numeric"], errors="coerce")
    merged = merge_intervals(merge_input, args.merge_gap)
    if not merged.empty:
        # Add location relationship for merged regions using the gene coordinates.
        rels = []
        for _, r in merged.iterrows():
            cr = coord_by_gene.get(r["gene"])
            rels.append(classify_relation(r, cr) if cr is not None else "unresolved")
        merged["relation"] = rels
        merged["strong_candidate"] = (
            (merged["length"] >= args.strong_length) &
            (pd.to_numeric(merged["max_score"], errors="coerce").fillna(float("-inf")) >= args.strong_score)
        )
        merged = merged.sort_values(["gene", "chrom", "start"])
    merged.to_csv(outdir / "cne_regions_merged.tsv", sep="\t", index=False)

    summaries = []
    for gene in coords["gene"].drop_duplicates():
        g = annotated[annotated["gene"] == gene] if not annotated.empty else pd.DataFrame()
        gm = merged[merged["gene"] == gene] if not merged.empty else pd.DataFrame()
        rel_counts = g["relation"].value_counts().to_dict() if not g.empty else {}
        summaries.append({
            "gene": gene,
            "chrom": coord_by_gene[gene]["chrom"],
            "gene_start": int(coord_by_gene[gene]["start"]),
            "gene_end": int(coord_by_gene[gene]["end"]),
            "strand": coord_by_gene[gene].get("strand", "+"),
            "raw_elements_within_window": int(len(g)),
            "merged_regions": int(len(gm)),
            "strong_merged_candidates": int(gm["strong_candidate"].sum()) if not gm.empty and "strong_candidate" in gm else 0,
            "exonic_overlap_elements": int(rel_counts.get("exonic_overlap", 0)),
            "intronic_overlap_elements": int(rel_counts.get("intronic_overlap", 0)),
            "gene_body_unresolved_elements": int(rel_counts.get("gene_body_overlap_unresolved", 0)),
            "upstream_elements": int(rel_counts.get("upstream", 0)),
            "downstream_elements": int(rel_counts.get("downstream", 0)),
            "different_contig_elements": int(rel_counts.get("different_contig", 0)),
            "max_element_score": pd.to_numeric(g["score_numeric"], errors="coerce").max() if not g.empty else None,
            "max_merged_score": pd.to_numeric(gm["max_score"], errors="coerce").max() if not gm.empty else None,
            "cne_candidate_status": (
                "CANDIDATE_REGIONS_FOUND" if not gm.empty else "NO_REGIONS_IN_INPUT_WINDOW"
            ),
            "interpretation_note": (
                "Conservation-based candidate only; function/regulatory activity not confirmed."
                if not gm.empty else
                "No qualifying phastCons elements found in the supplied input/window; verify input coverage."
            ),
        })
    summary = pd.DataFrame(summaries).sort_values("gene")
    summary.to_csv(outdir / "cne_gene_summary.tsv", sep="\t", index=False)

    # Self-contained HTML report with summary and strong candidate region tables.
    summary_html = summary.to_html(index=False, escape=True, border=0, classes="data")
    strong = merged[merged["strong_candidate"] == True] if not merged.empty and "strong_candidate" in merged else pd.DataFrame()
    strong_html = strong.to_html(index=False, escape=True, border=0, classes="data") if not strong.empty else "<p>No merged regions passed the configured strong-candidate thresholds.</p>"
    html_doc = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Batch CNE/phastCons analysis</title>
<style>
body{{font-family:Arial,sans-serif;line-height:1.45;margin:2rem;color:#222}}
h1,h2{{color:#18344a}} .note{{background:#f3f5f7;padding:1rem;border-left:4px solid #718096}}
table.data{{border-collapse:collapse;width:100%;font-size:12px;margin:1rem 0;display:block;overflow-x:auto}}
table.data th,table.data td{{border:1px solid #d6dbe0;padding:5px;text-align:left}}
table.data th{{background:#edf1f5;position:sticky;top:0}} code{{overflow-wrap:anywhere}}
</style></head><body>
<h1>Batch CNE/phastCons analysis</h1>
<p>Generated: {datetime.now(timezone.utc).isoformat()}</p>
<div class="note"><strong>Interpretation:</strong> these are conservation-based candidate regions. phastCons conservation alone does not demonstrate regulatory function or prove that a region is a functional CNE. The report is limited to the supplied element table and the configured distance window.</div>
<h2>Run summary</h2>
<p>Genes in coordinate input: {len(coords)}. Raw element-to-gene assignments in window: {len(annotated)}.
Merged regions: {len(merged)}. Strong candidates under the chosen thresholds: {len(strong)}.</p>
<h2>Per-gene summary</h2>{summary_html}
<h2>Strong merged candidate regions</h2>{strong_html}
<h2>Output files</h2><ul>
<li><code>cne_gene_summary.tsv</code>: one row per gene.</li>
<li><code>cne_elements_annotated.tsv</code>: raw elements annotated relative to genes.</li>
<li><code>cne_regions_merged.tsv</code>: merged regions, using a {args.merge_gap}-bp maximum gap.</li>
<li><code>run_manifest.json</code>: inputs and settings used.</li></ul>
</body></html>"""
    (outdir / "cne_analysis_report.html").write_text(html_doc, encoding="utf-8")

    manifest = {
        "script": "batch_cne_analysis.py",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "coordinates": str(coord_path.resolve()),
        "coordinates_sha256_input_note": "Input files are not modified.",
        "elements": str(elem_path.resolve()),
        "outdir": str(outdir.resolve()),
        "genes_in_coordinates": int(len(coords)),
        "raw_element_rows": int(len(elems)),
        "annotated_element_assignments": int(len(annotated)),
        "merged_regions": int(len(merged)),
        "strong_candidate_regions": int(len(strong)),
        "settings": {
            "merge_gap_bp": args.merge_gap,
            "gene_distance_window_bp": args.upstream_downstream,
            "strong_score_threshold": args.strong_score,
            "strong_length_threshold_bp": args.strong_length,
            "coordinates_bed": args.coordinates_bed,
            "elements_bed": args.elements_bed,
        },
        "warning": "No prior results were deleted or overwritten. Validate the report before removing old outputs.",
    }
    (outdir / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))
    print(f"\nReport: {outdir / 'cne_analysis_report.html'}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
