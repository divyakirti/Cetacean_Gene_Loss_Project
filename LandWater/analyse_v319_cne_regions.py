#!/usr/bin/env python3
"""
Post-hoc v3.19 gene-loss -> CNE analysis
=========================================

IMPORTANT
---------
This is a NEW analysis script. It does not import, modify, or execute any
previous gene-loss pipeline script. It only reads files already produced by
the v3.19 runs and files already present under CNE_analysis/.

Purpose
-------
1. Discover the 85 gene result directories.
2. Determine the strongest available gene-level loss interpretation using
   existing structured v3.19 outputs, with gene_loss_master_report.html as a
   conservative fallback.
3. Never convert an individual event-level "loss support=True" into a
   gene-level loss call.
4. Discover existing phastCons/CNE candidate files for genes with supported
   or reviewable loss evidence.
5. Recover gene coordinates from existing CNE tables where possible.
6. Annotate each CNE by genomic relationship to the gene and rank candidates.
7. Clearly distinguish "no CNE found" from "conservation analysis not run".

Outputs
-------
CNE_analysis/results_85gene_v319/
  gene_summary.tsv
  gene_loss_status.tsv
  all_cne_candidates.tsv
  high_priority_cne_candidates.tsv
  processing_status.tsv
  missing_inputs.tsv
  run_manifest.txt

The script is intentionally conservative. Ambiguous evidence is labelled for
review instead of being silently converted into a biological negative.

Example
-------
python3 analyse_v319_cne_regions.py

Audit only:
python3 analyse_v319_cne_regions.py --audit

Specific genes:
python3 analyse_v319_cne_regions.py --genes AADACL3,NR1I2,PTGR1,QRFPR,THRSP
"""

from __future__ import annotations

import argparse
import csv
import html as html_lib
import json
import math
import re
import sys
from collections import defaultdict
from html.parser import HTMLParser
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd


VERSION = "1.0.0"
DEFAULT_ROOT = Path("/media/disk2/Dissertation/Divya_Kirti_Project/LandWater")
DEFAULT_RESULTS = DEFAULT_ROOT / "cetacean_gene_loss_results"
DEFAULT_CNE = DEFAULT_ROOT / "CNE_analysis"
DEFAULT_OUT = DEFAULT_CNE / "results_85gene_v319"

# Existing CNE file families observed in this project. More general discovery
# rules below also allow future/other gene-specific files without changing this
# script.
CNE_SUFFIXES = [
    "_strong_candidates.tsv",
    "_phastCons_merged.tsv",
    "_phastCons_raw.tsv",
    "_all_phastCons_annotated.tsv",
    "_conserved_element_annotation.tsv",
    "_intronic_conserved_elements.tsv",
    "_intronic_merged_conserved_regions.tsv",
]

LOSS_FILE_PRIORITY = [
    "cetacean_stem_loss_call.tsv",
    "relax_assisted_stem_loss_call.tsv",
    "gene_loss_origin_branches.tsv",
    "gene_loss_origin_candidates.tsv",
    "gene_level_sanity.tsv",
    "primary_consensus_inference_state.tsv",
    "final_species_gene_state.tsv",
    "primary_species_gene_state.tsv",
    "relax_refined_species_gene_state.tsv",
    "phylogenetic_gene_loss_timing.tsv",
    "meredith_gene_loss_timing.tsv",
    "meredith_loss_timing_estimates.tsv",
]

POSITIVE_PATTERNS = [
    r"supported\s+(?:cetacean\s+)?stem\s+loss",
    r"cetacean\s+stem\s+loss\s*[:=]\s*(?:yes|true|supported|positive)",
    r"stem\s+loss\s*[:=]\s*(?:yes|true|supported|positive)",
    r"final\s+(?:gene[- ]level\s+)?call\s*[:=]\s*(?:supported|positive|loss)",
    r"loss\s+call\s*[:=]\s*(?:supported|positive)",
    r"gene[- ]level\s+loss\s*[:=]\s*(?:supported|positive|yes|true)",
]
NEGATIVE_PATTERNS = [
    r"no\s+supported\s+(?:cetacean\s+)?stem\s+loss",
    r"stem\s+loss\s*[:=]\s*(?:no|false|unsupported|negative)",
    r"final\s+(?:gene[- ]level\s+)?call\s*[:=]\s*(?:unsupported|negative|no\s+loss|intact)",
    r"loss\s+call\s*[:=]\s*(?:unsupported|negative|no)",
    r"gene[- ]level\s+loss\s*[:=]\s*(?:unsupported|negative|no|false)",
]


def norm(x: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(x).strip().lower()).strip("_")


def clean_text(x: Any) -> str:
    return re.sub(r"\s+", " ", html_lib.unescape(str(x))).strip()


def safe_float(x: Any) -> Optional[float]:
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return None
    s = str(x).strip()
    if not s or s.lower() in {"na", "nan", "none", "null", "-", "."}:
        return None
    try:
        return float(s)
    except Exception:
        m = re.search(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", s)
        return float(m.group()) if m else None


def safe_int(x: Any) -> Optional[int]:
    v = safe_float(x)
    return int(v) if v is not None else None


def read_tsv(path: Path) -> Optional[pd.DataFrame]:
    try:
        df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
        df.columns = [str(c).strip() for c in df.columns]
        return df
    except Exception:
        return None


class VisibleTextParser(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts: List[str] = []
        self.headings: List[Tuple[str, str]] = []
        self._heading_level: Optional[str] = None
        self._heading_buf: List[str] = []
        self.skip = 0

    def handle_starttag(self, tag, attrs):
        tag = tag.lower()
        if tag in {"script", "style", "noscript"}:
            self.skip += 1
        if tag in {"h1", "h2", "h3", "h4", "h5", "h6"} and self.skip == 0:
            self._heading_level = tag
            self._heading_buf = []

    def handle_endtag(self, tag):
        tag = tag.lower()
        if tag in {"script", "style", "noscript"} and self.skip:
            self.skip -= 1
        if self._heading_level == tag:
            txt = clean_text(" ".join(self._heading_buf))
            if txt:
                self.headings.append((tag, txt))
            self._heading_level = None
            self._heading_buf = []

    def handle_data(self, data):
        if self.skip:
            return
        txt = clean_text(data)
        if not txt:
            return
        self.parts.append(txt)
        if self._heading_level:
            self._heading_buf.append(txt)


def parse_html_report(path: Path, gene: str) -> Dict[str, Any]:
    out = {
        "status": "NO_EXPLICIT_GENE_LEVEL_CALL",
        "source": str(path),
        "detail": "",
        "evidence_excerpt": "",
        "event_support_count": None,
    }
    try:
        raw = path.read_text(errors="replace")
    except Exception as e:
        out["status"] = "REPORT_READ_ERROR"
        out["detail"] = str(e)
        return out

    parser = VisibleTextParser()
    try:
        parser.feed(raw)
        text = " ".join(parser.parts)
    except Exception:
        text = clean_text(re.sub(r"<[^>]+>", " ", raw))

    # Explicit gene-level wording only. Event-level statements are deliberately
    # not counted as a gene-level call.
    lower = text.lower()
    positive_hits = []
    negative_hits = []
    for pat in POSITIVE_PATTERNS:
        m = re.search(pat, lower, flags=re.I)
        if m:
            positive_hits.append(m.group(0))
    for pat in NEGATIVE_PATTERNS:
        m = re.search(pat, lower, flags=re.I)
        if m:
            negative_hits.append(m.group(0))

    # Try to isolate the executive interpretation section because that is much
    # safer than searching all event text.
    section_text = ""
    for i, (level, heading) in enumerate(parser.headings):
        if "executive interpretation" in heading.lower():
            start_marker = heading
            next_head = parser.headings[i + 1][1] if i + 1 < len(parser.headings) else ""
            start = lower.find(start_marker.lower())
            end = lower.find(next_head.lower(), start + len(start_marker)) if next_head else -1
            if start >= 0:
                section_text = text[start:end if end > start else start + 5000]
            break

    search_text = section_text if section_text else text
    sl = search_text.lower()
    sec_pos = []
    sec_neg = []
    for pat in POSITIVE_PATTERNS:
        m = re.search(pat, sl, flags=re.I)
        if m:
            sec_pos.append(m.group(0))
    for pat in NEGATIVE_PATTERNS:
        m = re.search(pat, sl, flags=re.I)
        if m:
            sec_neg.append(m.group(0))

    if sec_pos and not sec_neg:
        out["status"] = "SUPPORTED_LOSS"
        out["detail"] = "Explicit gene-level positive wording found in Executive interpretation/report text."
        hit = sec_pos[0]
    elif sec_neg and not sec_pos:
        out["status"] = "NO_SUPPORTED_LOSS"
        out["detail"] = "Explicit gene-level negative wording found in Executive interpretation/report text."
        hit = sec_neg[0]
    elif positive_hits and not negative_hits:
        out["status"] = "REPORT_SAYS_LOSS_BUT_SECTION_UNCLEAR"
        out["detail"] = "Positive gene-level-like wording found, but not unambiguously localized to Executive interpretation."
        hit = positive_hits[0]
    elif negative_hits and not positive_hits:
        out["status"] = "REPORT_SAYS_NO_LOSS_BUT_SECTION_UNCLEAR"
        out["detail"] = "Negative gene-level-like wording found, but not unambiguously localized to Executive interpretation."
        hit = negative_hits[0]
    else:
        hit = ""
        out["detail"] = "No unambiguous gene-level call found; event-level evidence was not promoted to a gene-level call."

    if hit:
        idx = search_text.lower().find(hit.lower())
        excerpt = search_text[max(0, idx - 300): idx + 500] if idx >= 0 else search_text[:800]
        out["evidence_excerpt"] = clean_text(excerpt)
    return out


def find_candidate_loss_tables(gene_dir: Path) -> List[Path]:
    found: List[Path] = []
    by_name = {p.name: p for p in gene_dir.rglob("*.tsv")}
    for name in LOSS_FILE_PRIORITY:
        if name in by_name:
            found.append(by_name[name])
    # Add other potentially relevant files, but only if their names suggest
    # gene-level inference. This prevents unrelated assembly tables from being
    # interpreted as loss calls.
    for p in sorted(gene_dir.rglob("*.tsv")):
        n = p.name.lower()
        if p in found:
            continue
        if any(k in n for k in ("stem_loss", "loss_origin", "gene_level_sanity", "phylogenetic_gene_loss", "loss_timing")):
            found.append(p)
    return found


def classify_structured_table(path: Path, gene: str) -> Dict[str, Any]:
    """Classify only genuinely gene-level structured outputs.

    Deliberately conservative: species-state tables, event tables, and origin
    candidate tables are evidence but are NOT themselves treated as a final
    supported gene-loss call.  Only explicit stem-loss call / gene-level
    sanity outputs can promote a structured result to SUPPORTED_LOSS.
    """
    df = read_tsv(path)
    result = {
        "status": "NO_DECISIVE_STRUCTURED_CALL",
        "source": str(path),
        "detail": "",
        "rows": 0,
        "matched_rows": 0,
    }
    if df is None or df.empty:
        result["detail"] = "Unreadable or empty TSV."
        return result

    result["rows"] = len(df)
    name = path.name.lower()
    decisive_names = {
        "cetacean_stem_loss_call.tsv",
        "relax_assisted_stem_loss_call.tsv",
        "gene_level_sanity.tsv",
    }
    if name not in decisive_names:
        result["detail"] = (
            "Non-decisive structured output; retained as supporting evidence only. "
            "It was not used as a final gene-level loss call."
        )
        return result

    cols = {norm(c): c for c in df.columns}
    relevant = [
        c for n, c in cols.items()
        if any(k in n for k in ("loss", "stem", "call", "support", "status", "sanity"))
    ]
    if not relevant:
        result["detail"] = "Decisive filename but no loss/call/status-like column was found."
        return result

    positive_tokens = {
        "supported", "support", "positive", "true", "yes",
        "supported_loss", "supported_stem_loss", "stem_loss_supported",
    }
    negative_tokens = {
        "unsupported", "negative", "false", "no",
        "not_supported", "no_loss", "stem_loss_not_supported",
    }

    pos = neg = 0
    for c in relevant:
        for raw_value in df[c].fillna("").astype(str):
            value = norm(raw_value)
            if value in positive_tokens:
                pos += 1
            elif value in negative_tokens:
                neg += 1

    result["matched_rows"] = pos + neg
    if pos and not neg:
        result["status"] = "SUPPORTED_LOSS"
        result["detail"] = f"Explicit positive gene-level value found in {path.name}: {pos} value(s)."
    elif neg and not pos:
        result["status"] = "NO_SUPPORTED_LOSS"
        result["detail"] = f"Explicit negative gene-level value found in {path.name}: {neg} value(s)."
    elif pos and neg:
        result["status"] = "MIXED_STRUCTURED_EVIDENCE"
        result["detail"] = f"Conflicting explicit gene-level values found in {path.name}."
    else:
        result["detail"] = (
            f"{path.name} exists, but its values do not contain an explicit supported/unsupported token."
        )
    return result


def determine_loss_status(gene: str, gene_dir: Path) -> Dict[str, Any]:
    tables = find_candidate_loss_tables(gene_dir)
    positives = []
    negatives = []
    mixed = []
    evidence = []

    for p in tables:
        r = classify_structured_table(p, gene)
        evidence.append(r)
        if r["status"] == "SUPPORTED_LOSS":
            positives.append(r)
        elif r["status"] == "NO_SUPPORTED_LOSS":
            negatives.append(r)
        elif r["status"] == "MIXED_STRUCTURED_EVIDENCE":
            mixed.append(r)

    # Prefer explicit stem-loss call tables and other structured outputs.
    if positives and not negatives:
        best = positives[0]
        return {
            "gene": gene,
            "loss_status": "SUPPORTED_LOSS",
            "loss_source": best["source"],
            "loss_detail": best["detail"],
            "loss_evidence_excerpt": "",
            "structured_tables_checked": len(tables),
        }
    if positives and negatives:
        # Conflicting structured outputs should not be forced into a positive.
        return {
            "gene": gene,
            "loss_status": "LOSS_EVIDENCE_CONFLICT",
            "loss_source": "; ".join(x["source"] for x in positives[:3]),
            "loss_detail": "Conflicting structured gene/state-level outputs were found.",
            "loss_evidence_excerpt": "",
            "structured_tables_checked": len(tables),
        }

    report = gene_dir / "gene_loss_master_report.html"
    if report.exists():
        hr = parse_html_report(report, gene)
        return {
            "gene": gene,
            "loss_status": hr["status"],
            "loss_source": hr["source"],
            "loss_detail": hr["detail"],
            "loss_evidence_excerpt": hr["evidence_excerpt"],
            "structured_tables_checked": len(tables),
        }

    if mixed:
        return {
            "gene": gene,
            "loss_status": "LOSS_EVIDENCE_UNRESOLVED",
            "loss_source": mixed[0]["source"],
            "loss_detail": mixed[0]["detail"],
            "loss_evidence_excerpt": "",
            "structured_tables_checked": len(tables),
        }

    return {
        "gene": gene,
        "loss_status": "NO_GENE_LEVEL_LOSS_CALL_AVAILABLE",
        "loss_source": "",
        "loss_detail": "No decisive structured call and no gene_loss_master_report.html were available.",
        "loss_evidence_excerpt": "",
        "structured_tables_checked": len(tables),
    }


def candidate_files_for_gene(cne_root: Path, gene: str) -> List[Path]:
    found: List[Path] = []
    # Exact known gene-specific files first.
    for base in [cne_root, cne_root / "results_supported_stem_losses", cne_root / "results_35gene_phastCons"]:
        if not base.exists():
            continue
        for suffix in CNE_SUFFIXES:
            p = base / f"{gene}{suffix}"
            if p.exists():
                found.append(p)

    # Recursive filename discovery for gene-specific files.
    for p in cne_root.rglob("*.tsv"):
        if p in found:
            continue
        if p.name.startswith(gene + "_") or p.name.lower().startswith(gene.lower() + "_"):
            if any(k in p.name.lower() for k in ("phastcons", "conserved", "cne", "strong")):
                found.append(p)
    return sorted(set(found))


def parse_cne_table(path: Path, gene: str) -> List[Dict[str, Any]]:
    df = read_tsv(path)
    if df is None or df.empty:
        return []
    original_cols = list(df.columns)
    cols = {norm(c): c for c in original_cols}

    def get(row, *names):
        for n in names:
            if n in cols:
                return row[cols[n]]
        return ""

    rows: List[Dict[str, Any]] = []
    for idx, row in df.iterrows():
        chrom = str(get(row, "chrom", "chr", "chromosome")).strip()
        start = safe_int(get(row, "start", "region_start"))
        end = safe_int(get(row, "end", "region_end"))
        if not chrom or start is None or end is None:
            continue
        if end < start:
            start, end = end, start

        length = safe_int(get(row, "length"))
        if length is None:
            length = end - start + 1

        rows.append({
            "gene": gene,
            "cne_source": str(path),
            "candidate_row": int(idx) + 2,
            "candidate_type": "strong_candidate" if "strong" in path.name.lower() else "phastCons",
            "chrom": chrom,
            "start": start,
            "end": end,
            "length": length,
            "raw_segments": safe_int(get(row, "raw_segments")),
            "total_raw_bp": safe_int(get(row, "total_raw_bp")),
            "max_LOD": safe_float(get(row, "max_lod", "lod")),
            "max_score": safe_float(get(row, "max_score", "score")),
            "gap_expansion_bp": safe_int(get(row, "gap_expansion_bp")),
            "exon_overlap": str(get(row, "exon_overlap")).strip(),
            "region": str(get(row, "region")).strip(),
            "distance_to_gene": None,
            "relative_location": "UNKNOWN",
            "priority_score": None,
            "priority_tier": "UNRANKED",
        })
    return rows


def discover_gene_coordinates(cne_root: Path, gene: str, cne_files: Sequence[Path]) -> Dict[str, Any]:
    """Recover coordinates without querying an external annotation service."""
    candidates: List[Path] = []
    summary = cne_root / "results_supported_stem_losses" / "supported_stem_loss_phastCons_summary.tsv"
    if summary.exists():
        candidates.append(summary)
    priority = cne_root / "inputs" / "CNE_priority_gene_coordinates.tsv"
    if priority.exists():
        candidates.append(priority)
    loci = cne_root / "coordinates" / f"{gene}_loci.tsv"
    if loci.exists():
        candidates.append(loci)
    for p in cne_files:
        if p.name.lower().endswith("summary.tsv"):
            candidates.append(p)

    # Prefer exact gene rows and require chrom/start/end-like columns.
    for p in candidates:
        df = read_tsv(p)
        if df is None or df.empty:
            continue
        cols = {norm(c): c for c in df.columns}
        gene_col = next((cols[n] for n in cols if n in {"gene", "symbol", "gene_symbol"}), None)
        chrom_col = next((cols[n] for n in cols if n in {"chrom", "chr", "chromosome"}), None)
        start_col = next((cols[n] for n in cols if n in {"gene_start", "start", "transcript_start"}), None)
        end_col = next((cols[n] for n in cols if n in {"gene_end", "end", "transcript_end"}), None)
        if not (gene_col and chrom_col and start_col and end_col):
            continue
        hit = df[df[gene_col].astype(str).str.upper() == gene.upper()]
        if hit.empty:
            continue
        r = hit.iloc[0]
        start = safe_int(r[start_col])
        end = safe_int(r[end_col])
        if start is None or end is None:
            continue
        if end < start:
            start, end = end, start
        return {
            "gene": gene,
            "chrom": str(r[chrom_col]),
            "start": start,
            "end": end,
            "ensembl_id": str(r[cols["ensembl_id"]]) if "ensembl_id" in cols else "",
            "source": str(p),
        }
    return {"gene": gene, "chrom": "", "start": None, "end": None, "ensembl_id": "", "source": ""}


def annotate_coordinates(rows: List[Dict[str, Any]], gene_coord: Dict[str, Any]) -> None:
    gchrom = gene_coord.get("chrom", "")
    gs = gene_coord.get("start")
    ge = gene_coord.get("end")
    for r in rows:
        if not gchrom or gs is None or ge is None or r["chrom"] != gchrom:
            r["relative_location"] = "COORDINATE_SYSTEM_UNRESOLVED"
            continue
        s, e = r["start"], r["end"]
        if e < gs:
            r["relative_location"] = "GENOMIC_UPSTREAM"
            r["distance_to_gene"] = gs - e
        elif s > ge:
            r["relative_location"] = "GENOMIC_DOWNSTREAM"
            r["distance_to_gene"] = s - ge
        else:
            r["relative_location"] = "GENIC_OVERLAP"
            r["distance_to_gene"] = 0


def rank_candidates(rows: List[Dict[str, Any]]) -> None:
    if not rows:
        return
    df = pd.DataFrame(rows)

    def pct(col):
        if col not in df or df[col].notna().sum() == 0:
            return pd.Series([0.0] * len(df), index=df.index)
        x = pd.to_numeric(df[col], errors="coerce")
        if x.notna().sum() <= 1:
            return x.fillna(0).astype(float)
        return x.rank(pct=True, method="average").fillna(0)

    lod = pct("max_LOD")
    score = pct("max_score")
    length = pct("length")
    strong = df["candidate_type"].eq("strong_candidate").astype(float)

    dist = pd.to_numeric(df["distance_to_gene"], errors="coerce")
    if dist.notna().any():
        # 1 for overlap/closest, approaching 0 for distant candidates.
        distance_component = 1.0 / (1.0 + dist.fillna(dist.max() + 1) / 10000.0)
    else:
        distance_component = pd.Series([0.5] * len(df), index=df.index)

    total = 0.35 * strong + 0.25 * lod + 0.20 * score + 0.10 * length + 0.10 * distance_component
    df["priority_score"] = total

    for i, row in df.iterrows():
        score_v = float(row["priority_score"])
        is_strong = row["candidate_type"] == "strong_candidate"
        if is_strong and score_v >= 0.65:
            tier = "HIGH"
        elif score_v >= 0.55:
            tier = "MEDIUM"
        else:
            tier = "LOW"
        rows[i]["priority_score"] = round(score_v, 6)
        rows[i]["priority_tier"] = tier


def write_tsv(path: Path, rows: Sequence[Dict[str, Any]], columns: Optional[Sequence[str]] = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if columns is None:
        columns = list(rows[0].keys()) if rows else []
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in columns})


def discover_genes(results_root: Path) -> List[str]:
    if not results_root.exists():
        return []
    genes = []
    for p in sorted(results_root.iterdir()):
        if p.is_dir() and not p.name.startswith("_"):
            genes.append(p.name)
    return genes


def main() -> int:
    ap = argparse.ArgumentParser(description="Post-hoc v3.19 gene-loss and CNE analysis")
    ap.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    ap.add_argument("--results-dir", type=Path, default=None)
    ap.add_argument("--cne-dir", type=Path, default=None)
    ap.add_argument("--outdir", type=Path, default=None)
    ap.add_argument("--genes", default="", help="Comma-separated subset of genes")
    ap.add_argument("--audit", action="store_true", help="Run discovery/classification and write the same audit tables; no source files are changed")
    args = ap.parse_args()

    root = args.root
    results_root = args.results_dir or (root / "cetacean_gene_loss_results")
    cne_root = args.cne_dir or (root / "CNE_analysis")
    outdir = args.outdir or (cne_root / "results_85gene_v319")
    outdir.mkdir(parents=True, exist_ok=True)

    genes = discover_genes(results_root)
    if args.genes.strip():
        requested = [x.strip() for x in args.genes.split(",") if x.strip()]
        genes = [g for g in requested if g in genes]

    if not genes:
        print(f"ERROR: no gene directories found under {results_root}", file=sys.stderr)
        return 2

    print(f"Found {len(genes)} gene directories")
    print(f"Results root: {results_root}")
    print(f"CNE root:     {cne_root}")
    print(f"Output:       {outdir}")

    gene_rows = []
    loss_rows = []
    cne_rows: List[Dict[str, Any]] = []
    processing_rows = []
    missing_rows = []

    for n, gene in enumerate(genes, 1):
        gene_dir = results_root / gene
        print(f"[{n}/{len(genes)}] {gene}")
        loss = determine_loss_status(gene, gene_dir)
        loss_rows.append(loss)

        # CNE discovery is performed for every gene so that an existing CNE
        # result is never hidden merely because loss status is unresolved.
        cne_files = candidate_files_for_gene(cne_root, gene)
        coord = discover_gene_coordinates(cne_root, gene, cne_files)

        gene_cnes: List[Dict[str, Any]] = []
        for p in cne_files:
            gene_cnes.extend(parse_cne_table(p, gene))
        # Exact duplicate rows from multiple aliases/files are retained only if
        # their source differs; identical source/coordinates are deduplicated.
        unique = {}
        for r in gene_cnes:
            key = (r["gene"], r["cne_source"], r["chrom"], r["start"], r["end"])
            unique[key] = r
        gene_cnes = list(unique.values())
        annotate_coordinates(gene_cnes, coord)
        rank_candidates(gene_cnes)
        cne_rows.extend(gene_cnes)

        if gene_cnes:
            cne_status = "CNE_AVAILABLE"
        elif cne_files:
            cne_status = "CNE_FILES_FOUND_BUT_NO_PARSEABLE_REGIONS"
        else:
            cne_status = "NEEDS_CONSERVATION_RUN"

        if loss["loss_status"] == "SUPPORTED_LOSS":
            analysis_priority = "ANALYZE_CNE"
        elif loss["loss_status"] in {"LOSS_EVIDENCE_CONFLICT", "LOSS_EVIDENCE_UNRESOLVED", "REPORT_SAYS_LOSS_BUT_SECTION_UNCLEAR"}:
            analysis_priority = "REVIEW_LOSS_CALL"
        else:
            analysis_priority = "LOWER_PRIORITY"

        gene_rows.append({
            "gene": gene,
            "loss_status": loss["loss_status"],
            "loss_source": loss["loss_source"],
            "loss_detail": loss["loss_detail"],
            "ensembl_id": coord.get("ensembl_id", ""),
            "gene_chrom": coord.get("chrom", ""),
            "gene_start": coord.get("start", ""),
            "gene_end": coord.get("end", ""),
            "gene_coordinate_source": coord.get("source", ""),
            "cne_status": cne_status,
            "cne_source_count": len(cne_files),
            "cne_candidate_count": len(gene_cnes),
            "cne_high_count": sum(r["priority_tier"] == "HIGH" for r in gene_cnes),
            "analysis_priority": analysis_priority,
        })

        if not cne_files:
            missing_rows.append({
                "gene": gene,
                "missing_type": "CONSERVATION_INPUT",
                "status": "NEEDS_CONSERVATION_RUN",
                "detail": "No gene-specific CNE/phastCons result file was found. This is NOT evidence that the gene has no CNEs.",
            })
        if coord.get("start") is None:
            missing_rows.append({
                "gene": gene,
                "missing_type": "GENE_COORDINATES",
                "status": "COORDINATES_UNRESOLVED",
                "detail": "No compatible existing gene-coordinate table was found; distance/location ranking is therefore limited.",
            })
        if loss["loss_status"] != "SUPPORTED_LOSS":
            missing_rows.append({
                "gene": gene,
                "missing_type": "LOSS_CALL_REVIEW",
                "status": loss["loss_status"],
                "detail": loss["loss_detail"],
            })

        processing_rows.append({
            "gene": gene,
            "gene_directory": str(gene_dir),
            "loss_status": loss["loss_status"],
            "structured_tables_checked": loss["structured_tables_checked"],
            "cne_files_found": len(cne_files),
            "cne_regions_parsed": len(gene_cnes),
            "coordinate_status": "RESOLVED" if coord.get("start") is not None else "UNRESOLVED",
            "status": "OK",
        })

    # Stable output schemas.
    write_tsv(outdir / "gene_summary.tsv", gene_rows, [
        "gene", "loss_status", "loss_source", "loss_detail", "ensembl_id",
        "gene_chrom", "gene_start", "gene_end", "gene_coordinate_source",
        "cne_status", "cne_source_count", "cne_candidate_count", "cne_high_count",
        "analysis_priority",
    ])
    write_tsv(outdir / "gene_loss_status.tsv", loss_rows, [
        "gene", "loss_status", "loss_source", "loss_detail",
        "loss_evidence_excerpt", "structured_tables_checked",
    ])

    cne_cols = [
        "gene", "cne_source", "candidate_row", "candidate_type", "chrom", "start", "end",
        "length", "raw_segments", "total_raw_bp", "max_LOD", "max_score", "gap_expansion_bp",
        "exon_overlap", "region", "distance_to_gene", "relative_location", "priority_score",
        "priority_tier",
    ]
    write_tsv(outdir / "all_cne_candidates.tsv", cne_rows, cne_cols)
    high = [r for r in cne_rows if r["priority_tier"] == "HIGH"]
    high.sort(key=lambda r: (r["gene"], -(r["priority_score"] or 0)))
    write_tsv(outdir / "high_priority_cne_candidates.tsv", high, cne_cols)
    write_tsv(outdir / "processing_status.tsv", processing_rows)
    write_tsv(outdir / "missing_inputs.tsv", missing_rows)

    # A compact manifest makes the analysis reproducible without changing any
    # source pipeline outputs.
    counts = defaultdict(int)
    for r in gene_rows:
        counts[r["loss_status"]] += 1
    manifest = [
        f"script_version\t{VERSION}",
        f"root\t{root}",
        f"gene_loss_results\t{results_root}",
        f"cne_root\t{cne_root}",
        f"output_directory\t{outdir}",
        f"genes_analyzed\t{len(genes)}",
        f"cne_regions_total\t{len(cne_rows)}",
        f"high_priority_cne_regions\t{len(high)}",
        "",
        "LOSS_STATUS_COUNTS",
    ]
    for k in sorted(counts):
        manifest.append(f"{k}\t{counts[k]}")
    manifest += [
        "",
        "INTERPRETATION_RULES",
        "event-level loss support was NOT promoted to gene-level loss",
        "missing CNE/phastCons files were labelled NEEDS_CONSERVATION_RUN, not NO_CNE",
        "coordinate distances are only calculated when chromosome and gene coordinates are compatible",
        "source files were read only; no previous pipeline script was modified or executed",
    ]
    (outdir / "run_manifest.txt").write_text("\n".join(manifest) + "\n")

    print("\n=== SUMMARY ===")
    print(f"Genes analysed:              {len(genes)}")
    for k in sorted(counts):
        print(f"{k:35s} {counts[k]}")
    print(f"CNE candidate regions:        {len(cne_rows)}")
    print(f"High-priority CNE regions:    {len(high)}")
    print(f"Output directory:             {outdir}")
    print("\nNo source v3.19/CNE file was modified.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
