#!/usr/bin/env python3
"""
Cetacean stem-lineage gene-loss and comparative-genomics pipeline (v3).

Built on the generalized v2 evidence engine below.

Given a protein-coding gene symbol and an NCBI taxonomic group, this pipeline:
  1. resolves the target taxon with NCBI Datasets;
  2. discovers all current genome assemblies in that taxon and records assembly QC metadata;
  3. automatically finds high-quality orthologous transcript/CDS records in phylogenetically
     close species, rejects partial/incomplete/suspicious references, and derives coding exons;
  4. uses one primary reference for a stable coordinate system and optional additional close
     references as rescue queries for divergent targets;
  5. downloads and analyzes target genomes one at a time, conservatively reconstructing exons
     and calling substitutions, premature stops, start/stop loss, frameshifting/in-frame indels,
     candidate exon loss, splice-site changes, assembly gaps, and repeat insertions;
  6. aggregates assembly results to species consensus and maps shared events onto an NCBI
     Taxonomy-derived topology or a user-supplied Newick tree; and
  7. writes compact TSV/JSON/FASTA outputs plus a self-contained HTML report.

The pipeline is deliberately conservative: failure to recover sequence is not called biological
gene loss without coherent flanking/locus evidence and an assembled low-N genomic interval.

Required external programs for a full run:
  - datasets (NCBI Datasets CLI)
  - blastn (NCBI BLAST+)
Optional but strongly recommended for cetacean mode:
  - MACSE (multi-species codon/event alignment and RELAX input)
  - miniprot (protein-to-genome locus/event validation)
  - RepeatMasker
  - dustmasker

Python packages: pandas, biopython

Typical use:
  python gene_taxon_comparative_pipeline.py \
      --gene GPRC6A --taxon Ruminantia --outdir GPRC6A_Ruminantia --resume

Small validation run:
  python gene_taxon_comparative_pipeline.py \
      --gene GPRC6A --taxon Ruminantia --outdir test --max-assemblies 3 --resume
"""

from __future__ import annotations

import argparse
import csv
import difflib
import gzip
import hashlib
import html
import json
import logging
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import textwrap
import time
import zipfile
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple, Any

import pandas as pd
from Bio import Phylo, SeqIO
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner


VERSION = "3.20.0-cetacean"
BLAST_COLUMNS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qseq", "sseq",
]
DNA = set("ACGT")
DNA_N = set("ACGTN")

# v3.17 optional TOGA/CESAR-inspired evidence layers.  These are deliberately
# independent of the BLAST-gap discovery path so one noisy aligner cannot both
# create and validate the same lesion.
CESAR2_QC_SCHEMA_VERSION = "v3.17-cesar2-gene-aware-v1"
WIDE_SYNTENY_SCHEMA_VERSION = "v3.17-wide-locus-synteny-v1"
READING_FRAME_SCHEMA_VERSION = "v3.17-toga-reading-frame-v1"
MULTIREF_PROJECTION_SCHEMA_VERSION = "v3.19-multireference-projection-v1"
SPLICEAI_QC_SCHEMA_VERSION = "v3.19-spliceai-splice-rescue-v1"
ISOFORM_QC_SCHEMA_VERSION = "v3.19-isoform-aware-gene-state-v1"
COPY_AUDIT_SCHEMA_VERSION = "v3.19-paralog-copy-audit-v1"
GENE_FAMILY_SCHEMA_VERSION = "v3.20-gene-family-orthology-v1"
ORTHOLOGY_CONFIDENCE_SCHEMA_VERSION = "v3.20-orthology-loss-confidence-v1"
UNKNOWN_RESCUE_SCHEMA_VERSION = "v3.20-reason-specific-rescue-v1"
READ_VALIDATION_SCHEMA_VERSION = "v3.20-short-read-validation-v1"


# -----------------------------------------------------------------------------
# Utilities
# -----------------------------------------------------------------------------

def safe_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s)).strip("_") or "unnamed"


def anchor_id(s: str) -> str:
    return safe_name(s).lower()


def run_cmd(cmd: Sequence[str], *, cwd: Optional[Path] = None,
            stdout=None, stderr=None, check: bool = True) -> subprocess.CompletedProcess:
    logging.debug("RUN: %s", " ".join(map(str, cmd)))
    return subprocess.run(
        list(map(str, cmd)), cwd=str(cwd) if cwd else None,
        stdout=stdout, stderr=stderr, check=check, text=False,
    )


def require_exe(name: str, required: bool = True) -> Optional[str]:
    p = shutil.which(name)
    if not p and required:
        raise RuntimeError(f"Required executable not found on PATH: {name}")
    return p


def md5_text(s: str) -> str:
    return hashlib.md5(s.encode("utf-8")).hexdigest()


def median_or_nan(xs: Iterable[float]) -> float:
    vals = [float(x) for x in xs if x is not None and not pd.isna(x)]
    return statistics.median(vals) if vals else float("nan")


def mean_or_nan(xs: Iterable[float]) -> float:
    vals = [float(x) for x in xs if x is not None and not pd.isna(x)]
    return statistics.mean(vals) if vals else float("nan")


def frac(n: int, d: int) -> float:
    return n / d if d else float("nan")


def reverse_complement(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def species_key(name: str) -> str:
    """Collapse subspecies/infraspecific labels to binomial; retain hybrids as explicit labels."""
    name = str(name).strip()
    if " x " in name or " × " in name:
        return name.replace(" × ", " x ")
    p = name.split()
    return " ".join(p[:2]) if len(p) >= 2 else name


def confidence_grade(score: float) -> str:
    if score >= 0.85:
        return "HIGH"
    if score >= 0.65:
        return "MEDIUM"
    if score >= 0.40:
        return "LOW"
    return "UNRESOLVED"


def truthy(v: Any) -> bool:
    if isinstance(v, bool):
        return v
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return False
    return str(v).strip().lower() in {"1", "true", "yes", "y", "t"}


def quote_tsv(v: Any) -> Any:
    if isinstance(v, (dict, list, tuple)):
        return json.dumps(v, sort_keys=True)
    return v


# -----------------------------------------------------------------------------
# Generalized NCBI discovery, reference selection, QC, and taxonomy topology
# -----------------------------------------------------------------------------

SUSPICIOUS_REFERENCE_RE = re.compile(
    r"(?:partial|incomplete|low[- ]quality|pseudogene|unverified|truncat(?:ed|ion)|fragment|frameshift)",
    re.I,
)



# -----------------------------------------------------------------------------
# NCBI annotation-exception interpretation (v3.12)
# -----------------------------------------------------------------------------

_ANN_DISCREPANCY_PATTERNS = (
    "annotated by transcript or proteomic data",
    "unclassified translation discrepancy",
    "unclassified transcription discrepancy",
    "translation discrepancy",
    "transcription discrepancy",
    "mismatches in translation",
    "mismatches in transcription",
    "artificial frameshift",
    "assembly error",
    "sequence discrepancy",
)
_ANN_BIOLOGICAL_EXCEPTION_PATTERNS = (
    "ribosomal slippage",
    "rna editing",
    "trans-splicing",
    "rearrangement required for product",
    "selenocysteine",
    "pyrrolysine",
)


def _annotation_metadata_values(obj: Any, path: str = "") -> List[Tuple[str, str]]:
    """Collect non-empty exception/partial/pseudo/note-like metadata recursively.

    NCBI Datasets JSON field names vary across CLI/protobuf versions, so this deliberately
    keys on normalized field names instead of a single schema. Only non-empty scalar values
    are returned; an empty ``exception`` field therefore does not create a false flag.
    """
    out: List[Tuple[str, str]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            kp = f"{path}.{k}" if path else str(k)
            nk = _json_key_norm(k)
            interesting = any(x in nk for x in (
                "exception", "translexcept", "translationexception", "partial", "pseudo",
                "pseudogene", "note", "comment", "qualifier", "frameshift"
            ))
            if isinstance(v, (dict, list)):
                out.extend(_annotation_metadata_values(v, kp))
            elif v not in (None, "", False, [], {}):
                sv = str(v).strip()
                if interesting and sv and sv.lower() not in {"false", "none", "null", "0"}:
                    out.append((kp, sv))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            out.extend(_annotation_metadata_values(v, f"{path}[{i}]"))
    return out


def _annotation_exception_profile(*objects: Any, extra_text: Sequence[str] = ()) -> Dict[str, Any]:
    """Classify annotation exceptions by their relevance to gene-loss inference.

    CLEAN_INTACT and known BIOLOGICAL_EXCEPTION models may veto a loss when the locus is
    otherwise strongly concordant. EXCEPTION_RESCUED/UNCLASSIFIED, PARTIAL and PSEUDO models
    remain useful locus/transcript evidence but are never hard intact vetoes.
    """
    vals: List[Tuple[str, str]] = []
    for obj in objects:
        vals.extend(_annotation_metadata_values(obj))
    for t in extra_text or ():
        if t:
            vals.append(("description", str(t)))
    joined = " | ".join(f"{k}={v}" for k, v in vals)
    low = joined.lower()
    details = []
    discrepancy = [x for x in _ANN_DISCREPANCY_PATTERNS if x in low]
    biological = [x for x in _ANN_BIOLOGICAL_EXCEPTION_PATTERNS if x in low]
    has_exception_key = any("exception" in _json_key_norm(k) for k, _ in vals)
    has_transl_except = any("translexcept" in _json_key_norm(k) or "translationexception" in _json_key_norm(k) for k, _ in vals)
    pseudo = any(
        ("pseudo" in _json_key_norm(k) and str(v).strip().lower() not in {"false", "0", "none", ""})
        or "pseudogene" in str(v).lower()
        for k, v in vals
    )
    partial = any(
        "partial" in _json_key_norm(k) and str(v).strip().lower() not in {"false", "0", "none", ""}
        for k, v in vals
    )
    # transl_except=(...,aa:Sec/Pyl) is a known biological recoding case. aa:OTHER is the
    # classic RefSeq accommodation for a genomic stop/discrepancy and cannot be an intact veto.
    transl_text = " | ".join(v for k, v in vals if "translexcept" in _json_key_norm(k) or "translationexception" in _json_key_norm(k)).lower()
    transl_biological = bool(re.search(r"aa\s*[:=]\s*(?:sec|selenocysteine|pyl|pyrrolysine)", transl_text, re.I))
    transl_discrepancy = bool(re.search(r"aa\s*[:=]\s*other", transl_text, re.I))

    if pseudo:
        cls = "NONINTACT_PSEUDO_ANNOTATION"; can_veto = False
        details.append("pseudo/pseudogene annotation")
    elif partial:
        cls = "PARTIAL_ANNOTATION"; can_veto = False
        details.append("partial annotation")
    elif discrepancy or transl_discrepancy:
        cls = "EXCEPTION_RESCUED"; can_veto = False
        details.extend(discrepancy)
        if transl_discrepancy: details.append("transl_except aa:OTHER")
    elif biological or transl_biological:
        cls = "BIOLOGICAL_EXCEPTION"; can_veto = True
        details.extend(biological)
        if transl_biological: details.append("biological transl_except (Sec/Pyl)")
    elif has_exception_key or has_transl_except:
        cls = "EXCEPTION_UNCLASSIFIED"; can_veto = False
        details.append("unclassified NCBI exception/transl_except")
    else:
        cls = "CLEAN_INTACT"; can_veto = True

    return {
        "annotation_exception_present": cls != "CLEAN_INTACT",
        "annotation_exception_class": cls,
        "annotation_exception_details": "; ".join(dict.fromkeys(details)),
        "annotation_exception_raw": joined[:12000],
        "annotation_transl_except_present": bool(has_transl_except),
        "annotation_partial": bool(partial),
        "annotation_pseudo": bool(pseudo),
        "annotation_can_veto_loss": bool(can_veto),
    }


def _merge_annotation_exception_profiles(*profiles: Dict[str, Any]) -> Dict[str, Any]:
    """Merge product-report and assembly-GFF exception evidence conservatively."""
    ps = [p for p in profiles if isinstance(p, dict) and p]
    if not ps:
        return _annotation_exception_profile()
    priority = {
        "NONINTACT_PSEUDO_ANNOTATION": 70,
        "EXCEPTION_RESCUED": 60,
        "PARTIAL_ANNOTATION": 50,
        "ASSEMBLY_ACCOMMODATED": 45,
        "EXCEPTION_UNCLASSIFIED": 40,
        "BIOLOGICAL_EXCEPTION": 20,
        "CLEAN_INTACT": 10,
    }
    chosen = max(ps, key=lambda x: priority.get(str(x.get("annotation_exception_class", "")), 0))
    cls = str(chosen.get("annotation_exception_class", "CLEAN_INTACT"))
    details = []
    raws = []
    for x in ps:
        d = str(x.get("annotation_exception_details", "") or "")
        if d: details.extend([z.strip() for z in d.split(";") if z.strip()])
        raw = str(x.get("annotation_exception_raw", "") or "")
        if raw: raws.append(raw)
    return {
        "annotation_exception_present": any(truthy(x.get("annotation_exception_present")) for x in ps),
        "annotation_exception_class": cls,
        "annotation_exception_details": "; ".join(dict.fromkeys(details)),
        "annotation_exception_raw": " || ".join(raws)[:16000],
        "annotation_transl_except_present": any(truthy(x.get("annotation_transl_except_present")) for x in ps),
        "annotation_partial": any(truthy(x.get("annotation_partial")) for x in ps),
        "annotation_pseudo": any(truthy(x.get("annotation_pseudo")) for x in ps),
        "annotation_can_veto_loss": cls in {"CLEAN_INTACT", "BIOLOGICAL_EXCEPTION"},
    }


def _parse_gff3_attrs(s: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for bit in str(s).strip().split(";"):
        if not bit:
            continue
        if "=" in bit:
            k, v = bit.split("=", 1)
        elif " " in bit:
            k, v = bit.split(" ", 1)
        else:
            k, v = bit, ""
        out[str(k).strip()] = urllib.parse.unquote(str(v).strip().strip('"'))
    return out


def _cached_assembly_gff3(accession: str, datasets_exe: Optional[str], cache_root: Optional[Path]) -> Optional[Path]:
    """Download/cache only the NCBI GFF3 annotation for an assembly (no genome sequence)."""
    if not accession or not datasets_exe or cache_root is None:
        return None
    adir = Path(cache_root) / "annotation_gff3" / safe_name(accession)
    gz = adir / "genomic.gff.gz"
    if gz.exists() and gz.stat().st_size > 200:
        return gz
    adir.mkdir(parents=True, exist_ok=True)
    zpath = adir / "gff3.part.zip"
    zpath.unlink(missing_ok=True)
    cmd = [datasets_exe, "download", "genome", "accession", accession,
           "--include", "gff3", "--filename", str(zpath), "--no-progressbar"]
    cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    if cp.returncode != 0 or not _zip_is_valid(zpath):
        logging.warning("GFF3 exception audit unavailable for %s: %s", accession, (cp.stderr or cp.stdout or "")[-800:])
        zpath.unlink(missing_ok=True)
        return None
    try:
        with zipfile.ZipFile(zpath) as zf:
            members = [n for n in zf.namelist() if n.lower().endswith("genomic.gff") or n.lower().endswith(".gff3")]
            if not members:
                return None
            tmp = gz.with_suffix(gz.suffix + ".part")
            with zf.open(members[0]) as src, gzip.open(tmp, "wb") as dst:
                shutil.copyfileobj(src, dst)
            os.replace(tmp, gz)
        return gz
    except Exception as e:
        logging.warning("Could not cache GFF3 for %s: %s", accession, e)
        return None
    finally:
        zpath.unlink(missing_ok=True)


def _gff3_gene_exception_profile(gff_gz: Optional[Path], gene_symbol: str,
                                 gene_id: Any = None, transcript_acc: str = "",
                                 protein_acc: str = "") -> Dict[str, Any]:
    """Inspect assembly GFF3 features for exception/transl_except/partial/pseudo evidence."""
    if not gff_gz or not Path(gff_gz).exists():
        p = _annotation_exception_profile()
        p.update({"annotation_gff_audit_status": "NOT_AVAILABLE", "annotation_microintron_overlap_count": 0})
        return p
    sym = str(gene_symbol or "").lower()
    gid = str(gene_id or "").strip()
    tx0 = str(transcript_acc or "").split(".")[0]
    pp0 = str(protein_acc or "").split(".")[0]
    selected: List[Tuple[str, int, int, str, Dict[str, str]]] = []
    meta_objects: List[Dict[str, Any]] = []
    try:
        with gzip.open(gff_gz, "rt", errors="replace") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                fs = line.rstrip("\n").split("\t")
                if len(fs) < 9:
                    continue
                attrs = _parse_gff3_attrs(fs[8])
                blob = " ".join([
                    attrs.get("gene", ""), attrs.get("Name", ""), attrs.get("gene_synonym", ""),
                    attrs.get("Dbxref", ""), attrs.get("transcript_id", ""), attrs.get("protein_id", ""),
                    attrs.get("ID", ""), attrs.get("Parent", ""), attrs.get("product", ""),
                ]).lower()
                match = False
                if sym and re.search(rf"(?:^|[^a-z0-9]){re.escape(sym)}(?:$|[^a-z0-9])", blob):
                    match = True
                if gid and f"geneid:{gid}" in blob:
                    match = True
                if tx0 and tx0.lower() in blob:
                    match = True
                if pp0 and pp0.lower() in blob:
                    match = True
                if not match:
                    continue
                try:
                    st, en = int(fs[3]), int(fs[4])
                except Exception:
                    st = en = 0
                selected.append((fs[2], st, en, fs[6], attrs))
                meta_objects.append(attrs)
    except Exception as e:
        p = _annotation_exception_profile()
        p.update({"annotation_gff_audit_status": f"ERROR:{type(e).__name__}", "annotation_microintron_overlap_count": 0})
        return p

    extra = []
    for _, _, _, _, a in selected:
        for k in ("exception", "transl_except", "Note", "note", "partial", "pseudo", "pseudogene", "start_range", "end_range"):
            if a.get(k):
                extra.append(f"{k}={a.get(k)}")
    prof = _annotation_exception_profile(*meta_objects, extra_text=extra)

    # Detect the short overlaps/micro-introns NCBI can use to restore frame across putative
    # assembly errors. This is supportive of an accommodation, not proof of gene loss.
    cds_by_parent: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    for typ, st, en, strand, a in selected:
        if str(typ).lower() != "cds":
            continue
        parent = a.get("Parent") or a.get("transcript_id") or transcript_acc or "CDS"
        cds_by_parent[parent].append((min(st, en), max(st, en), strand))
    micro = 0
    for segs in cds_by_parent.values():
        segs = sorted(segs)
        for (a0, a1, _), (b0, b1, _) in zip(segs, segs[1:]):
            gap = b0 - a1 - 1
            if -3 <= gap <= 3:
                micro += 1
    if micro and prof.get("annotation_exception_class") == "CLEAN_INTACT":
        prof["annotation_exception_class"] = "ASSEMBLY_ACCOMMODATED"
        prof["annotation_exception_present"] = True
        prof["annotation_can_veto_loss"] = False
        prof["annotation_exception_details"] = (str(prof.get("annotation_exception_details", "")) + "; " if prof.get("annotation_exception_details") else "") + f"{micro} CDS micro-intron/overlap accommodation(s)"
    prof.update({
        "annotation_gff_audit_status": "OK" if selected else "GENE_NOT_FOUND_IN_GFF",
        "annotation_gff_feature_count": len(selected),
        "annotation_microintron_overlap_count": micro,
        "annotation_gff_path": str(gff_gz),
    })
    return prof

def _as_int(v: Any, default: Optional[int] = None) -> Optional[int]:
    try:
        if v is None or v == "":
            return default
        return int(v)
    except (TypeError, ValueError):
        try:
            return int(float(v))
        except (TypeError, ValueError):
            return default


def _as_float(v: Any, default: float = float("nan")) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _json_key_norm(x: Any) -> str:
    """Normalize NCBI JSON/proto field names across camelCase and snake_case.

    NCBI Datasets may expose the same protobuf field as, for example,
    ``assemblyLevel`` in a data-report JSONL file and ``assembly_level`` in
    CLI/API JSON.  Matching on a punctuation-free lower-case key keeps the
    parser schema-tolerant without changing the biological logic.
    """
    return re.sub(r"[^a-z0-9]+", "", str(x).lower())


def _dict_get_ci(d: Any, *names: str, default=None):
    if not isinstance(d, dict):
        return default
    normalized = {_json_key_norm(k): k for k in d}
    for n in names:
        k = normalized.get(_json_key_norm(n))
        if k is not None:
            return d[k]
    return default


def _recursive_first(obj: Any, names: Sequence[str], default=None):
    wanted = {_json_key_norm(n) for n in names}
    if isinstance(obj, dict):
        # Prefer a field at the current level before descending.
        for k, v in obj.items():
            if _json_key_norm(k) in wanted and v not in (None, "", [], {}):
                return v
        for v in obj.values():
            hit = _recursive_first(v, names, None)
            if hit not in (None, "", [], {}):
                return hit
    elif isinstance(obj, list):
        for v in obj:
            hit = _recursive_first(v, names, None)
            if hit not in (None, "", [], {}):
                return hit
    return default


def _recursive_dict(obj: Any, names: Sequence[str]) -> Dict[str, Any]:
    wanted = {_json_key_norm(n) for n in names}
    if isinstance(obj, dict):
        # Prefer a matching dictionary at the current level before descending.
        for k, v in obj.items():
            if _json_key_norm(k) in wanted and isinstance(v, dict):
                return v
        for v in obj.values():
            hit = _recursive_dict(v, names)
            if hit:
                return hit
    elif isinstance(obj, list):
        for v in obj:
            hit = _recursive_dict(v, names)
            if hit:
                return hit
    return {}


def _iter_report_objects(text: str) -> List[Dict[str, Any]]:
    """Parse either JSON Lines or the ordinary Datasets JSON envelope."""
    text = (text or "").strip()
    if not text:
        return []
    rows: List[Dict[str, Any]] = []
    ok_jsonl = True
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            x = json.loads(line)
            if isinstance(x, dict):
                rows.append(x)
            elif isinstance(x, list):
                rows.extend(v for v in x if isinstance(v, dict))
        except json.JSONDecodeError:
            ok_jsonl = False
            break
    if ok_jsonl and rows:
        return rows
    try:
        obj = json.loads(text)
    except json.JSONDecodeError as e:
        raise ValueError(f"Could not parse NCBI Datasets JSON output: {e}") from e
    if isinstance(obj, list):
        return [x for x in obj if isinstance(x, dict)]
    if isinstance(obj, dict):
        for key in ("reports", "genes", "assemblies", "taxonomy_nodes", "nodes"):
            v = obj.get(key)
            if isinstance(v, list):
                return [x for x in v if isinstance(x, dict)]
        return [obj]
    return []


def datasets_json(datasets_exe: str, args: Sequence[str], *, retries: int = 3,
                  backoff: float = 3.0, allow_failure: bool = False) -> List[Dict[str, Any]]:
    """Run an NCBI Datasets summary command robustly and return report objects."""
    cmd = [datasets_exe, *map(str, args)]
    if "--as-json-lines" not in cmd:
        cmd.append("--as-json-lines")
    last = ""
    for attempt in range(1, retries + 1):
        cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, check=False)
        if cp.returncode == 0:
            try:
                return _iter_report_objects(cp.stdout)
            except Exception as e:
                last = f"JSON parse failure: {e}"
        else:
            last = (cp.stderr or cp.stdout or f"exit={cp.returncode}").strip()[-4000:]
            # Older Datasets builds may not support JSON Lines on every subcommand.
            if "unknown flag" in last.lower() and "as-json-lines" in last.lower():
                cmd = [x for x in cmd if x != "--as-json-lines"]
                continue
        if attempt < retries:
            time.sleep(backoff * attempt)
    if allow_failure:
        logging.warning("NCBI Datasets command failed: %s | %s", " ".join(cmd), last)
        return []
    raise RuntimeError(f"NCBI Datasets command failed: {' '.join(cmd)} | {last}")


def taxonomy_record_name(rec: Dict[str, Any]) -> str:
    node = _recursive_dict(rec, ["taxonomy"]) or rec
    cur = _dict_get_ci(node, "currentScientificName", "scientificName", default=None)
    if isinstance(cur, dict):
        return str(_dict_get_ci(cur, "name", default="") or "")
    if isinstance(cur, str):
        return cur
    v = _recursive_first(node, ["organismName", "taxname"], "")
    return str(v or "")


def resolve_taxon(taxon: str, datasets_exe: str) -> Dict[str, Any]:
    rows = datasets_json(datasets_exe, ["summary", "taxonomy", "taxon", taxon])
    if not rows:
        raise RuntimeError(f"NCBI Taxonomy did not resolve target taxon: {taxon}")
    # Prefer an exact scientific/current name match, then the first result.
    def tname(r):
        return taxonomy_record_name(r)
    exact = [r for r in rows if tname(r).lower() == taxon.lower()]
    rec = exact[0] if exact else rows[0]
    tid = _as_int(_recursive_first(rec, ["taxId", "tax_id", "taxonomyId"]))
    if tid is None:
        raise RuntimeError(f"Resolved taxonomy record lacks a TaxID for {taxon}")
    parents = _recursive_first(rec, ["parents"], []) or []
    parents = [_as_int(x) for x in parents]
    parents = [x for x in parents if x is not None]
    # Normalize lineage to root -> parent -> self when possible.
    if len(parents) >= 2 and parents[0] != 1 and parents[-1] == 1:
        parents = list(reversed(parents))
    lineage = parents + ([tid] if not parents or parents[-1] != tid else [])
    return {
        "tax_id": tid,
        "name": tname(rec) or taxon,
        "rank": str(_recursive_first(rec, ["rank"], "")),
        "lineage": lineage,
        "raw": rec,
    }


def parse_genome_report(rec: Dict[str, Any]) -> Dict[str, Any]:
    org = _recursive_dict(rec, ["organism", "org"])
    asm = _recursive_dict(rec, ["assemblyInfo", "assembly_info", "assembly"])
    stats = _recursive_dict(rec, ["assemblyStats", "assembly_stats", "stats"])
    acc = _recursive_first(rec, ["accession", "assemblyAccession", "assembly_accession"], "")
    organism = _dict_get_ci(org, "organismName", "name", "scientificName", default="") or \
               _recursive_first(rec, ["organismName", "organism_name", "scientificName"], "")
    taxid = _dict_get_ci(org, "taxId", "tax_id", default=None)
    if taxid is None:
        taxid = _recursive_first(rec, ["taxId", "tax_id", "organismTaxId"], None)
    paired = _dict_get_ci(asm, "pairedAssembly", "pairedAssemblyAccession", "paired_assembly_accession", default="")
    if isinstance(paired, dict):
        paired = _recursive_first(paired, ["accession", "assemblyAccession"], "")
    # Optional sample/project provenance is useful for deciding whether an "alternate assembly"
    # is genuinely independent. RefSeq/GenBank mirrors of the same assembly are not replication.
    biosample = _recursive_first(asm, ["biosample", "bioSample", "biosampleAccession", "bioSampleAccession"], "")
    if isinstance(biosample, dict):
        biosample = _recursive_first(biosample, ["accession", "bioSampleAccession", "biosampleAccession"], "")
    if not biosample:
        biosample = _recursive_first(rec, ["biosample", "bioSample", "biosampleAccession", "bioSampleAccession"], "")
        if isinstance(biosample, dict):
            biosample = _recursive_first(biosample, ["accession", "bioSampleAccession", "biosampleAccession"], "")
    bioproject = _recursive_first(asm, ["bioprojectAccession", "bioProjectAccession", "bioproject"], "")
    if isinstance(bioproject, dict):
        bioproject = _recursive_first(bioproject, ["accession", "bioProjectAccession", "bioprojectAccession"], "")
    if not bioproject:
        bioproject = _recursive_first(rec, ["bioprojectAccession", "bioProjectAccession", "bioproject"], "")
        if isinstance(bioproject, dict):
            bioproject = _recursive_first(bioproject, ["accession", "bioProjectAccession", "bioprojectAccession"], "")
    atyp = _dict_get_ci(asm, "atypical", "isAtypical", default=False)
    if isinstance(atyp, dict):
        atyp = _recursive_first(atyp, ["isAtypical", "atypical"], False)
    source = _recursive_first(rec, ["sourceDatabase", "source_database"], "")
    if isinstance(source, dict):
        source = _recursive_first(source, ["name", "source"], "")
    out = {
        "Assembly Accession": str(acc or ""),
        "Organism Name": str(organism or ""),
        "Species Key": species_key(str(organism or "")),
        "Organism TaxID": _as_int(taxid),
        "Assembly Name": str(_dict_get_ci(asm, "assemblyName", "name", default="") or ""),
        "Assembly Level": str(_dict_get_ci(asm, "assemblyLevel", "assembly_level", "level", default="") or ""),
        "Assembly Release Date": str(_dict_get_ci(asm, "releaseDate", "release_date", default="") or ""),
        "Assembly Paired Assembly Accession": str(paired or ""),
        "Assembly BioSample Accession": str(biosample or ""),
        "Assembly BioProject Accession": str(bioproject or ""),
        "RefSeq Category": str(_dict_get_ci(asm, "refseqCategory", "refSeqCategory", "refseq_category", default="") or ""),
        "Assembly Status": str(_dict_get_ci(asm, "assemblyStatus", "assembly_status", "status", default="") or ""),
        "Atypical": bool(atyp),
        "Source Database": str(source or ""),
        "Total Sequence Length": _as_int(_dict_get_ci(stats, "totalSequenceLength", "total_sequence_length", "total_sequence_len", default=None)),
        "Contig N50": _as_int(_dict_get_ci(stats, "contigN50", "contig_n50", default=None)),
        "Scaffold N50": _as_int(_dict_get_ci(stats, "scaffoldN50", "scaffold_n50", default=None)),
    }
    return out


def assembly_quality_score(r: Dict[str, Any]) -> float:
    acc = str(r.get("Assembly Accession", ""))
    level = str(r.get("Assembly Level", "")).lower()
    cat = str(r.get("RefSeq Category", "")).lower()
    n50 = _as_float(r.get("Contig N50"), 0.0)
    score = 0.0
    if "reference" in cat:
        score += 40
    elif "representative" in cat:
        score += 25
    if level == "complete genome" or level == "complete":
        score += 20
    elif "chromosome" in level:
        score += 16
    elif "scaffold" in level:
        score += 7
    elif "contig" in level:
        score += 3
    if acc.startswith("GCF_"):
        score += 8
    if n50 > 0:
        score += min(15.0, max(0.0, math.log10(n50) - 3.0) * 3.0)
    if bool(r.get("Atypical")):
        score -= 25
    return score


def discover_target_assemblies(taxon: str, datasets_exe: str, outdir: Path,
                               *, include_atypical: bool = False,
                               drop_paired_duplicates: bool = True) -> Tuple[pd.DataFrame, pd.DataFrame]:
    # Inventory every current assembly first. Atypical records are preserved in all_assemblies.tsv
    # even when they are excluded from the default analysis set.
    args = ["summary", "genome", "taxon", taxon, "--limit", "all", "--assembly-version", "current"]
    rows = datasets_json(datasets_exe, args, retries=4, backoff=4.0)
    parsed = [parse_genome_report(x) for x in rows]
    all_df = pd.DataFrame(parsed)
    if all_df.empty:
        raise RuntimeError(f"No current genome assemblies were returned for taxon {taxon}")
    all_df = all_df[(all_df["Assembly Accession"].astype(str).str.match(r"^GC[AF]_")) &
                    (all_df["Organism Name"].astype(str).str.len() > 0)].copy()
    if all_df.empty:
        raise RuntimeError(f"Genome summaries for {taxon} contained no usable GCA/GCF assembly accessions")
    all_df["Assembly QC Score"] = [assembly_quality_score(r) for r in all_df.to_dict(orient="records")]
    all_df = all_df.sort_values(["Species Key", "Assembly QC Score", "Assembly Accession"],
                                ascending=[True, False, True]).reset_index(drop=True)
    inp = outdir / "inputs"
    inp.mkdir(parents=True, exist_ok=True)
    all_df.to_csv(inp / "all_assemblies.tsv", sep="\t", index=False)

    targets = all_df.copy()
    if not include_atypical and "Atypical" in targets.columns:
        targets = targets[~targets["Atypical"].astype(bool)].copy().reset_index(drop=True)
    if drop_paired_duplicates and "Assembly Paired Assembly Accession" in targets.columns:
        accset = set(targets["Assembly Accession"].astype(str))
        drop_idx = []
        for i, r in targets.iterrows():
            acc = str(r["Assembly Accession"])
            pair = str(r.get("Assembly Paired Assembly Accession", ""))
            if acc.startswith("GCA_") and pair.startswith("GCF_") and pair in accset:
                drop_idx.append(i)
        if drop_idx:
            targets = targets.drop(index=drop_idx).reset_index(drop=True)
    targets.to_csv(inp / "targets_discovered.tsv", sep="\t", index=False)
    return all_df, targets


def _zip_members_by_basename(zf: zipfile.ZipFile, basename: str) -> List[str]:
    b = basename.lower()
    return [n for n in zf.namelist() if n.lower().endswith("/" + b) or n.lower() == b]


def _read_zip_text(zf: zipfile.ZipFile, basename: str) -> str:
    members = _zip_members_by_basename(zf, basename)
    if not members:
        return ""
    return zf.read(members[0]).decode("utf-8", errors="replace")


def _parse_fasta_text(text: str) -> List[Any]:
    if not text.strip():
        return []
    import io
    return list(SeqIO.parse(io.StringIO(text), "fasta"))


def _fasta_record_fields(record: Any) -> Tuple[str, str, str]:
    """Return (id, description, sequence) for SeqRecord or simple (header, seq) tuples.

    v3.17.1 deliberately accepts both representations so FASTA parser helpers used by
    optional external tools cannot accidentally crash NCBI gene-package QC.
    """
    if hasattr(record, "id") and hasattr(record, "seq"):
        rid = str(getattr(record, "id", "") or "")
        desc = str(getattr(record, "description", rid) or rid)
        seq = str(getattr(record, "seq", "") or "")
        return rid, desc, seq
    if isinstance(record, (tuple, list)) and len(record) >= 2:
        header = str(record[0] or "")
        rid = header.split()[0] if header else ""
        return rid, header, str(record[1] or "")
    return "", str(record or ""), ""


def _record_by_accession(records: Sequence[Any], accession: str) -> Optional[Any]:
    if not accession:
        return None
    target = accession.strip()
    bare = target.split(".")[0]
    for r in records:
        rid, _desc, _seq = _fasta_record_fields(r)
        if rid == target or rid.split(".")[0] == bare:
            return r
    # NCBI deflines can place the transcript accession elsewhere in the description.
    for r in records:
        _rid, desc, _seq = _fasta_record_fields(r)
        if target in desc or re.search(rf"\b{re.escape(bare)}(?:\.\d+)?\b", desc):
            return r
    return None


def _range_begin_end(x: Dict[str, Any]) -> Tuple[Optional[int], Optional[int]]:
    b = _as_int(_dict_get_ci(x, "begin", "start", "from", default=None))
    e = _as_int(_dict_get_ci(x, "end", "stop", "to", default=None))
    return b, e


def _extract_ranges(obj: Any) -> List[Dict[str, Any]]:
    if obj is None:
        return []
    if isinstance(obj, list):
        return [x for x in obj if isinstance(x, dict)]
    if isinstance(obj, dict):
        for k in ("range", "ranges", "seqRanges", "seq_ranges"):
            v = _dict_get_ci(obj, k, default=None)
            if isinstance(v, list):
                return [x for x in v if isinstance(x, dict)]
        # Sometimes the object itself is a range.
        if _range_begin_end(obj) != (None, None):
            return [obj]
    return []


def _normalize_transcripts(product_rows: List[Dict[str, Any]]) -> List[Tuple[Dict[str, Any], Dict[str, Any]]]:
    out = []
    for row in product_rows:
        txs = _dict_get_ci(row, "transcripts", default=None)
        if not isinstance(txs, list):
            txs = _recursive_first(row, ["transcripts"], [])
        if isinstance(txs, list):
            for tx in txs:
                if isinstance(tx, dict):
                    out.append((row, tx))
    return out


def _ordered_genomic_exons(tx: Dict[str, Any]) -> Tuple[List[Dict[str, Any]], str, str]:
    locs = _dict_get_ci(tx, "genomicLocations", "genomic_locations", default=None)
    if not isinstance(locs, list):
        locs = _recursive_first(tx, ["genomicLocations", "genomic_locations"], [])
    if not isinstance(locs, list):
        return [], "", ""
    best = None
    for loc in locs:
        if not isinstance(loc, dict):
            continue
        exons = _dict_get_ci(loc, "exons", default=[])
        if isinstance(exons, list) and exons:
            if best is None or len(exons) > len(_dict_get_ci(best, "exons", default=[])):
                best = loc
    if best is None:
        return [], "", ""
    exons = [x for x in _dict_get_ci(best, "exons", default=[]) if isinstance(x, dict)]
    genomic_acc = str(_dict_get_ci(best, "genomicAccessionVersion", "genomicAccession", "accessionVersion", default="") or "")
    grange = _dict_get_ci(best, "genomicRange", "range", default={})
    orientation = str(_dict_get_ci(grange, "orientation", default="") or "")
    def exkey(x):
        order = _as_int(_dict_get_ci(x, "order", "exonOrder", default=None))
        if order is not None:
            return (0, order)
        r = _dict_get_ci(x, "range", "genomicRange", default=x)
        b, e = _range_begin_end(r if isinstance(r, dict) else x)
        lo = min(v for v in (b, e) if v is not None) if (b is not None or e is not None) else 10**18
        return (1, -lo if "minus" in orientation.lower() else lo)
    exons.sort(key=exkey)
    return exons, genomic_acc, orientation


def _derive_coding_exons(tx: Dict[str, Any], rna_seq: str) -> Dict[str, Any]:
    """Derive transcript and coding exon sequences from product-report coordinates.

    This intentionally requires the genomic exon lengths to map cleanly onto the transcript.
    A reference with a substantial transcript/genome discrepancy is rejected rather than used
    as the coordinate anchor for downstream disruption calls.
    """
    exons, genomic_acc, orientation = _ordered_genomic_exons(tx)
    if not exons:
        return {"ok": False, "reason": "no genomic exon structure in product report"}
    lens = []
    exon_ranges = []
    for ex in exons:
        r = _dict_get_ci(ex, "range", "genomicRange", default=ex)
        if not isinstance(r, dict):
            r = ex
        b, e = _range_begin_end(r)
        if b is None or e is None:
            return {"ok": False, "reason": "genomic exon lacks begin/end coordinates"}
        ln = abs(e - b) + 1
        lens.append(ln)
        exon_ranges.append((b, e))
    tx_len = len(rna_seq)
    delta = sum(lens) - tx_len
    # NCBI alignments can occasionally contain tiny indel accommodations. They are excellent
    # metadata, but they are not suitable for an exact exon query coordinate system unless the
    # discrepancy is very small. Reject by default beyond 3 nt or 0.1% of transcript length.
    if abs(delta) > max(3, int(round(0.001 * max(1, tx_len)))):
        return {"ok": False, "reason": f"genomic exon lengths differ from transcript by {delta} nt"}
    # If discrepancy is non-zero, adjust the longest exon only for partitioning and mark it.
    adj_lens = list(lens)
    adjusted = False
    if delta != 0:
        j = max(range(len(adj_lens)), key=lambda i: adj_lens[i])
        adj_lens[j] -= delta
        adjusted = True
        if adj_lens[j] <= 0:
            return {"ok": False, "reason": "cannot reconcile genomic exon lengths with transcript"}
    tx_intervals = []
    pos = 1
    for ln in adj_lens:
        tx_intervals.append((pos, pos + ln - 1))
        pos += ln
    if pos - 1 != tx_len:
        return {"ok": False, "reason": "transcript exon partition does not cover transcript"}

    cds_obj = _dict_get_ci(tx, "cds", default=None)
    cds_ranges = _extract_ranges(cds_obj)
    if not cds_ranges:
        return {"ok": False, "reason": "transcript has no CDS range"}
    cranges = []
    for rr in cds_ranges:
        b, e = _range_begin_end(rr)
        if b is not None and e is not None:
            cranges.append((min(b, e), max(b, e)))
    if not cranges:
        return {"ok": False, "reason": "CDS ranges lack coordinates"}
    cranges.sort()

    full_exons = []
    coding_exons = []
    coding_parts = []
    for i, ((ts, te), (gb, ge)) in enumerate(zip(tx_intervals, exon_ranges), 1):
        full = rna_seq[ts - 1:te]
        full_exons.append({"index": i, "transcript_start": ts, "transcript_end": te,
                           "genomic_begin": gb, "genomic_end": ge, "sequence": full})
        parts = []
        cstarts = []
        cends = []
        for cs, ce in cranges:
            a, b = max(ts, cs), min(te, ce)
            if a <= b:
                parts.append(rna_seq[a - 1:b])
                cstarts.append(a)
                cends.append(b)
        if parts:
            seq = "".join(parts)
            coding_parts.append(seq)
            coding_exons.append({"index": i, "transcript_start": min(cstarts),
                                 "transcript_end": max(cends), "sequence": seq,
                                 "genomic_begin": gb, "genomic_end": ge})
    if not coding_exons:
        return {"ok": False, "reason": "CDS does not intersect transcript exons"}
    return {
        "ok": True,
        "full_exons": full_exons,
        "coding_exons": coding_exons,
        "derived_cds": "".join(coding_parts),
        "genomic_accession": genomic_acc,
        "orientation": orientation,
        "partition_adjusted": adjusted,
        "partition_delta": delta,
    }



def _direct_cds_annotation_evidence(tx: Dict[str, Any], cds_records: Sequence[Any],
                                    protein_records: Sequence[Any]) -> Dict[str, Any]:
    """Recover an intact annotated CDS independently of exon-coordinate reconstruction.

    NCBI product-report exon coordinates are useful for locus anchoring, but failure to
    reconstruct exact transcript exon partitions must not be interpreted as a broken gene.
    This helper identifies a downloaded cds.fna record by translation/protein concordance
    (or, secondarily, accession text) and evaluates the CDS directly.
    """
    pobj = _dict_get_ci(tx, "protein", default={})
    protein_acc = str(_dict_get_ci(pobj, "accessionVersion", "accession", default="") or "") if isinstance(pobj, dict) else ""
    tx_acc = str(_dict_get_ci(tx, "accessionVersion", "accession", default="") or "")
    prec = _record_by_accession(protein_records, protein_acc) if protein_acc else None
    pseq = _fasta_record_fields(prec)[2].upper().rstrip("*") if prec is not None else ""

    candidates = []
    for rec in cds_records:
        rid, desc, raw_seq = _fasta_record_fields(rec)
        seq = raw_seq.upper().replace("U", "T")
        if not seq or set(seq) - set("ACGT") or len(seq) % 3:
            continue
        prot = str(Seq(seq).translate()).rstrip("*")
        internal = [i + 1 for i, aa in enumerate(str(Seq(seq).translate())[:-1]) if aa == "*"]
        if internal:
            continue
        score = 0
        protein_match = False
        if pseq and prot == pseq:
            score += 100
            protein_match = True
        if protein_acc and protein_acc.split(".")[0] in desc:
            score += 30
        if tx_acc and tx_acc.split(".")[0] in desc:
            score += 20
        if seq.startswith("ATG"):
            score += 3
        if str(Seq(seq).translate()).endswith("*"):
            score += 3
        candidates.append((score, protein_match, seq, rid, desc))
    if not candidates:
        return {
            "direct_cds_sequence": "", "direct_cds_record": "", "direct_cds_protein_match": False,
            "annotation_intact_direct": False, "annotation_direct_reason": "no structurally intact downloaded CDS record",
            "protein_accession": protein_acc,
        }
    candidates.sort(key=lambda x: (x[0], len(x[2])), reverse=True)
    score, pm, seq, rid, desc = candidates[0]
    # If a protein record exists, require exact translation agreement. Without a protein
    # record, a complete unambiguous in-frame CDS with no internal stops is still useful
    # annotation evidence, but is marked lower confidence by the reason field.
    intact = bool(pm or not pseq)
    return {
        "direct_cds_sequence": seq,
        "direct_cds_record": rid,
        "direct_cds_protein_match": bool(pm),
        "annotation_intact_direct": intact,
        "annotation_direct_reason": (
            "downloaded CDS translates exactly to downloaded protein" if pm else
            "downloaded CDS is complete/in-frame with no internal stops; protein record unavailable"
        ),
        "protein_accession": protein_acc,
        "direct_cds_description": desc,
    }

def qc_transcript_candidate(gene_row: Dict[str, Any], tx: Dict[str, Any],
                            rna_records: Sequence[Any], cds_records: Sequence[Any],
                            protein_records: Sequence[Any]) -> Dict[str, Any]:
    acc = str(_dict_get_ci(tx, "accessionVersion", "accession", default="") or "")
    name = str(_dict_get_ci(tx, "name", "description", default="") or "")
    tx_type = str(_dict_get_ci(tx, "type", "transcriptType", default="") or "")
    select = str(_dict_get_ci(tx, "selectCategory", "select_category", default="") or "")
    rna = _record_by_accession(rna_records, acc)
    reasons = []
    hard = []
    score = 0.0
    if rna is None:
        hard.append("RNA FASTA record not found")
        rna_seq = ""
        rna_desc = ""
    else:
        _rna_id, rna_desc, raw_rna_seq = _fasta_record_fields(rna)
        rna_seq = raw_rna_seq.upper().replace("U", "T")
        score += 5
    suspicious_text = " ".join([acc, name, tx_type, select, rna_desc])
    if SUSPICIOUS_REFERENCE_RE.search(suspicious_text):
        hard.append("partial/incomplete/pseudogene-like annotation text")
    if acc.startswith("NM_"):
        score += 25
    elif acc.startswith("XM_"):
        score += 12
    elif acc.startswith("NR_") or acc.startswith("XR_"):
        hard.append("noncoding RefSeq transcript")
    if "protein" in tx_type.lower() or "coding" in tx_type.lower():
        score += 8
    if "mane" in select.lower() or "select" in select.lower():
        score += 15
    if rna_seq and set(rna_seq) - set("ACGT"):
        hard.append("RNA contains ambiguous/non-ACGT bases")

    direct_ev = _direct_cds_annotation_evidence(tx, cds_records, protein_records)
    # NCBI may publish a complete-looking CDS/protein while explicitly marking the model as
    # exception-rescued relative to the assembly. Such a product is useful annotation evidence
    # but must not act as a hard intact veto against validated genomic lesions.
    exception_profile = _annotation_exception_profile(
        gene_row, tx,
        extra_text=[
            str(getattr(rna, "description", "")) if rna is not None else "",
            str(direct_ev.get("direct_cds_description", "")),
        ],
    )
    if exception_profile.get("annotation_pseudo"):
        hard.append("NCBI annotation is marked pseudo/pseudogene")
    elif exception_profile.get("annotation_partial"):
        reasons.append("NCBI annotation is partial and cannot be a hard intact veto")
    elif not exception_profile.get("annotation_can_veto_loss", True):
        reasons.append(
            "NCBI annotation contains discrepancy/exception metadata and is retained as a locus/product model, not a hard intact veto"
        )
    derived = _derive_coding_exons(tx, rna_seq) if rna_seq else {"ok": False, "reason": "no RNA"}
    if not derived.get("ok"):
        hard.append("exon/CDS mapping failed: " + str(derived.get("reason", "unknown")))
        cds_seq = ""
    else:
        cds_seq = str(derived["derived_cds"]).upper()
        score += 20
        if not derived.get("partition_adjusted"):
            score += 6
        else:
            reasons.append(f"tiny transcript/genome exon partition adjustment {derived.get('partition_delta')} nt")

    if cds_seq:
        if set(cds_seq) - set("ACGT"):
            hard.append("CDS contains ambiguous/non-ACGT bases")
        if len(cds_seq) % 3:
            hard.append("CDS length is not divisible by three")
        prot_from_cds = str(Seq(cds_seq).translate()) if len(cds_seq) % 3 == 0 else ""
        internal_stops = [i + 1 for i, aa in enumerate(prot_from_cds[:-1]) if aa == "*"]
        if internal_stops:
            hard.append(f"internal stop codon(s): {internal_stops[:8]}")
        if cds_seq.startswith("ATG"):
            score += 5
        else:
            reasons.append("CDS does not begin with ATG")
        if prot_from_cds.endswith("*"):
            score += 5
        else:
            reasons.append("CDS has no terminal stop codon")
        # Require consistency with a downloaded cds.fna record when available.
        exact_cds = None
        for r in cds_records:
            if str(r.seq).upper().replace("U", "T") == cds_seq:
                exact_cds = r
                break
        if cds_records and exact_cds is None:
            hard.append("derived transcript CDS does not match any downloaded cds.fna sequence")
        elif exact_cds is not None:
            score += 8
        protein_acc = ""
        pobj = _dict_get_ci(tx, "protein", default={})
        if isinstance(pobj, dict):
            protein_acc = str(_dict_get_ci(pobj, "accessionVersion", "accession", default="") or "")
        prec = _record_by_accession(protein_records, protein_acc) if protein_acc else None
        if prec is not None and prot_from_cds:
            pseq = str(prec.seq).upper().rstrip("*")
            tr = prot_from_cds.rstrip("*")
            if pseq == tr:
                score += 8
            else:
                # A one-AA discrepancy can reflect alternative treatment of terminal codons,
                # but a larger discrepancy makes this a poor coordinate anchor.
                if abs(len(pseq) - len(tr)) > 1 or pseq[:min(len(pseq), len(tr))] != tr[:min(len(pseq), len(tr))]:
                    hard.append("protein FASTA is inconsistent with translated CDS")
    gene_id = _as_int(_dict_get_ci(gene_row, "geneId", "gene_id", default=None))
    symbol = str(_dict_get_ci(gene_row, "symbol", default="") or "")
    taxid = _as_int(_dict_get_ci(gene_row, "taxId", "tax_id", default=None))
    taxname = str(_dict_get_ci(gene_row, "taxname", "taxName", default="") or "")
    gene_type = str(_dict_get_ci(gene_row, "type", "geneType", default="") or "")
    if gene_type and "protein" not in gene_type.lower() and "coding" not in gene_type.lower():
        hard.append(f"gene type is not protein-coding ({gene_type})")
    return {
        "gene_id": gene_id,
        "symbol": symbol,
        "tax_id": taxid,
        "taxname": taxname,
        "gene_type": gene_type,
        "transcript_accession": acc,
        "transcript_name": name,
        "transcript_type": tx_type,
        "select_category": select,
        "score": score,
        "accepted": not hard,
        "reject_reasons": "; ".join(hard),
        "qc_notes": "; ".join(reasons),
        "rna_sequence": rna_seq,
        "cds_sequence": cds_seq,
        "derived": derived,
        **direct_ev,
        **exception_profile,
    }


def download_and_qc_gene_package(gene: str, species: str, datasets_exe: str,
                                 workdir: Path, *, gene_id: Optional[int] = None,
                                 enforce_symbol: bool = True) -> List[Dict[str, Any]]:
    """Download a small gene package, inspect it in-place, then delete the ZIP."""
    workdir.mkdir(parents=True, exist_ok=True)
    key = safe_name(f"{gene}_{species}_{gene_id or 'symbol'}")
    zpath = workdir / f"{key}.zip"
    zpath.unlink(missing_ok=True)
    if gene_id:
        cmd = [datasets_exe, "download", "gene", "gene-id", str(gene_id)]
    else:
        cmd = [datasets_exe, "download", "gene", "symbol", gene, "--taxon", species]
    cmd += ["--include", "gene,rna,cds,protein,product-report", "--filename", str(zpath), "--no-progressbar"]
    cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    if cp.returncode != 0 or not _zip_is_valid(zpath):
        zpath.unlink(missing_ok=True)
        logging.debug("Gene package unavailable for %s in %s: %s", gene, species, (cp.stderr or "")[-1000:])
        return []
    try:
        with zipfile.ZipFile(zpath) as zf:
            product_txt = _read_zip_text(zf, "product_report.jsonl")
            data_txt = _read_zip_text(zf, "data_report.jsonl")
            rna_records = _parse_fasta_text(_read_zip_text(zf, "rna.fna"))
            cds_records = _parse_fasta_text(_read_zip_text(zf, "cds.fna"))
            protein_records = _parse_fasta_text(_read_zip_text(zf, "protein.faa"))
            gene_records = _parse_fasta_text(_read_zip_text(zf, "gene.fna"))
        product_rows = _iter_report_objects(product_txt) if product_txt.strip() else []
        if not product_rows and data_txt.strip():
            product_rows = _iter_report_objects(data_txt)
        candidates = []
        for grow, tx in _normalize_transcripts(product_rows):
            q = qc_transcript_candidate(grow, tx, rna_records, cds_records, protein_records)
            # Reference selection requires the requested symbol exactly.  The species-level
            # annotation audit can disable this because NCBI may return an accepted current
            # symbol when the requested name is an alias/legacy symbol.
            if enforce_symbol and q["symbol"] and q["symbol"].lower() != gene.lower():
                q["accepted"] = False
                q["reject_reasons"] = (q["reject_reasons"] + "; " if q["reject_reasons"] else "") + \
                                      f"symbol mismatch ({q['symbol']})"
            q["requested_symbol"] = gene
            q["symbol_match"] = (not q["symbol"]) or q["symbol"].lower() == gene.lower()
            q["query_species"] = species
            q["gene_records"] = gene_records
            candidates.append(q)
        return candidates
    finally:
        zpath.unlink(missing_ok=True)



ANNOTATION_AUDIT_SCHEMA = "v3.19-annotation-isoform-v4"
ANALYSIS_SCHEMA_VERSION = "v3.8-event-adjudication-v1"


def assess_orf_integrity(seq: str, reference_length: Optional[int] = None) -> Dict[str, Any]:
    """Conservative ORF summary for a reconstructed/annotated CDS.

    Ambiguous codons are translated as X and are not treated as stops.  This is a QC
    descriptor, not an independent gene-loss call.
    """
    s = str(seq or "").upper().replace("U", "T")
    ref_len = int(reference_length) if reference_length else None
    acgt = sum(b in DNA for b in s)
    amb = len(s) - acgt
    tl = (len(s) // 3) * 3
    prot = str(Seq(s[:tl]).translate()) if tl >= 3 else ""
    internal = [i + 1 for i, aa in enumerate(prot[:-1]) if aa == "*"]
    first = internal[0] if internal else None
    ref_codons = (ref_len // 3) if ref_len else None
    first_stop_fraction = (first / ref_codons) if first and ref_codons else None
    length_ratio = (len(s) / ref_len) if ref_len else None
    return {
        "cds_length": len(s),
        "reference_cds_length": ref_len,
        "length_ratio": length_ratio,
        "length_mod3": len(s) % 3,
        "ambiguous_bases": amb,
        "ambiguous_fraction": (amb / len(s)) if s else 1.0,
        "starts_with_atg": s.startswith("ATG") if len(s) >= 3 else False,
        "terminal_stop": bool(prot.endswith("*")),
        "internal_stop_count": len(internal),
        "first_internal_stop_codon": first,
        "first_internal_stop_fraction_of_reference": first_stop_fraction,
        "orf_structurally_intact": bool(
            s and len(s) % 3 == 0 and not internal and
            ((amb / len(s)) <= 0.02 if s else False) and
            (length_ratio is None or 0.80 <= length_ratio <= 1.20)
        ),
        "severe_orf_disruption": bool(
            (len(s) % 3 != 0) or
            (first_stop_fraction is not None and first_stop_fraction < 0.90) or
            (length_ratio is not None and (length_ratio < 0.70 or length_ratio > 1.30))
        ),
    }


def _global_sequence_identity(a: str, b: str) -> float:
    """Gap-penalized global nucleotide identity used only as an orthology/locus sanity check."""
    a = str(a or "").upper(); b = str(b or "").upper()
    if not a or not b:
        return float("nan")
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -0.5
    try:
        aln = aligner.align(a, b)[0]
        coords = aln.coordinates
        matches = 0
        aligned_acgt = 0
        for k in range(coords.shape[1] - 1):
            a0, a1 = int(coords[0, k]), int(coords[0, k + 1])
            b0, b1 = int(coords[1, k]), int(coords[1, k + 1])
            if a1 > a0 and b1 > b0 and (a1 - a0) == (b1 - b0):
                aa = a[a0:a1]; bb = b[b0:b1]
                for x, y in zip(aa, bb):
                    if x in DNA and y in DNA:
                        aligned_acgt += 1
                        matches += int(x == y)
        # Penalize large terminal/internal gaps by using the longer sequence as denominator.
        return matches / max(len(a), len(b), 1)
    except Exception:
        return float("nan")


def prepare_species_annotation_packages(gene: str, panel: pd.DataFrame, datasets_exe: Optional[str],
                                        outdir: Path, *, force: bool = False,
                                        enabled: bool = True,
                                        ortholog_gene_ids: Optional[Dict[str, int]] = None,
                                        gff_cache_root: Optional[Path] = None,
                                        gff_exception_audit: bool = True) -> pd.DataFrame:
    """Build a small, cached NCBI annotation audit and species-specific locus queries.

    A complete protein-coding annotation is *independent evidence* that a BLAST alignment gap
    should not automatically be interpreted as pseudogenization.  These annotations never
    erase a directly observed genomic stop/deletion; conflicts are reported as UNKNOWN and
    require independent validation.
    """
    adir = outdir / "annotation_audit"
    adir.mkdir(parents=True, exist_ok=True)
    rows = []
    for _, pr in panel.iterrows():
        sp = str(pr.get("Species Key", ""))
        sd = adir / safe_name(sp)
        sd.mkdir(parents=True, exist_ok=True)
        meta_path = sd / "metadata.json"
        cached = None
        if meta_path.exists() and (not force or not datasets_exe):
            try:
                x = json.loads(meta_path.read_text())
                if x.get("schema") == ANNOTATION_AUDIT_SCHEMA and str(x.get("requested_gene", "")).upper() == str(gene).upper():
                    cached = x
            except Exception:
                cached = None
        if cached is not None:
            if not enabled:
                disabled = dict(cached)
                disabled.update({
                    "annotation_status": "DISABLED", "intact_annotation": False,
                    "annotation_query_fasta": "", "annotation_cds_fasta": "",
                    "annotation_reason": "annotation audit disabled by --skip-annotation-audit",
                })
                rows.append(disabled)
                continue
            stale = str(cached.get("annotation_status", "")) in {"NOT_CHECKED", "AUDIT_ERROR", "DISABLED"}
            disabled_cached = "disabled by --skip-annotation-audit" in str(cached.get("annotation_reason", ""))
            if not ((stale or disabled_cached) and enabled and datasets_exe):
                rows.append(cached)
                continue
        base = {
            "schema": ANNOTATION_AUDIT_SCHEMA,
            "requested_gene": gene,
            "species_key": sp,
            "panel_role": pr.get("Panel Role", ""),
            "panel_analysis_tier": pr.get("Panel Analysis Tier", "PRIMARY"),
            "annotation_status": "NOT_CHECKED",
            "intact_annotation": False,
            "annotation_symbol": "",
            "annotation_gene_id": "",
            "annotation_transcript": "",
            "annotation_gene_type": "",
            "annotation_cds_length": None,
            "annotation_query_fasta": "",
            "annotation_cds_fasta": "",
            "annotation_reason": "",
            "annotation_exception_present": False,
            "annotation_exception_class": "NO_ANNOTATION",
            "annotation_exception_details": "",
            "annotation_transl_except_present": False,
            "annotation_partial": False,
            "annotation_pseudo": False,
            "annotation_can_veto_loss": False,
            "annotation_clean_intact": False,
            "annotation_gff_audit_status": "NOT_RUN",
            "annotation_microintron_overlap_count": 0,
        }
        if not enabled:
            base["annotation_reason"] = "annotation audit disabled by --skip-annotation-audit"
            meta_path.write_text(json.dumps(base, indent=2, default=str))
            rows.append(base); continue
        if not datasets_exe:
            base["annotation_reason"] = "datasets executable unavailable and no cached audit exists"
            meta_path.write_text(json.dumps(base, indent=2, default=str))
            rows.append(base); continue
        try:
            qs = download_and_qc_gene_package(gene, sp, datasets_exe, sd / "tmp", enforce_symbol=False)
            accepted = sorted([q for q in qs if q.get("accepted")], key=lambda q: q.get("score", 0), reverse=True)
            intact_qs = sorted(
                [q for q in qs if q.get("annotation_intact_direct") and not q.get("annotation_pseudo")],
                key=lambda q: (bool(q.get("annotation_can_veto_loss", False)), bool(q.get("direct_cds_protein_match")), bool(q.get("accepted")), q.get("score", 0)),
                reverse=True,
            )
            # If the species uses a LOC/legacy symbol, recover the exact ortholog by GeneID
            # from the primary reference's NCBI ortholog set rather than guessing by name.
            panel_taxid = _as_int(pr.get("Organism TaxID", pr.get("TaxID", None)))
            ogid = (ortholog_gene_ids or {}).get(f"taxid:{panel_taxid}") if panel_taxid else None
            if not ogid:
                ogid = (ortholog_gene_ids or {}).get(sp)
            if not intact_qs and ogid:
                oqs = download_and_qc_gene_package(gene, sp, datasets_exe, sd / "tmp", gene_id=int(ogid), enforce_symbol=False)
                qs.extend(oqs)
                accepted = sorted([q for q in qs if q.get("accepted")], key=lambda q: q.get("score", 0), reverse=True)
                intact_qs = sorted(
                    [q for q in qs if q.get("annotation_intact_direct") and not q.get("annotation_pseudo")],
                    key=lambda q: (bool(q.get("annotation_can_veto_loss", False)), bool(q.get("direct_cds_protein_match")), bool(q.get("accepted")), q.get("score", 0)),
                    reverse=True,
                )
            base["annotation_transcript_models_seen"] = len(qs)
            base["annotation_accepted_transcript_count"] = len(accepted)
            base["annotation_intact_transcript_count"] = len(intact_qs)
            clean_intact_qs = [q for q in intact_qs if truthy(q.get("annotation_can_veto_loss", False))]
            base["annotation_clean_intact_transcript_count"] = len(clean_intact_qs)
            base["annotation_nonintact_transcript_count"] = max(0, len(qs) - len(intact_qs))
            base["annotation_isoform_state"] = (
                "INTACT_ISOFORM_PRESENT" if intact_qs else
                "ALL_ANNOTATED_ISOFORMS_NONINTACT" if len(qs) >= 2 else
                "NO_INTACT_ISOFORM" if len(qs) == 1 else
                "NO_ANNOTATED_ISOFORM"
            )
            iso_rows = []
            iso_fa = sd / "all_intact_isoforms_cds.fa"
            with open(iso_fa, "w") as ifh:
                for iq in qs:
                    cds_i = str(iq.get("direct_cds_sequence") or iq.get("cds_sequence") or "").upper()
                    iso_rows.append({
                        "transcript_accession":iq.get("transcript_accession",""),
                        "protein_accession":iq.get("protein_accession",""),
                        "gene_id":iq.get("gene_id",""),
                        "symbol":iq.get("symbol",""),
                        "accepted":truthy(iq.get("accepted",False)),
                        "annotation_intact_direct":truthy(iq.get("annotation_intact_direct",False)),
                        "annotation_can_veto_loss":truthy(iq.get("annotation_can_veto_loss",False)),
                        "annotation_pseudo":truthy(iq.get("annotation_pseudo",False)),
                        "direct_cds_protein_match":truthy(iq.get("direct_cds_protein_match",False)),
                        "cds_length":len(cds_i),
                        "score":iq.get("score",0),
                        "reject_reasons":iq.get("reject_reasons",""),
                    })
                    if truthy(iq.get("annotation_intact_direct",False)) and (not truthy(iq.get("annotation_pseudo",False))) and cds_i:
                        ifh.write(f">{safe_name(sp)}|{iq.get('transcript_accession','')}|{iq.get('protein_accession','')}\n{cds_i}\n")
            iso_table = sd / "isoform_models.tsv"
            pd.DataFrame(iso_rows).to_csv(iso_table, sep="\t", index=False)
            base["annotation_isoform_table"] = str(iso_table)
            base["annotation_all_intact_isoforms_cds_fasta"] = str(iso_fa) if iso_fa.exists() and iso_fa.stat().st_size > 0 else ""
            if intact_qs:
                q = intact_qs[0]
                cds = str(q.get("direct_cds_sequence") or q.get("cds_sequence") or "").upper()
                oq = assess_orf_integrity(cds, len(cds))
                product_prof = {k:q.get(k) for k in (
                    "annotation_exception_present","annotation_exception_class","annotation_exception_details",
                    "annotation_exception_raw","annotation_transl_except_present","annotation_partial",
                    "annotation_pseudo","annotation_can_veto_loss"
                ) if k in q}
                gff_prof = {}
                asm_acc = str(pr.get("Assembly Accession", "") or "")
                if gff_exception_audit and asm_acc:
                    gff_path = _cached_assembly_gff3(asm_acc, datasets_exe, gff_cache_root)
                    gff_prof = _gff3_gene_exception_profile(
                        gff_path, q.get("symbol", "") or gene, q.get("gene_id", ""),
                        q.get("transcript_accession", ""), q.get("protein_accession", "")
                    )
                exception_prof = _merge_annotation_exception_profiles(product_prof, gff_prof)
                can_veto = bool(exception_prof.get("annotation_can_veto_loss", False))
                exc_cls = str(exception_prof.get("annotation_exception_class", "CLEAN_INTACT"))
                status = (
                    "INTACT_PROTEIN_CODING_CLEAN" if exc_cls == "CLEAN_INTACT" else
                    "INTACT_PROTEIN_CODING_BIOLOGICAL_EXCEPTION" if exc_cls == "BIOLOGICAL_EXCEPTION" else
                    "INTACT_PROTEIN_CODING_EXCEPTION_RESCUED"
                )
                reason0 = q.get("annotation_direct_reason", "downloaded NCBI CDS/protein is structurally intact")
                if exc_cls not in {"CLEAN_INTACT", "BIOLOGICAL_EXCEPTION"}:
                    reason0 += f"; NCBI annotation class={exc_cls}: {exception_prof.get('annotation_exception_details','') or 'exception/discrepancy accommodation present'}; annotation cannot veto validated genomic loss evidence"
                base.update({
                    "annotation_status": status,
                    "intact_annotation": True,
                    "annotation_clean_intact": can_veto,
                    "annotation_symbol": q.get("symbol", ""),
                    "annotation_gene_id": q.get("gene_id", ""),
                    "annotation_transcript": q.get("transcript_accession", ""),
                    "annotation_gene_type": q.get("gene_type", ""),
                    "annotation_cds_length": len(cds),
                    "annotation_reason": reason0,
                    "annotation_symbol_match": bool(q.get("symbol_match", False)),
                    "annotation_coordinate_anchor_usable": bool(q.get("accepted")),
                    "annotation_direct_cds_protein_match": bool(q.get("direct_cds_protein_match", False)),
                    **exception_prof,
                    **{k:v for k,v in gff_prof.items() if k.startswith("annotation_gff_") or k == "annotation_microintron_overlap_count"},
                })
                cds_path = sd / "annotated_cds.fa"
                cds_path.write_text(f">{safe_name(sp)}|{q.get('symbol','')}|{q.get('transcript_accession','')}\n{cds}\n")
                base["annotation_cds_fasta"] = str(cds_path)
                coding = (q.get("derived") or {}).get("coding_exons", []) if (q.get("derived") or {}).get("ok") else []
                qpath = sd / "annotated_coding_exons.fa"
                with open(qpath, "w") as fh:
                    if coding:
                        for j, ex in enumerate(coding, 1):
                            fh.write(f">ANNOT|exon_{j:03d}|{safe_name(sp)}|{q.get('transcript_accession','')}\n{ex.get('sequence','')}\n")
                    elif cds:
                        # Exact exon partition is unavailable, but the full intact CDS still
                        # provides a strong species-specific orthology/locus hint. BLAST may
                        # split this spliced query into multiple genomic HSPs.
                        fh.write(f">ANNOT|cds_full|{safe_name(sp)}|{q.get('transcript_accession','')}\n{cds}\n")
                if qpath.stat().st_size > 0:
                    base["annotation_query_fasta"] = str(qpath)
            elif qs:
                # Preserve the best reason rather than treating absence of an accepted model as loss.
                q = sorted(qs, key=lambda q: q.get("score", 0), reverse=True)[0]
                base.update({
                    "annotation_status": "ANNOTATION_UNRESOLVED_OR_NONINTACT",
                    "annotation_symbol": q.get("symbol", ""),
                    "annotation_gene_id": q.get("gene_id", ""),
                    "annotation_transcript": q.get("transcript_accession", ""),
                    "annotation_gene_type": q.get("gene_type", ""),
                    "annotation_reason": q.get("reject_reasons", "") or "no transcript passed protein-coding CDS QC",
                })
            else:
                base.update({"annotation_status": "NO_GENE_PACKAGE", "annotation_reason": "NCBI Datasets returned no gene package for requested symbol/taxon"})
        except Exception as e:
            base.update({"annotation_status": "AUDIT_ERROR", "annotation_reason": f"{type(e).__name__}: {e}"})
        meta_path.write_text(json.dumps(base, indent=2, default=str))
        rows.append(base)
    df = pd.DataFrame(rows)
    (outdir / "tables").mkdir(parents=True, exist_ok=True)
    df.to_csv(outdir / "tables" / "species_annotation_audit.tsv", sep="\t", index=False)
    return df


def attach_annotation_and_orf_qc(results: List[Dict[str, Any]], annotation_df: pd.DataFrame) -> pd.DataFrame:
    """Attach annotation/locus concordance and ORF QC to in-memory assembly results."""
    amap = {str(r.get("species_key", "")): r for r in annotation_df.to_dict(orient="records")} if annotation_df is not None and not annotation_df.empty else {}
    outrows = []
    for r in results:
        sp = str(r.get("species_key", ""))
        projection = str(r.get("target_cds_reference_projection", "") or "")
        ref_len = len(projection) or None
        # ORF sanity must not include raw BLAST-gap insertions/deletions. Those gaps are
        # candidate events and otherwise manufacture cascades of false downstream stops.
        oq = assess_orf_integrity(projection, ref_len)
        r["orf_qc"] = oq
        a = dict(amap.get(sp, {}))
        identity = float("nan"); length_ratio = float("nan"); concordance = "NOT_TESTABLE"
        cds_path = Path(str(a.get("annotation_cds_fasta", ""))) if a.get("annotation_cds_fasta") else None
        if cds_path and cds_path.exists() and projection:
            try:
                rec = next(SeqIO.parse(str(cds_path), "fasta"))
                ann = str(rec.seq).upper()
                identity = _global_sequence_identity(projection, ann)
                length_ratio = len(projection) / len(ann) if ann else float("nan")
                locus_flag = ((r.get("locus", {}) or {}).get("annotation_locus_concordant", None))
                if locus_flag is False:
                    concordance = "DISCORDANT_LOCUS"
                elif math.isfinite(identity) and identity >= 0.82 and 0.75 <= length_ratio <= 1.25:
                    concordance = "CONCORDANT"
                elif locus_flag is True and math.isfinite(identity) and identity >= 0.72:
                    concordance = "CONCORDANT_WITH_SEQUENCE_DIVERGENCE"
                else:
                    concordance = "DISCORDANT_POSSIBLE_PARALOG_OR_TRANSCRIPT_MISMATCH"
            except Exception:
                concordance = "NOT_TESTABLE"
        a["selected_locus_annotation_identity"] = identity
        a["selected_locus_annotation_length_ratio"] = length_ratio
        a["selected_locus_annotation_concordance"] = concordance
        r["annotation_audit"] = a
        outrows.append({
            "species_key": sp,
            **{k: v for k, v in a.items() if k not in {"schema"}},
            **{f"reconstructed_{k}": v for k, v in oq.items()},
        })
    return pd.DataFrame(outrows)


def sanitize_legacy_alignment_gap_events(result: Dict[str, Any]) -> Dict[str, Any]:
    """Downgrade v3.2 and older BLAST-gap frameshift calls to provisional candidates.

    This makes --report-only safe on already-completed runs.  It does not modify the file on
    disk; a normal v3.4 resumed run regenerates analysis.json under the new schema.
    """
    for e in result.get("events", []) or []:
        et = str(e.get("event_type", ""))
        src = str(e.get("source", ""))
        if et in {"frameshift_insertion", "frameshift_deletion"} and src in {"within_hsp", "aligned_hsp_gap"}:
            e["legacy_event_type"] = et
            e["event_type"] = "candidate_" + et
            e["confidence"] = "MEDIUM"
            e["evidence_class"] = "alignment_gap_candidate"
            e["validation_status"] = "UNVALIDATED_ALIGNMENT_GAP"
            e["reason"] = "BLAST HSP gap is candidate indel evidence only; independent validation required"
        elif et == "frameshift_induced_stop":
            e["evidence_class"] = "derived_consequence"
            e["validation_status"] = "DERIVED_FROM_UPSTREAM_FRAME_MODEL"
    return result

def _gene_summary_rows(gene_id: int, datasets_exe: str, ortholog_all: bool = False) -> List[Dict[str, Any]]:
    args = ["summary", "gene", "gene-id", str(gene_id)]
    if ortholog_all:
        args += ["--ortholog", "all"]
    return datasets_json(datasets_exe, args, retries=2, allow_failure=True)


def _gene_summary_brief(rec: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "gene_id": _as_int(_recursive_first(rec, ["geneId", "gene_id"], None)),
        "symbol": str(_recursive_first(rec, ["symbol"], "") or ""),
        "tax_id": _as_int(_recursive_first(rec, ["taxId", "tax_id"], None)),
        "taxname": str(_recursive_first(rec, ["taxname", "taxName", "organismName"], "") or ""),
        "type": str(_recursive_first(rec, ["type", "geneType"], "") or ""),
    }


def fetch_taxonomy_records(taxids: Sequence[int], datasets_exe: str) -> Dict[int, Dict[str, Any]]:
    ids = sorted(set(int(x) for x in taxids if x))
    out = {}
    # Keep command lines modest. NCBI accepts comma-separated taxonomy identifiers.
    for i in range(0, len(ids), 100):
        chunk = ids[i:i + 100]
        rows = datasets_json(datasets_exe, ["summary", "taxonomy", "taxon", *map(str, chunk)],
                             retries=2, allow_failure=True)
        for r in rows:
            tid = _as_int(_recursive_first(r, ["taxId", "tax_id"], None))
            if tid:
                out[tid] = r
    return out


def taxonomy_lineage_from_record(rec: Dict[str, Any]) -> List[int]:
    tid = _as_int(_recursive_first(rec, ["taxId", "tax_id"], None))
    parents = _recursive_first(rec, ["parents"], []) or []
    parents = [_as_int(x) for x in parents]
    parents = [x for x in parents if x]
    if len(parents) >= 2 and parents[0] != 1 and parents[-1] == 1:
        parents.reverse()
    if tid and (not parents or parents[-1] != tid):
        parents.append(tid)
    return parents


def taxonomic_distance(a_lineage: Sequence[int], b_lineage: Sequence[int]) -> int:
    a = list(a_lineage); b = list(b_lineage)
    common = 0
    for x, y in zip(a, b):
        if x != y:
            break
        common += 1
    return (len(a) - common) + (len(b) - common)


def nearby_annotated_species_from_parent_taxa(taxon_info: Dict[str, Any], targets: pd.DataFrame,
                                             datasets_exe: str, max_parents: int = 4,
                                             limit_per_parent: int = 500) -> List[str]:
    """Find likely sister/outgroup species when the focal clade has no usable gene annotation."""
    focal = set(targets["Species Key"].astype(str)) if not targets.empty else set()
    lineage = list(taxon_info.get("lineage", []))
    target_id = taxon_info.get("tax_id")
    if lineage and lineage[-1] == target_id:
        lineage = lineage[:-1]
    # Walk from immediate parent outward, avoiding extremely broad root-like nodes unless needed.
    parents = [x for x in reversed(lineage) if x not in {1, 131567}][:max_parents]
    out = []
    for pid in parents:
        rows = datasets_json(
            datasets_exe,
            ["summary", "genome", "taxon", str(pid), "--limit", str(limit_per_parent),
             "--assembly-version", "current", "--exclude-atypical", "--annotated"],
            retries=2, allow_failure=True,
        )
        parsed = [parse_genome_report(r) for r in rows]
        parsed = [r for r in parsed if r.get("Organism Name") and r.get("Assembly Accession")]
        parsed.sort(key=assembly_quality_score, reverse=True)
        for r in parsed:
            sp = r.get("Species Key") or species_key(r.get("Organism Name", ""))
            if sp and sp not in focal and sp not in out:
                out.append(sp)
        if out:
            # The first parent level with sisters is the phylogenetically most useful pool.
            break
    return out


def _reference_species_candidates(targets: pd.DataFrame, n: int) -> List[str]:
    if targets.empty:
        return []
    d = targets.sort_values("Assembly QC Score", ascending=False) if "Assembly QC Score" in targets.columns else targets
    out = []
    for sp in d["Species Key"].astype(str):
        if sp and sp not in out:
            out.append(sp)
        if len(out) >= n:
            break
    return out


def _save_reference_candidate(q: Dict[str, Any], refdir: Path, ref_index: int, primary: bool = False) -> Dict[str, Any]:
    species = q.get("taxname") or q.get("query_species") or f"taxid_{q.get('tax_id')}"
    d = refdir / f"R{ref_index:02d}_{safe_name(species)}"
    d.mkdir(parents=True, exist_ok=True)
    tx = q["transcript_accession"]
    coding = q["derived"]["coding_exons"]
    full = q["derived"]["full_exons"]
    with open(d / "coding_exons.fa", "w") as f:
        for j, ex in enumerate(coding, 1):
            f.write(f">exon_{j:03d}|{safe_name(species)}|{tx}|source_exon={ex['index']}\n{ex['sequence']}\n")
    with open(d / "transcript_exons.fa", "w") as f:
        for ex in full:
            f.write(f">transcript_exon_{ex['index']:03d}|{safe_name(species)}|{tx}\n{ex['sequence']}\n")
    (d / "rna.fna").write_text(f">{tx}|{species}\n{q['rna_sequence']}\n")
    (d / "cds.fna").write_text(f">{tx}|{species}|CDS\n{q['cds_sequence']}\n")
    grecs = q.get("gene_records") or []
    if grecs:
        with open(d / "gene.fna", "w") as f:
            SeqIO.write(grecs, f, "fasta")
    meta = {k: v for k, v in q.items() if k not in {"rna_sequence", "cds_sequence", "derived", "gene_records"}}
    meta.update({
        "primary_reference": primary,
        "reference_directory": str(d),
        "coding_exon_count": len(coding),
        "cds_length": len(q["cds_sequence"]),
        "genomic_accession": q["derived"].get("genomic_accession", ""),
        "orientation": q["derived"].get("orientation", ""),
    })
    (d / "metadata.json").write_text(json.dumps(meta, indent=2, default=str))
    return meta


def select_reference_panel(gene: str, taxon_info: Dict[str, Any], targets: pd.DataFrame,
                           datasets_exe: str, outdir: Path, *, num_references: int = 3,
                           candidate_species: int = 12,
                           explicit_species: Optional[Sequence[str]] = None) -> Dict[str, Any]:
    """Select one primary coordinate reference and optional rescue references.

    Primary preference is the closest high-quality species outside the target clade when NCBI
    ortholog metadata is available. This avoids anchoring a gene-loss survey to a possibly
    disrupted member of the focal clade. A high-quality internal ortholog is the fallback.
    """
    refdir = outdir / "references"
    tmpdir = outdir / "cache" / "gene_packages"
    refdir.mkdir(parents=True, exist_ok=True); tmpdir.mkdir(parents=True, exist_ok=True)
    all_qc: List[Dict[str, Any]] = []
    species_order = list(explicit_species or []) + _reference_species_candidates(targets, candidate_species)
    species_order = list(dict.fromkeys([x for x in species_order if x]))
    anchor_good = None
    for sp in species_order:
        qs = download_and_qc_gene_package(gene, sp, datasets_exe, tmpdir)
        all_qc.extend(qs)
        good = sorted([q for q in qs if q.get("accepted")], key=lambda q: q.get("score", 0), reverse=True)
        if good and anchor_good is None:
            anchor_good = good[0]
        if len([q for q in all_qc if q.get("accepted")]) >= max(3, num_references):
            break
    if anchor_good is None:
        # The focal taxon may contain only unannotated or degraded loci. Search the nearest parent
        # clade(s) for annotated sister/outgroup genomes instead of silently falling back to human.
        nearby = nearby_annotated_species_from_parent_taxa(taxon_info, targets, datasets_exe)
        for sp in nearby[:max(12, candidate_species)]:
            qs = download_and_qc_gene_package(gene, sp, datasets_exe, tmpdir)
            all_qc.extend(qs)
            good = sorted([q for q in qs if q.get("accepted")], key=lambda q: q.get("score", 0), reverse=True)
            if good:
                anchor_good = good[0]
                break
    if anchor_good is None:
        # Persist whatever rejection information was obtained before failing.
        qc_rows = [{k: v for k, v in q.items() if k not in {"rna_sequence", "cds_sequence", "derived", "gene_records"}} for q in all_qc]
        pd.DataFrame(qc_rows).to_csv(refdir / "reference_candidate_qc.tsv", sep="\t", index=False)
        pd.DataFrame(qc_rows).to_csv(refdir / "rejected_reference_candidates.tsv", sep="\t", index=False)
        raise RuntimeError(
            f"No high-quality protein-coding {gene} transcript could be obtained from the focal "
            f"taxon or nearby annotated sister/outgroup species. Use --reference-species to provide "
            "a known close species and inspect references/reference_candidate_qc.tsv."
        )

    # Expand through the NCBI ortholog set when supported (principally vertebrates/insects).
    ortholog_brief = []
    gid = anchor_good.get("gene_id")
    if gid:
        for r in _gene_summary_rows(gid, datasets_exe, ortholog_all=True):
            b = _gene_summary_brief(r)
            if b.get("gene_id") and b.get("tax_id"):
                ortholog_brief.append(b)
    # Fetch taxonomy for anchor/ortholog candidates to rank phylogenetic closeness.
    taxids = [b["tax_id"] for b in ortholog_brief if b.get("tax_id")]
    taxids += [q.get("tax_id") for q in all_qc if q.get("tax_id")]
    taxrecs = fetch_taxonomy_records([x for x in taxids if x], datasets_exe)
    target_lineage = list(taxon_info.get("lineage", []))
    target_id = taxon_info["tax_id"]

    def decorate(q):
        rec = taxrecs.get(q.get("tax_id"))
        lin = taxonomy_lineage_from_record(rec) if rec else []
        q["taxonomic_distance"] = taxonomic_distance(target_lineage, lin) if lin else 10**6
        q["inside_target_taxon"] = target_id in lin if lin else (q.get("query_species") in set(targets["Species Key"].astype(str)))
        return q
    for q in all_qc:
        decorate(q)

    # Try several closest ortholog species that were not already inspected.
    known_taxids = {q.get("tax_id") for q in all_qc if q.get("tax_id")}
    ortho_rank = []
    for b in ortholog_brief:
        if b["tax_id"] in known_taxids:
            continue
        rec = taxrecs.get(b["tax_id"])
        lin = taxonomy_lineage_from_record(rec) if rec else []
        dist = taxonomic_distance(target_lineage, lin) if lin else 10**6
        inside = target_id in lin if lin else False
        ortho_rank.append((inside, dist, b))
    # Closest external candidates first, then additional internal candidates.
    ortho_rank.sort(key=lambda x: (x[0], x[1], x[2].get("taxname", "")))
    for inside, dist, b in ortho_rank[:max(8, candidate_species)]:
        sp = b.get("taxname")
        if not sp:
            continue
        qs = download_and_qc_gene_package(gene, sp, datasets_exe, tmpdir, gene_id=b.get("gene_id"))
        for q in qs:
            decorate(q)
        all_qc.extend(qs)
        good_count = len([q for q in all_qc if q.get("accepted")])
        external_count = len([q for q in all_qc if q.get("accepted") and not q.get("inside_target_taxon")])
        if good_count >= num_references + 2 and external_count >= 1:
            break

    # Length-outlier screen among accepted records.
    accepted = [q for q in all_qc if q.get("accepted") and q.get("cds_sequence")]
    medlen = statistics.median([len(q["cds_sequence"]) for q in accepted]) if accepted else 0
    for q in accepted:
        ratio = len(q["cds_sequence"]) / medlen if medlen else 1.0
        q["cds_length_ratio_to_median"] = ratio
        if ratio < 0.65 or ratio > 1.50:
            q["accepted"] = False
            q["reject_reasons"] = (q.get("reject_reasons", "") + "; " if q.get("reject_reasons") else "") + \
                                  f"strong CDS length outlier ({ratio:.3f}x median)"

    accepted = [q for q in all_qc if q.get("accepted")]
    if not accepted:
        raise RuntimeError("All candidate reference transcripts failed the final ortholog/reference QC screen")
    # De-duplicate species/transcript entries.
    uniq = {}
    for q in accepted:
        key = (q.get("tax_id"), q.get("transcript_accession"))
        if key not in uniq or q.get("score", 0) > uniq[key].get("score", 0):
            uniq[key] = q
    accepted = list(uniq.values())
    external = sorted([q for q in accepted if not q.get("inside_target_taxon")],
                      key=lambda q: (q.get("taxonomic_distance", 10**6), -q.get("score", 0)))
    internal = sorted([q for q in accepted if q.get("inside_target_taxon")],
                      key=lambda q: (-q.get("score", 0), q.get("taxonomic_distance", 10**6)))
    primary = external[0] if external else internal[0]
    selected = [primary]
    # Add a strong internal representative, then other close non-redundant candidates.
    for pool in (internal, external, sorted(accepted, key=lambda q: (q.get("taxonomic_distance", 10**6), -q.get("score", 0)))):
        for q in pool:
            if q is primary or q in selected:
                continue
            if (q.get("tax_id"), q.get("transcript_accession")) in {
                (x.get("tax_id"), x.get("transcript_accession")) for x in selected
            }:
                continue
            selected.append(q)
            if len(selected) >= max(1, num_references):
                break
        if len(selected) >= max(1, num_references):
            break

    # Persist transparent QC audit.
    qc_rows = []
    for q in all_qc:
        qc_rows.append({k: v for k, v in q.items() if k not in {"rna_sequence", "cds_sequence", "derived", "gene_records"}})
    pd.DataFrame(qc_rows).to_csv(refdir / "reference_candidate_qc.tsv", sep="\t", index=False)
    pd.DataFrame([r for r in qc_rows if not r.get("accepted")]).to_csv(
        refdir / "rejected_reference_candidates.tsv", sep="\t", index=False)

    manifest = []
    for i, q in enumerate(selected, 1):
        manifest.append(_save_reference_candidate(q, refdir, i, primary=(i == 1)))
    mdf = pd.DataFrame(manifest)
    mdf.to_csv(refdir / "reference_manifest.tsv", sep="\t", index=False)

    # Copy primary coding exons to stable filenames expected by the analysis engine.
    primary_dir = Path(manifest[0]["reference_directory"])
    primary_exons = outdir / "reference_exons.fa"
    shutil.copy2(primary_dir / "coding_exons.fa", primary_exons)
    primary_cds = outdir / "reference_cds.fa"
    shutil.copy2(primary_dir / "cds.fna", primary_cds)
    # Combined rescue query. Query IDs are deliberately namespaced by reference and exon.
    rescue = outdir / "references" / "discovery_queries.fa"
    with open(rescue, "w") as out:
        for i, meta in enumerate(manifest, 1):
            d = Path(meta["reference_directory"])
            for j, rec in enumerate(SeqIO.parse(str(d / "coding_exons.fa"), "fasta"), 1):
                out.write(f">R{i:02d}|exon_{j:03d}|{safe_name(meta.get('taxname') or meta.get('query_species',''))}|{meta.get('transcript_accession','')}\n{str(rec.seq).upper()}\n")
    return {
        "manifest": manifest,
        "primary": manifest[0],
        "primary_exons": primary_exons,
        "primary_cds": primary_cds,
        "discovery_queries": rescue,
    }


def taxonomy_tree_from_targets(taxon_info: Dict[str, Any], targets: pd.DataFrame,
                               datasets_exe: str, outpath: Path) -> Path:
    """Build an NCBI Taxonomy-derived topology with species-key tips, no branch lengths."""
    pairs = []
    if "Organism TaxID" in targets.columns:
        for sp, g in targets.groupby("Species Key"):
            tids = [_as_int(x) for x in g["Organism TaxID"].tolist()]
            tids = [x for x in tids if x]
            if tids:
                pairs.append((str(sp), Counter(tids).most_common(1)[0][0]))
    if not pairs:
        # Still produce a syntactically valid star tree so reporting can proceed.
        tips = sorted(set(targets["Species Key"].astype(str)))
        outpath.write_text("(" + ",".join("'" + x.replace("'", "''") + "'" for x in tips) + ")'" +
                           str(taxon_info.get("name", "target")) .replace("'", "''") + "';\n")
        return outpath
    recs = fetch_taxonomy_records([tid for _, tid in pairs], datasets_exe)
    target_id = taxon_info["tax_id"]
    paths = {}
    for sp, tid in pairs:
        rec = recs.get(tid)
        lin = taxonomy_lineage_from_record(rec) if rec else []
        if target_id in lin:
            lin = lin[lin.index(target_id):]
        else:
            lin = [target_id, tid] if tid != target_id else [target_id]
        if not lin or lin[-1] != tid:
            lin.append(tid)
        paths[sp] = lin
    children: Dict[int, set] = defaultdict(set)
    tip_by_taxid: Dict[int, str] = {}
    for sp, lin in paths.items():
        for a, b in zip(lin, lin[1:]):
            children[a].add(b)
        tip_by_taxid[lin[-1]] = sp

    def qname(x: str) -> str:
        return "'" + str(x).replace("'", "''") + "'"
    def render(node: int) -> str:
        kids = sorted(children.get(node, []))
        if not kids:
            return qname(tip_by_taxid.get(node, f"taxid_{node}"))
        rendered = [render(k) for k in kids]
        # If this node is itself a sampled species and also has descendants, add it as a tip.
        if node in tip_by_taxid:
            rendered.append(qname(tip_by_taxid[node]))
        label = safe_name(taxon_info["name"]) if node == target_id else f"taxid_{node}"
        return "(" + ",".join(rendered) + ")" + label
    outpath.parent.mkdir(parents=True, exist_ok=True)
    outpath.write_text(render(target_id) + ";\n")
    return outpath


def available_disk_bytes(path: Path) -> int:
    path.mkdir(parents=True, exist_ok=True)
    return shutil.disk_usage(path).free


def ensure_disk_headroom(path: Path, expected_genome_bases: Optional[int], min_free_gb: float) -> None:
    free = available_disk_bytes(path)
    base_floor = int(max(0.0, min_free_gb) * (1024 ** 3))
    # Genome FASTA is approximately one byte/base plus headers/newlines. During download/extract,
    # allow room for both compressed package and extracted file plus a safety cushion.
    dynamic = int((expected_genome_bases or 0) * 1.8 + 1.0 * (1024 ** 3))
    need = max(base_floor, dynamic)
    if free < need:
        raise RuntimeError(
            f"insufficient free disk space: {free / 1024**3:.2f} GiB available; "
            f"at least {need / 1024**3:.2f} GiB required for this assembly"
        )


# -----------------------------------------------------------------------------
# Reference exons / CDS map
# -----------------------------------------------------------------------------

@dataclass
class RefExon:
    exon: str
    index: int
    seq: str
    length: int
    cds_start: int   # 1-based inclusive
    cds_end: int     # 1-based inclusive
    phase_at_start: int


def load_reference_exons(path: Path) -> Tuple[List[RefExon], str]:
    records = list(SeqIO.parse(str(path), "fasta"))
    if not records:
        raise ValueError(f"No FASTA records found in {path}")

    def exon_num(rec_id: str, fallback: int) -> int:
        m = re.search(r"(?:exon[_-]?)?(\d+)$", rec_id, re.I)
        return int(m.group(1)) if m else fallback

    tmp = []
    for i, r in enumerate(records, 1):
        seq = str(r.seq).upper().replace("U", "T")
        bad = sorted(set(seq) - set("ACGTN"))
        if bad:
            raise ValueError(f"Unexpected characters in {r.id}: {bad}")
        tmp.append((exon_num(r.id, i), r.id, seq))
    tmp.sort(key=lambda x: x[0])

    exons: List[RefExon] = []
    offset = 0
    for idx, (_, rid, seq) in enumerate(tmp, 1):
        exons.append(RefExon(
            exon=rid,
            index=idx,
            seq=seq,
            length=len(seq),
            cds_start=offset + 1,
            cds_end=offset + len(seq),
            phase_at_start=offset % 3,
        ))
        offset += len(seq)

    cds = "".join(e.seq for e in exons)
    if len(cds) % 3 != 0:
        logging.warning("Concatenated reference exons are not divisible by 3: %d nt", len(cds))
    protein = str(Seq(cds).translate())
    internal_stops = [i + 1 for i, aa in enumerate(protein[:-1]) if aa == "*"]
    if internal_stops:
        logging.warning("Reference CDS contains internal stops at codons: %s", internal_stops)
    logging.info("Reference: %d exons, %d nt, %d codons, terminal AA=%s",
                 len(exons), len(cds), len(cds)//3, protein[-1] if protein else "NA")
    return exons, cds


def ref_cds_pos(exon: RefExon, exon_pos: int) -> int:
    return exon.cds_start + exon_pos - 1


def codon_of_cds_pos(cds_pos: int) -> Tuple[int, int]:
    return (cds_pos - 1)//3 + 1, (cds_pos - 1) % 3 + 1


# -----------------------------------------------------------------------------
# Target table and genome acquisition
# -----------------------------------------------------------------------------

def load_targets(path: Path, drop_paired_duplicates: bool = False) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    required = {"Assembly Accession", "Organism Name"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Target TSV missing columns: {sorted(missing)}")
    if "Species Key" not in df.columns:
        df["Species Key"] = df["Organism Name"].map(species_key)
    if drop_paired_duplicates and "Assembly Paired Assembly Accession" in df.columns:
        # Prefer GCF over GCA for paired GenBank/RefSeq representations.
        accset = set(df["Assembly Accession"])
        drop = []
        for i, row in df.iterrows():
            acc = row["Assembly Accession"]
            pair = row.get("Assembly Paired Assembly Accession", "")
            if acc.startswith("GCA_") and pair.startswith("GCF_") and pair in accset:
                drop.append(i)
        if drop:
            logging.info("Dropping %d paired GCA records because matching GCF records are present", len(drop))
            df = df.drop(index=drop).reset_index(drop=True)
    return df


def load_genome_map(path: Optional[Path]) -> Dict[str, Path]:
    if not path:
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str)
    if not {"Assembly Accession", "Genome FASTA"}.issubset(df.columns):
        raise ValueError("--genome-map must contain 'Assembly Accession' and 'Genome FASTA' columns")
    return {r["Assembly Accession"]: Path(r["Genome FASTA"]).expanduser().resolve()
            for _, r in df.iterrows()}


def find_genomic_fna(root: Path) -> Optional[Path]:
    candidates = list(root.rglob("*.fna")) + list(root.rglob("*.fa")) + list(root.rglob("*.fasta"))
    if not candidates:
        return None
    # Prefer NCBI genomic naming, then largest FASTA.
    genomic = [p for p in candidates if "genomic" in p.name.lower()]
    cands = genomic or candidates
    return max(cands, key=lambda p: p.stat().st_size)


def _zip_is_valid(path: Path) -> bool:
    """Return True only for a non-trivial, readable ZIP archive."""
    try:
        return path.exists() and path.stat().st_size > 1000 and zipfile.is_zipfile(path)
    except OSError:
        return False


def _ncbi_ftp_base(accession: str) -> str:
    """
    Convert GCA_041121725.1 -> 
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/041/121/725/
    """
    m = re.fullmatch(r"(GC[AF])_(\d{9})\.(\d+)", accession)
    if not m:
        raise ValueError(f"Unrecognized assembly accession format: {accession}")
    prefix, digits, _version = m.groups()
    return (
        f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{prefix}/"
        f"{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/"
    )


def _url_text(url: str, timeout: int = 90) -> str:
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "gene-taxon-comparative-pipeline/2.0.0"}
    )
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def _download_url(url: str, dest: Path, timeout: int = 180) -> None:
    """Stream an HTTP/HTTPS file to disk without loading it into memory."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    if tmp.exists():
        tmp.unlink()

    req = urllib.request.Request(
        url,
        headers={"User-Agent": "gene-taxon-comparative-pipeline/2.0.0"}
    )
    with urllib.request.urlopen(req, timeout=timeout) as r, open(tmp, "wb") as out:
        shutil.copyfileobj(r, out, length=16 * 1024 * 1024)
    tmp.replace(dest)


def download_genome_from_ftp(accession: str, adir: Path,
                             retries: int = 3, backoff: float = 20.0) -> Path:
    """
    Fallback downloader using the official NCBI genomes/all HTTPS tree.

    This is intentionally independent of the Datasets API. It is useful when
    `datasets download` fails transiently even though the assembly is valid.
    """
    base = _ncbi_ftp_base(accession)
    last_error: Optional[Exception] = None

    for attempt in range(1, retries + 1):
        try:
            listing = _url_text(base)

            # NCBI assembly directory is normally ACCESSION_ASSEMBLYNAME/
            hrefs = re.findall(r'href=["\']([^"\']+/)["\']', listing, flags=re.I)
            candidates = [
                urllib.parse.unquote(h).rstrip("/")
                for h in hrefs
                if urllib.parse.unquote(h).rstrip("/").startswith(accession + "_")
            ]
            if not candidates:
                raise RuntimeError(
                    f"NCBI FTP directory found, but no assembly directory starts with {accession}_ at {base}"
                )

            assembly_dir = sorted(candidates)[0]
            assembly_url = urllib.parse.urljoin(base, assembly_dir + "/")
            files_html = _url_text(assembly_url)

            file_hrefs = re.findall(r'href=["\']([^"\']+)["\']', files_html, flags=re.I)
            genomic = [
                urllib.parse.unquote(h)
                for h in file_hrefs
                if urllib.parse.unquote(h).endswith("_genomic.fna.gz")
                and not urllib.parse.unquote(h).endswith("_rna_from_genomic.fna.gz")
            ]
            if not genomic:
                raise RuntimeError(
                    f"No *_genomic.fna.gz file listed for {accession} at {assembly_url}"
                )

            gz_name = sorted(genomic)[0]
            gz_url = urllib.parse.urljoin(assembly_url, gz_name)
            gz_path = adir / gz_name
            fna_path = adir / gz_name[:-3]

            logging.warning(
                "Falling back to NCBI genomes FTP/HTTPS for %s: %s",
                accession, gz_url
            )

            if not gz_path.exists() or gz_path.stat().st_size == 0:
                _download_url(gz_url, gz_path)

            tmp_fna = fna_path.with_suffix(fna_path.suffix + ".part")
            if tmp_fna.exists():
                tmp_fna.unlink()
            with gzip.open(gz_path, "rb") as inp, open(tmp_fna, "wb") as out:
                shutil.copyfileobj(inp, out, length=16 * 1024 * 1024)
            tmp_fna.replace(fna_path)

            if not fna_path.exists() or fna_path.stat().st_size == 0:
                raise RuntimeError(f"FTP FASTA decompression produced an empty file for {accession}")

            # Keep only the decompressed FASTA unless the user wants to inspect the cache.
            try:
                gz_path.unlink()
            except OSError:
                pass

            return fna_path

        except Exception as e:
            last_error = e
            if attempt < retries:
                delay = backoff * attempt
                logging.warning(
                    "FTP fallback attempt %d/%d failed for %s: %s. Retrying in %.0f s",
                    attempt, retries, accession, e, delay
                )
                time.sleep(delay)

    raise RuntimeError(
        f"NCBI FTP fallback failed for {accession} after {retries} attempts: {last_error}"
    )


def download_genome(accession: str, cache_dir: Path, datasets_exe: str,
                    retries: int = 4, backoff: float = 15.0,
                    ftp_fallback: bool = True) -> Path:
    """
    Download an assembly robustly.

    Strategy:
      1. Reuse a completed cached FASTA.
      2. Retry `datasets download` several times with exponential-ish backoff.
      3. Delete partial/corrupt ZIPs between attempts.
      4. Capture and log the real NCBI stderr message.
      5. Fall back to the official NCBI genomes FTP/HTTPS hierarchy.
    """
    adir = cache_dir / safe_name(accession)
    adir.mkdir(parents=True, exist_ok=True)
    marker = adir / ".download_complete"

    existing = find_genomic_fna(adir)
    if existing and existing.exists() and existing.stat().st_size > 0 and marker.exists():
        return existing

    # If a full FASTA exists from an earlier extraction but the marker was not
    # written due to a later interruption, it is safe to reuse it.
    if existing and existing.exists() and existing.stat().st_size > 1_000_000:
        marker.write_text(str(existing) + "\n")
        return existing

    zpath = adir / f"{accession}.zip"
    last_error = ""

    for attempt in range(1, retries + 1):
        # Never trust a ZIP left behind by a failed datasets invocation.
        if zpath.exists() and not _zip_is_valid(zpath):
            try:
                zpath.unlink()
            except OSError:
                pass

        cmd = [
            datasets_exe, "download", "genome", "accession", accession,
            "--include", "genome",
            "--filename", str(zpath),
            "--no-progressbar",
        ]

        logging.info(
            "Downloading %s with NCBI datasets (attempt %d/%d)",
            accession, attempt, retries
        )

        cp = subprocess.run(
            list(map(str, cmd)),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
            text=True,
        )

        stderr_text = (cp.stderr or "").strip()
        stdout_text = (cp.stdout or "").strip()

        if cp.returncode == 0 and _zip_is_valid(zpath):
            try:
                with zipfile.ZipFile(zpath) as zf:
                    zf.extractall(adir)
                fna = find_genomic_fna(adir)
                if not fna or not fna.exists() or fna.stat().st_size == 0:
                    raise RuntimeError(
                        f"No genomic FASTA found after extracting datasets package for {accession}"
                    )
                marker.write_text(str(fna) + "\n")
                # The extracted FASTA is the working copy. The package ZIP only duplicates
                # disk usage, so delete it immediately after successful validation.
                try:
                    zpath.unlink(missing_ok=True)
                except OSError:
                    pass
                return fna
            except Exception as e:
                last_error = f"ZIP extraction/validation failed: {type(e).__name__}: {e}"
        else:
            last_error = (
                f"datasets exit={cp.returncode}; "
                f"stderr={stderr_text[-3000:] or '<empty>'}; "
                f"stdout={stdout_text[-1000:] or '<empty>'}"
            )

        logging.warning(
            "NCBI datasets download failed for %s on attempt %d/%d: %s",
            accession, attempt, retries, last_error
        )

        # A failed invocation can leave a truncated ZIP. Remove it so the next
        # attempt does not immediately fail with BadZipFile.
        try:
            if zpath.exists():
                zpath.unlink()
        except OSError:
            pass

        if attempt < retries:
            delay = backoff * (2 ** (attempt - 1))
            logging.info("Retrying %s in %.0f s", accession, delay)
            time.sleep(delay)

    if ftp_fallback:
        try:
            fna = download_genome_from_ftp(
                accession, adir,
                retries=max(2, min(3, retries)),
                backoff=max(10.0, backoff),
            )
            marker.write_text(str(fna) + "\n")
            return fna
        except Exception as ftp_error:
            raise RuntimeError(
                f"Genome download failed for {accession}. "
                f"Datasets error: {last_error}. "
                f"FTP fallback error: {ftp_error}"
            ) from ftp_error

    raise RuntimeError(
        f"Genome download failed for {accession} after {retries} datasets attempts: {last_error}"
    )


# -----------------------------------------------------------------------------
# BLAST
# -----------------------------------------------------------------------------

def run_blast(exons_fasta: Path, genome_fasta: Path, out_gz: Path,
              blastn_exe: str, threads: int, force: bool = False) -> None:
    if out_gz.exists() and out_gz.stat().st_size > 20 and not force:
        return
    out_gz.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_gz.with_suffix("")
    outfmt = "6 " + " ".join(BLAST_COLUMNS)
    cmd = [
        blastn_exe,
        "-task", "blastn",
        "-query", str(exons_fasta),
        "-subject", str(genome_fasta),
        "-out", str(tmp),
        "-outfmt", outfmt,
        "-evalue", "1e-3",
        "-word_size", "9",
        "-dust", "no",
        "-soft_masking", "false",
        "-max_target_seqs", "10000",
        "-max_hsps", "1000",
        "-num_threads", str(max(1, threads)),
    ]
    run_cmd(cmd)
    with open(tmp, "rb") as fi, gzip.open(out_gz, "wb", compresslevel=6) as fo:
        shutil.copyfileobj(fi, fo)
    tmp.unlink(missing_ok=True)



def run_blast_sensitive(exons_fasta: Path, genome_fasta: Path, out_gz: Path,
                        blastn_exe: str, threads: int, force: bool = False) -> None:
    """Second-pass primary-reference search used only when ordinary recovery is weak."""
    if out_gz.exists() and out_gz.stat().st_size > 20 and not force:
        return
    out_gz.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_gz.with_suffix("")
    outfmt = "6 " + " ".join(BLAST_COLUMNS)
    cmd = [
        blastn_exe, "-task", "blastn", "-query", str(exons_fasta), "-subject", str(genome_fasta),
        "-out", str(tmp), "-outfmt", outfmt, "-evalue", "1e-1", "-word_size", "7",
        "-dust", "no", "-soft_masking", "false", "-max_target_seqs", "20000",
        "-max_hsps", "2000", "-num_threads", str(max(1, threads)),
    ]
    run_cmd(cmd)
    with open(tmp, "rb") as fi, gzip.open(out_gz, "wb", compresslevel=6) as fo:
        shutil.copyfileobj(fi, fo)
    tmp.unlink(missing_ok=True)


def rescue_locus_hint(discovery_fasta: Path, genome_fasta: Path, out_gz: Path,
                       blastn_exe: str, threads: int, max_locus_gap: int,
                       force: bool = False) -> Optional[Dict[str, Any]]:
    """Use multiple close orthologs to identify a likely locus without mixing coordinate systems."""
    if not discovery_fasta.exists() or discovery_fasta.stat().st_size == 0:
        return None
    run_blast(discovery_fasta, genome_fasta, out_gz, blastn_exe, threads, force)
    blast = load_blast(out_gz)
    if blast.empty:
        return None
    seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(str(discovery_fasta), "fasta")}
    by_ref: Dict[str, List[str]] = defaultdict(list)
    for qid in seqs:
        ref = qid.split("|", 1)[0]
        by_ref[ref].append(qid)
    hints = []
    for ref, ids in by_ref.items():
        sub = blast[blast.qseqid.isin(ids)].copy()
        if sub.empty:
            continue
        def enum(qid: str, fallback: int) -> int:
            m = re.search(r"exon_(\d+)", qid)
            return int(m.group(1)) if m else fallback
        rex = []
        offset = 0
        for i, qid in enumerate(sorted(ids, key=lambda x: enum(x, 10**9)), 1):
            seq = seqs[qid]
            rex.append(RefExon(qid, i, seq, len(seq), offset + 1, offset + len(seq), offset % 3))
            offset += len(seq)
        cand = locus_candidates(sub, rex, max_locus_gap)
        if not cand:
            continue
        c = cand[0].copy()
        n = max(1, len(rex))
        c["reference_panel_id"] = ref
        c["reference_exons"] = n
        c["normalized_rescue_score"] = (
            3.0 * c.get("exon_count", 0) / n +
            c.get("coverage_sum", 0.0) / n +
            c.get("order_coherence", 0.0)
        )
        hints.append(c)
    if not hints:
        return None
    hints.sort(key=lambda x: (x["normalized_rescue_score"], x.get("score", 0)), reverse=True)
    return {k: v for k, v in hints[0].items() if k != "indices"}


def prioritize_candidates_with_rescue(candidates: List[Dict[str, Any]], hint: Optional[Dict[str, Any]],
                                      flank: int = 500_000) -> List[Dict[str, Any]]:
    if not candidates or not hint:
        return candidates
    same = []
    other = []
    hs = int(hint.get("start", 0)); he = int(hint.get("end", 0))
    for c in candidates:
        overlap = c.get("contig") == hint.get("contig") and c.get("strand") == hint.get("strand") and \
                  int(c.get("end", 0)) >= hs - flank and int(c.get("start", 0)) <= he + flank
        (same if overlap else other).append(c)
    return same + other


def load_blast(path: Path) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame(columns=BLAST_COLUMNS)
    try:
        df = pd.read_csv(path, sep="\t", names=BLAST_COLUMNS, header=None,
                         compression="gzip", dtype={"qseqid": str, "sseqid": str,
                                                    "qseq": str, "sseq": str})
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=BLAST_COLUMNS)
    for c in ["pident", "evalue", "bitscore"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    for c in ["length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "qlen", "slen"]:
        df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0).astype(int)
    df["strand"] = df.apply(lambda r: "+" if r.sstart <= r.send else "-", axis=1)
    df["gmin"] = df[["sstart", "send"]].min(axis=1)
    df["gmax"] = df[["sstart", "send"]].max(axis=1)
    return df


def union_coverage(intervals: Iterable[Tuple[int, int]], length: int) -> int:
    ints = sorted((max(1, min(a,b)), min(length, max(a,b))) for a,b in intervals)
    if not ints:
        return 0
    total = 0
    cs, ce = ints[0]
    for s,e in ints[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            total += ce - cs + 1
            cs, ce = s,e
    total += ce - cs + 1
    return total


def order_coherence(cluster: pd.DataFrame, exon_order: Dict[str, int]) -> float:
    med = []
    for q, g in cluster.groupby("qseqid"):
        if q not in exon_order:
            continue
        med.append((exon_order[q], float(statistics.median(((g.sstart + g.send)/2).tolist()))))
    if len(med) <= 1:
        return 0.5
    med.sort()
    strand = cluster.iloc[0]["strand"]
    coords = [x[1] for x in med]
    good = 0
    tot = 0
    for a,b in zip(coords, coords[1:]):
        tot += 1
        if (strand == "+" and b > a) or (strand == "-" and b < a):
            good += 1
    return good/tot if tot else 0.5


def locus_candidates(blast: pd.DataFrame, ref_exons: List[RefExon],
                     max_locus_gap: int = 2_000_000) -> List[Dict[str, Any]]:
    if blast.empty:
        return []
    exon_len = {e.exon: e.length for e in ref_exons}
    exon_order = {e.exon: e.index for e in ref_exons}
    candidates = []
    for (contig, strand), g in blast.groupby(["sseqid", "strand"], sort=False):
        g = g.sort_values("gmin").copy()
        clusters = []
        cur_idx = []
        cur_end = None
        for idx, r in g.iterrows():
            if cur_end is None or r.gmin - cur_end <= max_locus_gap:
                cur_idx.append(idx)
                cur_end = max(cur_end or r.gmax, r.gmax)
            else:
                clusters.append(cur_idx)
                cur_idx = [idx]
                cur_end = r.gmax
        if cur_idx:
            clusters.append(cur_idx)

        for ci, idxs in enumerate(clusters, 1):
            c = g.loc[idxs]
            cov_by_exon = {}
            bits_by_exon = {}
            for q, qg in c.groupby("qseqid"):
                if q not in exon_len:
                    continue
                cov_by_exon[q] = union_coverage(zip(qg.qstart, qg.qend), exon_len[q]) / exon_len[q]
                bits_by_exon[q] = float(qg.bitscore.max())
            exon_count = sum(v >= 0.20 for v in cov_by_exon.values())
            covsum = sum(cov_by_exon.values())
            coherence = order_coherence(c, exon_order)
            bits = sum(bits_by_exon.values())
            score = 1000*exon_count + 500*coherence + 300*covsum + bits/10
            candidates.append({
                "candidate_id": f"{contig}:{strand}:{ci}",
                "contig": contig,
                "strand": strand,
                "start": int(c.gmin.min()),
                "end": int(c.gmax.max()),
                "span": int(c.gmax.max() - c.gmin.min() + 1),
                "exon_count": exon_count,
                "coverage_sum": covsum,
                "order_coherence": coherence,
                "bitscore_sum": bits,
                "score": score,
                "indices": idxs,
            })
    candidates.sort(key=lambda x: x["score"], reverse=True)
    return candidates


# -----------------------------------------------------------------------------
# FASTA random access and sequence context
# -----------------------------------------------------------------------------

def get_seq(index, contig: str, start: int, end: int, strand: str = "+") -> str:
    if contig not in index:
        return ""
    rec = index[contig]
    start = max(1, int(start))
    end = min(len(rec.seq), int(end))
    if start > end:
        return ""
    seq = str(rec.seq[start-1:end]).upper()
    return reverse_complement(seq) if strand == "-" else seq


def n_stats(seq: str) -> Dict[str, Any]:
    seq = (seq or "").upper()
    n = len(seq)
    ncount = seq.count("N")
    runs = [len(m.group(0)) for m in re.finditer(r"N+", seq)]
    return {
        "length": n,
        "n_count": ncount,
        "n_fraction": frac(ncount, n) if n else float("nan"),
        "n_runs": len(runs),
        "longest_n_run": max(runs) if runs else 0,
    }


# -----------------------------------------------------------------------------
# HSP reconstruction
# -----------------------------------------------------------------------------

def parse_hsp_alignment(row: pd.Series) -> Tuple[Dict[int, Dict[str, Any]], List[Dict[str, Any]]]:
    """Return per-query-position calls and insertions within one HSP."""
    qseq = str(row.qseq).upper()
    sseq = str(row.sseq).upper()
    qpos = int(row.qstart) - 1
    scoord = int(row.sstart)
    sstep = 1 if row.strand == "+" else -1
    calls: Dict[int, Dict[str, Any]] = {}
    insertions: List[Dict[str, Any]] = []
    ins_chars = []
    ins_coords = []
    ins_anchor = None

    def flush_ins():
        nonlocal ins_chars, ins_coords, ins_anchor
        if ins_chars:
            seq = "".join(ins_chars)
            if row.strand == "-":
                # sseq from BLAST is already oriented to query, so do not reverse complement.
                pass
            insertions.append({
                "anchor_qpos": int(ins_anchor or 0),
                "sequence": seq,
                "length": len(seq),
                "subject_start": min(ins_coords) if ins_coords else None,
                "subject_end": max(ins_coords) if ins_coords else None,
                "source": "within_hsp",
                "bitscore": float(row.bitscore),
            })
        ins_chars, ins_coords, ins_anchor = [], [], None

    for qc, sc in zip(qseq, sseq):
        if qc != "-":
            flush_ins()
            qpos += 1
            call = {
                "qbase": qc,
                "sbase": sc,
                "scoord": None,
                "bitscore": float(row.bitscore),
                "pident": float(row.pident),
                "hsp_qstart": int(row.qstart),
                "hsp_qend": int(row.qend),
            }
            if sc != "-":
                call["scoord"] = scoord
                scoord += sstep
            calls[qpos] = call
        else:
            if sc != "-":
                if ins_anchor is None:
                    ins_anchor = qpos
                ins_chars.append(sc)
                ins_coords.append(scoord)
                scoord += sstep
    flush_ins()
    return calls, insertions


def choose_primary_hsps(hsps: pd.DataFrame, exon_len: int) -> pd.DataFrame:
    if hsps.empty:
        return hsps
    chosen = []
    covered = set()
    for idx, r in hsps.sort_values(["bitscore", "length"], ascending=False).iterrows():
        qset = set(range(max(1,int(r.qstart)), min(exon_len,int(r.qend))+1))
        novel = len(qset - covered)
        if not qset:
            continue
        if novel >= max(5, int(0.15*len(qset))) or not chosen:
            chosen.append(idx)
            covered |= qset
    return hsps.loc[chosen].sort_values("qstart") if chosen else hsps.iloc[0:0]


def oriented_subject_gap(prev: pd.Series, cur: pd.Series) -> Tuple[int, Optional[Tuple[int,int]]]:
    """Gap between two HSPs that are ordered by increasing query coordinate."""
    if prev.strand != cur.strand or prev.sseqid != cur.sseqid:
        return -1, None
    if prev.strand == "+":
        a = int(prev.send) + 1
        b = int(cur.sstart) - 1
    else:
        a = int(cur.sstart) + 1
        b = int(prev.send) - 1
    if b < a:
        return b-a+1, None
    return b-a+1, (a,b)


def merge_exon_calls(exon: RefExon, hsps: pd.DataFrame, fasta_index, contig: str,
                     strand: str, large_indel_threshold: int = 20) -> Dict[str, Any]:
    # Choose highest-bitscore observation at each query position.
    best_calls: Dict[int, Dict[str, Any]] = {}
    insertion_map: Dict[Tuple[int,str], Dict[str, Any]] = {}
    all_hsp_insertions = []
    for _, row in hsps.iterrows():
        calls, ins = parse_hsp_alignment(row)
        for qpos, c in calls.items():
            if qpos < 1 or qpos > exon.length:
                continue
            if qpos not in best_calls or c["bitscore"] > best_calls[qpos]["bitscore"]:
                best_calls[qpos] = c
        for x in ins:
            key = (x["anchor_qpos"], x["sequence"])
            if key not in insertion_map or x["bitscore"] > insertion_map[key]["bitscore"]:
                insertion_map[key] = x
            all_hsp_insertions.append(x)

    primary = choose_primary_hsps(hsps, exon.length)
    split_events = []
    if len(primary) >= 2:
        rows = [r for _,r in primary.iterrows()]
        for prev, cur in zip(rows, rows[1:]):
            qgap = int(cur.qstart) - int(prev.qend) - 1
            sgap, coords = oriented_subject_gap(prev, cur)
            if sgap < 0:
                continue
            delta = sgap - max(0, qgap)
            if delta >= large_indel_threshold and coords:
                seq = get_seq(fasta_index, contig, coords[0], coords[1], strand)
                # Remove the small query-uncovered component conservatively only from length interpretation,
                # not from sequence, because its exact alignment is unknown.
                split_events.append({
                    "kind": "candidate_large_insertion",
                    "anchor_qpos": int(prev.qend),
                    "query_gap": qgap,
                    "subject_gap": sgap,
                    "delta_length": delta,
                    "sequence": seq,
                    "subject_start": coords[0],
                    "subject_end": coords[1],
                    "source": "between_hsps",
                    "confidence": "MEDIUM",
                })
            elif -delta >= large_indel_threshold:
                split_events.append({
                    "kind": "candidate_large_deletion",
                    "anchor_qpos": int(prev.qend),
                    "query_gap": qgap,
                    "subject_gap": sgap,
                    "delta_length": delta,
                    "sequence": "",
                    "subject_start": None,
                    "subject_end": None,
                    "source": "between_hsps",
                    "confidence": "MEDIUM",
                })

    # Per-position categories.
    recovered = 0
    callable_bases = 0
    aligned_positions = len(best_calls)
    matches = 0
    mismatches = 0
    n_bases = 0
    deletion_positions = []
    substitutions = []
    genomic_coords = []
    projected = [None] * exon.length
    projected_kind = ["missing"] * exon.length

    for p in range(1, exon.length+1):
        c = best_calls.get(p)
        if not c:
            continue
        s = c["sbase"].upper()
        q = exon.seq[p-1]
        if s == "-":
            deletion_positions.append(p)
            projected_kind[p-1] = "deletion"
            continue
        recovered += 1
        projected[p-1] = s
        projected_kind[p-1] = "base"
        if c.get("scoord") is not None:
            genomic_coords.append(int(c["scoord"]))
        if s == "N":
            n_bases += 1
        if s in DNA:
            callable_bases += 1
            if s == q:
                matches += 1
            else:
                mismatches += 1
                cdspos = ref_cds_pos(exon, p)
                codon, codon_pos = codon_of_cds_pos(cdspos)
                substitutions.append({
                    "type": "substitution",
                    "exon": exon.exon,
                    "exon_index": exon.index,
                    "exon_pos": p,
                    "cds_pos": cdspos,
                    "codon": codon,
                    "codon_pos": codon_pos,
                    "ref": q,
                    "alt": s,
                    "subject_coord": c.get("scoord"),
                })

    # contiguous deletion blocks from explicit BLAST gaps
    del_blocks = []
    if deletion_positions:
        s = p0 = deletion_positions[0]
        for p in deletion_positions[1:]:
            if p == p0 + 1:
                p0 = p
            else:
                del_blocks.append((s,p0))
                s = p0 = p
        del_blocks.append((s,p0))

    # Deduplicate insertions and convert to event-like records.
    insertions = []
    for x in insertion_map.values():
        insertions.append({
            "kind": "insertion",
            **x,
            # A gap chosen by BLAST is an alignment hypothesis, not an independently
            # validated genomic frameshift.  Keep it provisional even at high exon QC.
            "confidence": "MEDIUM" if x["length"] >= 1 else "LOW",
            "evidence_class": "alignment_gap_candidate",
            "validation_status": "UNVALIDATED_ALIGNMENT_GAP",
        })
    insertions.extend(split_events)

    missing_positions = [p for p in range(1, exon.length+1) if p not in best_calls]
    missing_blocks = []
    if missing_positions:
        s = p0 = missing_positions[0]
        for p in missing_positions[1:]:
            if p == p0+1:
                p0=p
            else:
                missing_blocks.append((s,p0)); s=p0=p
        missing_blocks.append((s,p0))

    coverage = recovered / exon.length
    aligned_fraction = aligned_positions / exon.length
    callable_fraction = callable_bases / exon.length
    identity = matches / (matches+mismatches) if (matches+mismatches) else 0.0
    n_aligned_fraction = n_bases / recovered if recovered else float("nan")

    return {
        "exon": exon.exon,
        "exon_index": exon.index,
        "exon_length": exon.length,
        "coverage": coverage,
        "aligned_fraction": aligned_fraction,
        "callable_fraction": callable_fraction,
        "identity": identity,
        "n_aligned_fraction": n_aligned_fraction,
        "recovered_bases": recovered,
        "callable_bases": callable_bases,
        "aligned_positions": aligned_positions,
        "matches": matches,
        "mismatches": mismatches,
        "projected": projected,
        "projected_kind": projected_kind,
        "best_calls": best_calls,
        "substitutions": substitutions,
        "deletion_blocks": del_blocks,
        "insertions": insertions,
        "missing_blocks": missing_blocks,
        "genomic_min": min(genomic_coords) if genomic_coords else None,
        "genomic_max": max(genomic_coords) if genomic_coords else None,
        "primary_hsps": primary.to_dict(orient="records"),
    }


# -----------------------------------------------------------------------------
# Confidence, splice motifs, missing exon interpretation
# -----------------------------------------------------------------------------

def exon_confidence(ex: Dict[str, Any], locus: Dict[str, Any], expected_exons: int) -> Tuple[float, str]:
    cov = ex["coverage"]
    ident = ex["identity"]
    nfrac = ex["n_aligned_fraction"]
    if pd.isna(nfrac):
        nfrac = 1.0 if cov == 0 else 0.0
    coherence = float(locus.get("order_coherence", 0.0))
    multi = min(1.0, float(locus.get("exon_count", 0))/max(1, expected_exons))
    score = 0.45*cov + 0.25*ident + 0.15*coherence + 0.10*multi + 0.05*(1-min(1.0,nfrac))
    return score, confidence_grade(score)


def splice_motifs(ex: Dict[str, Any], exon: RefExon, fasta_index, contig: str, strand: str,
                  n_exons: int) -> Dict[str, Any]:
    """Inspect splice dinucleotides only when BLAST recovered the exact exon endpoints.

    v3.2 used genomic_min/genomic_max of the recovered HSP footprint.  Those coordinates can
    stop inside an exon and therefore manufacture a false noncanonical splice motif.  v3.4
    requires qpos 1 / qpos exon.length to have explicit genomic coordinates before testing the
    corresponding boundary.
    """
    out = {
        "acceptor": "", "donor": "", "acceptor_status": "NA", "donor_status": "NA",
        "acceptor_genomic_start": None, "acceptor_genomic_end": None,
        "donor_genomic_start": None, "donor_genomic_end": None,
        "acceptor_context": "", "donor_context": "",
        "boundary_method": "exact_query_endpoint",
        "acceptor_testable": False, "donor_testable": False,
    }
    calls = ex.get("best_calls", {}) or {}
    qfirst = calls.get(1)
    qlast = calls.get(exon.length)
    # Require strong recovery overall; endpoint coordinates are the decisive requirement.
    if float(ex.get("coverage", 0) or 0) < 0.90:
        return out

    if exon.index > 1 and qfirst and qfirst.get("scoord") is not None and str(qfirst.get("sbase", "")) in DNA:
        c = int(qfirst["scoord"])
        if strand == "+":
            acc_s, acc_e = c - 2, c - 1
        else:
            acc_s, acc_e = c + 1, c + 2
        acceptor = get_seq(fasta_index, contig, acc_s, acc_e, strand)
        out["acceptor"] = acceptor
        out["acceptor_genomic_start"], out["acceptor_genomic_end"] = acc_s, acc_e
        out["acceptor_context"] = get_seq(fasta_index, contig, min(acc_s, c)-75, max(acc_e, c)+75, strand)
        out["acceptor_testable"] = len(acceptor) == 2 and set(acceptor) <= DNA
        if out["acceptor_testable"]:
            out["acceptor_status"] = "CANONICAL" if acceptor == "AG" else ("AC_MINOR" if acceptor == "AC" else "NONCANONICAL")

    if exon.index < n_exons and qlast and qlast.get("scoord") is not None and str(qlast.get("sbase", "")) in DNA:
        c = int(qlast["scoord"])
        if strand == "+":
            don_s, don_e = c + 1, c + 2
        else:
            don_s, don_e = c - 2, c - 1
        donor = get_seq(fasta_index, contig, don_s, don_e, strand)
        out["donor"] = donor
        out["donor_genomic_start"], out["donor_genomic_end"] = don_s, don_e
        out["donor_context"] = get_seq(fasta_index, contig, min(don_s, c)-75, max(don_e, c)+75, strand)
        out["donor_testable"] = len(donor) == 2 and set(donor) <= DNA
        if out["donor_testable"]:
            out["donor_status"] = "CANONICAL" if donor in {"GT", "GC"} else ("AT_MINOR" if donor == "AT" else "NONCANONICAL")
    return out

def expected_missing_interval(exon_i: int, exon_results: Dict[int, Dict[str, Any]],
                              strand: str) -> Optional[Tuple[int,int]]:
    prev = exon_results.get(exon_i-1)
    nxt = exon_results.get(exon_i+1)
    if not prev or not nxt:
        return None
    if prev.get("genomic_min") is None or nxt.get("genomic_min") is None:
        return None
    if strand == "+":
        a = int(prev["genomic_max"]) + 1
        b = int(nxt["genomic_min"]) - 1
    else:
        a = int(nxt["genomic_max"]) + 1
        b = int(prev["genomic_min"]) - 1
    if b < a:
        return None
    return a,b


# -----------------------------------------------------------------------------
# Variant/event calling
# -----------------------------------------------------------------------------

def make_event(event_type: str, exon: RefExon, exon_pos: Optional[int],
               details: Dict[str, Any], confidence: str, disruptive: bool = True) -> Dict[str, Any]:
    cdspos = ref_cds_pos(exon, exon_pos) if exon_pos else None
    codon, codon_pos = codon_of_cds_pos(cdspos) if cdspos else (None,None)
    d = {
        "event_type": event_type,
        "exon": exon.exon,
        "exon_index": exon.index,
        "exon_pos": exon_pos,
        "cds_pos": cdspos,
        "reference_codon": codon,
        "codon_pos": codon_pos,
        "confidence": confidence,
        "gene_disrupting": disruptive,
    }
    d.update(details)
    return d


def build_target_cds(ref_exons: List[RefExon], exon_results: Dict[int, Dict[str, Any]]) -> Tuple[str, List[Optional[int]]]:
    """Build target CDS in primary-reference exon order, retaining insertions and omitting explicit deletions.

    Missing reference positions become N so an assembly gap is not mistaken for a deletion.
    Returns sequence and mapping from target base index to primary-reference CDS position or insertion anchor.
    """
    seq_parts = []
    mapping: List[Optional[int]] = []
    for exon in ref_exons:
        ex = exon_results[exon.index]
        ins_by_anchor = defaultdict(list)
        for ins in ex["insertions"]:
            if ins.get("kind") == "insertion" and ins.get("source") == "within_hsp":
                ins_by_anchor[int(ins["anchor_qpos"])].append(ins)
        # Insertions before first ref base (anchor 0)
        for ins in sorted(ins_by_anchor.get(0, []), key=lambda x: -x.get("bitscore",0))[:1]:
            seq_parts.append(ins["sequence"])
            mapping.extend([exon.cds_start-1]*len(ins["sequence"]))
        for p in range(1, exon.length+1):
            kind = ex["projected_kind"][p-1]
            base = ex["projected"][p-1]
            cdspos = ref_cds_pos(exon,p)
            if kind == "deletion":
                pass
            elif kind == "base" and base:
                seq_parts.append(base)
                mapping.append(cdspos)
            else:
                seq_parts.append("N")
                mapping.append(cdspos)
            for ins in sorted(ins_by_anchor.get(p, []), key=lambda x: -x.get("bitscore",0))[:1]:
                seq_parts.append(ins["sequence"])
                mapping.extend([cdspos]*len(ins["sequence"]))
    return "".join(seq_parts), mapping



def validate_local_indel_geometry(exon: RefExon, ex: Dict[str, Any],
                                  event_start: int, event_end: int,
                                  expected_delta: int, flank_nt: int = 15) -> Dict[str, Any]:
    """Validate an indel using two-sided homologous anchors rather than BLAST gap placement.

    The test asks whether the *actual genomic distance* between mapped flanking reference bases
    differs from the homologous reference span by the proposed indel length.  Both flanks must
    also have strong base identity.  This does not prove biological fixation, but it is a much
    stronger assembly-level indel observation than a raw HSP gap.
    """
    calls = ex.get("best_calls", {}) or {}
    projected = ex.get("projected", []) or []
    kinds = ex.get("projected_kind", []) or []
    s0 = max(1, int(event_start)); e0 = min(exon.length, int(event_end))
    left_range = range(max(1, s0 - flank_nt), s0)
    right_range = range(e0 + 1, min(exon.length, e0 + flank_nt) + 1)

    def good_positions(rr):
        out = []
        for p in rr:
            c = calls.get(p)
            if not c or c.get("scoord") is None:
                continue
            if p-1 >= len(projected) or p-1 >= len(kinds) or kinds[p-1] != "base":
                continue
            b = str(projected[p-1] or "").upper()
            if b not in DNA:
                continue
            out.append(p)
        return out

    lp = good_positions(left_range); rp = good_positions(right_range)
    def ident(ps):
        if not ps:
            return float("nan")
        m = 0
        for p in ps:
            m += int(str(projected[p-1]).upper() == exon.seq[p-1])
        return m / len(ps)
    li, ri = ident(lp), ident(rp)
    out = {
        "local_indel_validated": False,
        "local_validation_method": "two_sided_reference_to_genome_span",
        "local_left_flank_bases": len(lp), "local_right_flank_bases": len(rp),
        "local_left_flank_identity": li, "local_right_flank_identity": ri,
        "local_reference_span": None, "local_genomic_span": None,
        "local_observed_delta": None, "local_expected_delta": int(expected_delta),
    }
    if len(lp) < 8 or len(rp) < 8 or not math.isfinite(li) or not math.isfinite(ri) or li < 0.80 or ri < 0.80:
        out["local_validation_reason"] = "insufficient/high-divergence two-sided flanking anchors"
        return out
    ql = min(lp); qr = max(rp)
    lc = calls.get(ql, {}).get("scoord"); rc = calls.get(qr, {}).get("scoord")
    if lc is None or rc is None:
        out["local_validation_reason"] = "flanking genomic coordinates unavailable"
        return out
    ref_span = qr - ql + 1
    genome_span = abs(int(rc) - int(lc)) + 1
    delta = genome_span - ref_span
    out.update({
        "local_reference_span": ref_span, "local_genomic_span": genome_span,
        "local_observed_delta": delta,
        "local_indel_validated": bool(delta == int(expected_delta)),
        "local_validation_reason": (
            "genomic span delta matches proposed indel with strong two-sided flanks"
            if delta == int(expected_delta) else
            f"genomic span delta {delta} does not match proposed indel delta {int(expected_delta)}"
        ),
    })
    return out



def validate_direct_codon_mapping(ref_exons: List[RefExon], exon_results: Dict[int, Dict[str, Any]],
                                  cds_positions: Sequence[int]) -> Dict[str, Any]:
    """Validate a substitution-based codon call directly against mapped genomic bases.

    A premature stop is considered locally validated only when all three homologous bases are
    mapped, are contiguous in the genome in coding order, and come from reasonably high-identity
    HSP evidence. This prevents a projected codon assembled across alignment discontinuities from
    being treated as a direct disabling mutation.
    """
    calls=[]
    for cp in cds_positions:
        rex=next((e for e in ref_exons if e.cds_start <= int(cp) <= e.cds_end), None)
        if rex is None:
            return {"direct_local_validated":False,"direct_validation_reason":"CDS position outside reference exons"}
        ep=int(cp)-rex.cds_start+1
        c=(exon_results.get(rex.index,{}) or {}).get("best_calls",{}).get(ep)
        if not c or c.get("scoord") is None or str(c.get("sbase","")).upper() not in DNA:
            return {"direct_local_validated":False,"direct_validation_reason":"one or more codon bases lack an unambiguous genomic mapping"}
        calls.append((rex.index,ep,int(c["scoord"]),float(c.get("pident",0.0) or 0.0),str(c.get("sbase","")).upper(),str(rex.seq[ep-1]).upper()))
    coords=[x[2] for x in calls]
    # Across an exon junction genomic continuity is not expected; require a single exon for a
    # high-confidence direct codon event. Junction-spanning codons remain candidate evidence.
    same_exon=len({x[0] for x in calls})==1
    diffs=[coords[i+1]-coords[i] for i in range(len(coords)-1)]
    contiguous=same_exon and (all(d==1 for d in diffs) or all(d==-1 for d in diffs))
    min_pid=min(x[3] for x in calls) if calls else 0.0
    ok=bool(contiguous and min_pid >= 85.0)
    return {
        "direct_local_validated":ok,
        "direct_validation_method":"three_base_genomic_contiguity",
        "direct_genomic_coords":";".join(map(str,coords)),
        "direct_min_hsp_identity":min_pid,
        "direct_target_codon":"".join(x[4] for x in calls),
        "direct_reference_codon":"".join(x[5] for x in calls),
        "direct_validation_reason":(
            "all codon bases map contiguously in coding order with >=85% HSP identity" if ok else
            "codon mapping is discontinuous/junction-spanning or below 85% HSP identity"
        ),
    }

def call_events(ref_exons: List[RefExon], ref_cds: str,
                exon_results: Dict[int, Dict[str, Any]],
                fasta_index, contig: str, strand: str,
                locus_n: Dict[str, Any]) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    events: List[Dict[str, Any]] = []
    all_variants: List[Dict[str, Any]] = []

    # Small substitutions and explicit indels.
    for exon in ref_exons:
        ex = exon_results[exon.index]
        all_variants.extend(ex["substitutions"])
        grade = ex["confidence"]

        for s,e in ex["deletion_blocks"]:
            length = e-s+1
            typ = "candidate_frameshift_deletion" if length % 3 else "candidate_inframe_deletion"
            local_val = validate_local_indel_geometry(exon, ex, s, e, -length)
            ev = make_event(typ, exon, s, {
                "length": length,
                "exon_end_pos": e,
                "sequence": exon.seq[s-1:e],
                "frame_delta": -length,
                "source": "aligned_hsp_gap",
                "evidence_class": "alignment_gap_candidate",
                "validation_status": "LOCAL_GEOMETRY_VALIDATED" if local_val.get("local_indel_validated") else "UNVALIDATED_ALIGNMENT_GAP",
                "reason": "subject gap inside BLAST HSP; local two-sided geometry checked independently of gap placement",
                **local_val,
            }, "MEDIUM" if grade in {"HIGH", "MEDIUM"} else grade, disruptive=(length % 3 != 0))
            events.append(ev)
            all_variants.append({**ev, "type": typ})

        for ins in ex["insertions"]:
            if ins.get("kind") not in {"insertion", "candidate_large_insertion", "candidate_large_deletion"}:
                continue
            if ins.get("kind") == "candidate_large_deletion":
                length = abs(int(ins.get("delta_length",0)))
                typ = "candidate_frameshift_deletion" if length % 3 else "candidate_inframe_deletion"
                events.append(make_event(typ, exon, max(1,int(ins.get("anchor_qpos",1))), {
                    "length": length,
                    "frame_delta": -length,
                    "source": ins.get("source"),
                    "subject_gap": ins.get("subject_gap"),
                    "query_gap": ins.get("query_gap"),
                }, "MEDIUM", disruptive=(length % 3 != 0)))
                continue
            seq = str(ins.get("sequence", ""))
            length = int(ins.get("length", ins.get("delta_length", len(seq))))
            # All indels inferred solely from BLAST gap placement are provisional.
            # True frameshift promotion is handled later using annotation/locus/ORF and
            # phylogenetic evidence rather than by the aligner's gap choice alone.
            typ = "candidate_frameshift_insertion" if length % 3 else "candidate_inframe_insertion"
            if ins.get("kind") == "candidate_large_insertion":
                typ = "candidate_large_frameshift_insertion" if length % 3 else "candidate_large_inframe_insertion"
            anchor = max(1, int(ins.get("anchor_qpos", 1)))
            local_val = validate_local_indel_geometry(exon, ex, anchor, anchor, length)
            events.append(make_event(typ, exon, anchor, {
                "length": length,
                "sequence": seq,
                "sequence_md5": md5_text(seq) if seq else "",
                "frame_delta": length,
                "source": ins.get("source"),
                "subject_start": ins.get("subject_start"),
                "subject_end": ins.get("subject_end"),
                "evidence_class": "alignment_gap_candidate",
                "validation_status": "LOCAL_GEOMETRY_VALIDATED" if local_val.get("local_indel_validated") else "UNVALIDATED_ALIGNMENT_GAP",
                "reason": "query gap inside/split BLAST alignment; local two-sided geometry checked independently of gap placement",
                **local_val,
            }, "MEDIUM" if ins.get("confidence", grade) in {"HIGH", "MEDIUM"} else ins.get("confidence", grade),
               disruptive=(length % 3 != 0)))

        # Missing blocks are informational unless strong flanking evidence supports deletion.
        for s,e in ex["missing_blocks"]:
            length = e-s+1
            all_variants.append({
                "type": "unrecovered_sequence",
                "exon": exon.exon,
                "exon_index": exon.index,
                "exon_pos": s,
                "exon_end_pos": e,
                "length": length,
            })

    # Probable whole-exon deletion versus unresolved exon.
    for exon in ref_exons:
        ex = exon_results[exon.index]
        if ex["coverage"] >= 0.20:
            continue
        interval = expected_missing_interval(exon.index, exon_results, strand)
        if interval:
            seq = get_seq(fasta_index, contig, interval[0], interval[1], "+")
            ns = n_stats(seq)
            flanks_good = exon_results[exon.index-1]["coverage"] >= 0.70 and exon_results[exon.index+1]["coverage"] >= 0.70
            assembled = ns["length"] > 0 and ns["n_fraction"] <= 0.05 and ns["longest_n_run"] < 100
            if flanks_good and assembled:
                events.append(make_event("probable_exon_deletion", exon, 1, {
                    "length": exon.length,
                    "interval_start": interval[0],
                    "interval_end": interval[1],
                    "interval_n_fraction": ns["n_fraction"],
                    "reason": "flanking exons recovered on same locus and intervening genome interval is assembled",
                }, "HIGH" if ex["coverage"] == 0 else "MEDIUM", disruptive=True))
            else:
                events.append(make_event("exon_unresolved", exon, 1, {
                    "length": exon.length,
                    "interval_start": interval[0],
                    "interval_end": interval[1],
                    "interval_n_fraction": ns.get("n_fraction"),
                    "reason": "low exon recovery but deletion cannot be separated confidently from assembly/alignment failure",
                }, "LOW", disruptive=False))
        else:
            events.append(make_event("exon_unresolved", exon, 1, {
                "length": exon.length,
                "reason": "low recovery and insufficient flanking-exon evidence",
            }, "LOW", disruptive=False))

    # Potential splice motif disruptions.
    for exon in ref_exons:
        ex = exon_results[exon.index]
        sp = ex.get("splice", {})
        if sp.get("acceptor_status") == "NONCANONICAL":
            events.append(make_event("potential_splice_acceptor_disruption", exon, 1, {
                "motif": sp.get("acceptor"),
                "genomic_start": sp.get("acceptor_genomic_start"), "genomic_end": sp.get("acceptor_genomic_end"),
                "assembly_genomic_context": sp.get("acceptor_context", ""),
                "reason": "noncanonical 2-bp acceptor motif; requires manual/annotation validation",
            }, "MEDIUM", disruptive=True))
        if sp.get("donor_status") == "NONCANONICAL":
            events.append(make_event("potential_splice_donor_disruption", exon, exon.length, {
                "motif": sp.get("donor"),
                "genomic_start": sp.get("donor_genomic_start"), "genomic_end": sp.get("donor_genomic_end"),
                "assembly_genomic_context": sp.get("donor_context", ""),
                "reason": "noncanonical 2-bp donor motif; requires manual/annotation validation",
            }, "MEDIUM", disruptive=True))

    # Codon-level consequences from projected target bases in reference frame where no indel crosses the codon.
    ref_prot = str(Seq(ref_cds).translate())
    projected_ref = {}
    indel_ref_positions = set()
    for exon in ref_exons:
        ex = exon_results[exon.index]
        for p in range(1,exon.length+1):
            cdspos = ref_cds_pos(exon,p)
            if ex["projected_kind"][p-1] == "base":
                projected_ref[cdspos] = ex["projected"][p-1]
            if ex["projected_kind"][p-1] == "deletion":
                indel_ref_positions.add(cdspos)
        for ins in ex["insertions"]:
            if ins.get("kind") in {"insertion", "candidate_large_insertion"}:
                p = int(ins.get("anchor_qpos",1))
                if 1 <= p <= exon.length:
                    indel_ref_positions.add(ref_cds_pos(exon,p))

    for codon_idx in range(1, len(ref_cds)//3 + 1):
        ps = [3*codon_idx-2, 3*codon_idx-1, 3*codon_idx]
        if any(p in indel_ref_positions for p in ps):
            continue
        if not all(p in projected_ref and projected_ref[p] in DNA for p in ps):
            continue
        alt_codon = "".join(projected_ref[p] for p in ps)
        ref_codon = ref_cds[ps[0]-1:ps[-1]]
        alt_aa = str(Seq(alt_codon).translate())
        ref_aa = str(Seq(ref_codon).translate())
        if alt_aa == "*" and ref_aa != "*":
            # locate exon containing first base of codon
            exon = next(e for e in ref_exons if e.cds_start <= ps[0] <= e.cds_end)
            exonpos = ps[0] - exon.cds_start + 1
            direct_val = validate_direct_codon_mapping(ref_exons, exon_results, ps)
            events.append(make_event("premature_stop", exon, exonpos, {
                "target_codon": codon_idx,
                "ref_codon_seq": ref_codon,
                "alt_codon_seq": alt_codon,
                "ref_aa": ref_aa,
                "alt_aa": alt_aa,
                "validation_status": "DIRECT_CODON_VALIDATED" if direct_val.get("direct_local_validated") else "DIRECT_CODON_UNVALIDATED",
                **direct_val,
            }, exon_results[exon.index]["confidence"], disruptive=True))

    # Start/stop loss.
    first3 = [projected_ref.get(i) for i in (1,2,3)]
    if all(x in DNA for x in first3):
        alt = "".join(first3)
        if alt != ref_cds[:3] and str(Seq(alt).translate()) != "M":
            direct_val = validate_direct_codon_mapping(ref_exons, exon_results, (1,2,3))
            events.append(make_event("start_lost", ref_exons[0], 1, {
                "ref_codon_seq": ref_cds[:3], "alt_codon_seq": alt,
                "validation_status": "DIRECT_CODON_VALIDATED" if direct_val.get("direct_local_validated") else "DIRECT_CODON_UNVALIDATED",
                **direct_val,
            }, exon_results[1]["confidence"], disruptive=True))
    lastps = [len(ref_cds)-2, len(ref_cds)-1, len(ref_cds)]
    last3 = [projected_ref.get(i) for i in lastps]
    if all(x in DNA for x in last3):
        alt = "".join(last3)
        if str(Seq(ref_cds[-3:]).translate()) == "*" and str(Seq(alt).translate()) != "*":
            direct_val = validate_direct_codon_mapping(ref_exons, exon_results, lastps)
            events.append(make_event("stop_lost", ref_exons[-1], ref_exons[-1].length-2, {
                "ref_codon_seq": ref_cds[-3:], "alt_codon_seq": alt,
                "validation_status": "DIRECT_CODON_VALIDATED" if direct_val.get("direct_local_validated") else "DIRECT_CODON_UNVALIDATED",
                **direct_val,
            }, exon_results[ref_exons[-1].index]["confidence"], disruptive=True))

    # Translate reconstructed target to locate downstream stops, including consequences of frameshifts.
    target_cds, mapping = build_target_cds(ref_exons, exon_results)
    translatable_len = (len(target_cds)//3)*3
    target_prot = str(Seq(target_cds[:translatable_len]).translate()) if translatable_len >= 3 else ""
    frame_events = sorted(
        [e for e in events if "frameshift" in e["event_type"] and e.get("frame_delta")],
        key=lambda e: e.get("cds_pos") or 10**12,
    )
    seen_frameshift_blocks = set()
    for i, aa in enumerate(target_prot[:-1], 1):
        if aa != "*":
            continue
        tstart = (i-1)*3
        anchors = [p for p in mapping[tstart:tstart+3] if p]
        if not anchors:
            continue
        anchor = int(statistics.median(anchors))
        upstream = [e for e in frame_events if (e.get("cds_pos") or 0) <= anchor]
        cum = sum(int(e.get("frame_delta",0)) for e in upstream) % 3
        if cum:
            # Report the first stop reached in each distinct uncompensated frameshift block.
            block_key = tuple((e.get("cds_pos"), e.get("frame_delta")) for e in upstream)
            if block_key in seen_frameshift_blocks:
                continue
            seen_frameshift_blocks.add(block_key)
            exon = next((e for e in ref_exons if e.cds_start <= anchor <= e.cds_end), ref_exons[-1])
            ep = max(1, min(exon.length, anchor - exon.cds_start + 1))
            events.append(make_event("frameshift_induced_stop", exon, ep, {
                "target_codon": i,
                "reference_anchor_cds_pos": anchor,
                "cumulative_frame_offset": cum,
                "upstream_frameshift_events": len(upstream),
            }, "MEDIUM", disruptive=True))

    return events, all_variants


EVENT_ADJUDICATION_SCHEMA = "v3.9-event-evidence-v1"
EVENT_EVIDENCE_ORDER = {
    "E0_NOISE": 0,
    "E1_CANDIDATE": 1,
    "E2_SUPPORTED": 2,
    "E3_VALIDATED": 3,
    "E4_REPLICATED": 4,
}

CROSS_SPECIES_RECONCILIATION_SCHEMA = "v3.14-cross-species-flank-v2"


def _append_reason_once(event: Dict[str, Any], field: str, message: str) -> None:
    """Append a semicolon-delimited audit message exactly once."""
    if not message:
        return
    prev = str(event.get(field, "") or "")
    if message in prev:
        return
    event[field] = prev + ("; " if prev else "") + message


def _projection_callable_fraction(seq: str) -> float:
    s = str(seq or "").upper()
    if not s:
        return float("nan")
    return sum(c in DNA for c in s) / len(s)


def _pairwise_identity_ignoring_n(a: str, b: str) -> Tuple[float, int]:
    """Identity across homologous reference-coordinate strings, ignoring N/gap columns."""
    matches = informative = 0
    for x, y in zip(str(a or "").upper(), str(b or "").upper()):
        if x in DNA and y in DNA:
            informative += 1
            matches += int(x == y)
    return (matches / informative if informative else float("nan")), informative


def _event_reference_interval(event: Dict[str, Any], ref_len: int) -> Optional[Tuple[int, int]]:
    """Return a small 1-based primary-CDS interval covering the event anchor."""
    cp = _as_int(event.get("cds_pos"))
    if not cp or ref_len <= 0:
        return None
    et = str(event.get("event_type", "") or "")
    ln = abs(_as_int(event.get("length"), 0) or 0)
    if et in {"premature_stop", "start_lost", "stop_lost"}:
        width = 3
    elif "deletion" in et:
        width = max(1, ln)
    else:
        # Insertions are anchored between reference bases and do not consume reference sequence.
        width = 1
    return max(1, cp), min(ref_len, cp + width - 1)


def _event_flank_context_from_projection(projection: str, event: Dict[str, Any],
                                         flank_nt: int = 60) -> Dict[str, Any]:
    """Extract homologous left/right flanks and event-center callability from a reference projection."""
    seq = str(projection or "").upper()
    iv = _event_reference_interval(event, len(seq))
    if not seq or iv is None:
        return {"tested": False, "left": "", "right": "", "center": "",
                "center_callable_fraction": float("nan"), "window_callable_fraction": float("nan")}
    st, en = iv
    # Python slices below are zero-based; st/en are inclusive 1-based.
    left = seq[max(0, st - 1 - int(flank_nt)): st - 1]
    center = seq[st - 1: en]
    right = seq[en: min(len(seq), en + int(flank_nt))]
    window = left + center + right
    return {
        "tested": True, "left": left, "right": right, "center": center,
        "center_callable_fraction": _projection_callable_fraction(center),
        "window_callable_fraction": _projection_callable_fraction(window),
    }


def _events_equivalent_for_reconciliation(a: Dict[str, Any], b: Dict[str, Any],
                                           position_tolerance: int = 4) -> bool:
    """Match the same biological lesion even when a repeat slides the normalized gap a few nt."""
    ka = str(a.get("normalized_event_key", "") or "")
    kb = str(b.get("normalized_event_key", "") or "")
    if ka and kb and ka == kb:
        return True
    ta, tb = str(a.get("event_type", "") or ""), str(b.get("event_type", "") or "")
    if ta != tb:
        return False
    if _as_int(a.get("exon_index")) != _as_int(b.get("exon_index")):
        return False
    if ta in {"premature_stop", "start_lost", "stop_lost"}:
        return _as_int(a.get("cds_pos")) == _as_int(b.get("cds_pos")) and (
            not a.get("normalized_derived_allele") or not b.get("normalized_derived_allele") or
            str(a.get("normalized_derived_allele")) == str(b.get("normalized_derived_allele"))
        )
    if "insertion" in ta or "deletion" in ta:
        la, lb = abs(_as_int(a.get("length"), 0) or 0), abs(_as_int(b.get("length"), 0) or 0)
        if la != lb:
            return False
        pa = _as_int(a.get("normalized_exon_pos"), _as_int(a.get("exon_pos")))
        pb = _as_int(b.get("normalized_exon_pos"), _as_int(b.get("exon_pos")))
        return pa is not None and pb is not None and abs(pa - pb) <= int(position_tolerance)
    return False


def _result_callable_fraction(result: Dict[str, Any]) -> float:
    ex = result.get("exons", []) or []
    if not ex:
        return 0.0
    n = sum(1 for x in ex if str(x.get("confidence", "")) in {"HIGH", "MEDIUM"} and
            _as_float(x.get("coverage"), 0.0) >= 0.70)
    return n / len(ex)


def _intact_like_comparator(result: Dict[str, Any], ignore_event: Optional[Dict[str, Any]] = None) -> bool:
    """Independent pre-state evidence that a relative carries a plausibly functional ortholog.

    This intentionally avoids using the final species state, preventing circular reconciliation.
    """
    if not result or result.get("status") != "ok" or _result_callable_fraction(result) < 0.90:
        return False
    ann = result.get("annotation_audit", {}) or {}
    ann_ident = _as_float(ann.get("selected_locus_annotation_identity"), float("nan"))
    ann_clean = bool(
        truthy(ann.get("annotation_can_veto_loss", False)) and
        str(ann.get("selected_locus_annotation_concordance", "")).startswith("CONCORDANT") and
        (not math.isfinite(ann_ident) or ann_ident >= float(joint_intact_min_identity))
    )
    mp = result.get("miniprot", {}) or {}
    mp_clean = bool(
        str(mp.get("status", "")) == "OK" and truthy(mp.get("selected_locus_supported", False)) and
        not truthy(mp.get("orthology_ambiguous", False)) and not truthy(mp.get("orthology_conflict", False)) and
        (_as_int(mp.get("frameshift_count"), 0) or 0) == 0 and (_as_int(mp.get("stop_codon_count"), 0) or 0) == 0 and
        (not math.isfinite(_as_float(mp.get("protein_coverage"), float("nan"))) or _as_float(mp.get("protein_coverage"), 0.0) >= 0.85)
    )
    other_loss = False
    for e in result.get("events", []) or []:
        if ignore_event is not None and _events_equivalent_for_reconciliation(ignore_event, e):
            continue
        if truthy(e.get("loss_support_event")) and _event_evidence_rank(e.get("event_evidence_level")) >= 3:
            other_loss = True
            break
    return bool((ann_clean or mp_clean) and not other_loss)


def _panel_token(v: Any) -> str:
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return ""
    x = str(v).strip()
    return "" if x.lower() in {"", "nan", "none", "null"} else x

def _relative_priority(a: Dict[str, Any], b: Dict[str, Any]) -> int:
    """Prefer same named clade, then suborder, then analysis role for lesion reconciliation."""
    if not a or not b:
        return 0
    ac, bc = _panel_token(a.get("Panel Clade")), _panel_token(b.get("Panel Clade"))
    if ac and ac == bc:
        return 3
    aso, bso = _panel_token(a.get("Panel Suborder")), _panel_token(b.get("Panel Suborder"))
    if aso and aso == bso:
        return 2
    ar, br = _panel_token(a.get("Panel Role")), _panel_token(b.get("Panel Role"))
    if ar and ar == br:
        return 1
    return 0


def reconcile_cross_species_lesions(results: List[Dict[str, Any]], panel: pd.DataFrame, ref_cds: str,
                                    *, flank_nt: int = 60, min_flank_identity: float = 0.85,
                                    min_informative_flank_bases: int = 20,
                                    min_center_callable_fraction: float = 0.80) -> pd.DataFrame:
    """Resolve discordant species calls by comparing lesions and homologous flanks in close relatives.

    The pass is deliberately asymmetric:
      * a lesion shared with a clean/intact-like close relative is vetoed as standalone loss evidence;
      * a lesion absent from callable close relatives with conserved flanks strengthens lineage specificity;
      * absence alone never validates a raw BLAST gap. At least one direct local genomic signal is
        still required before any evidence-tier promotion.

    This specifically prevents sister taxa such as Hippopotamus and Hexaprotodon from receiving
    opposite hard states solely because the same allele was adjudicated differently in each assembly.
    """
    panel_map = {str(x.get("Species Key", "")): x for x in panel.to_dict(orient="records")}
    result_map = {str(r.get("species_key", "")): r for r in results if r.get("species_key")}
    rows: List[Dict[str, Any]] = []
    if not ref_cds:
        return pd.DataFrame()

    for sp, r in result_map.items():
        if r.get("status") != "ok":
            continue
        p = panel_map.get(sp, {})
        # Compare only with the closest available panel stratum.
        candidates = []
        for osp, orr in result_map.items():
            if osp == sp or orr.get("status") != "ok":
                continue
            pri = _relative_priority(p, panel_map.get(osp, {}))
            if pri > 0:
                candidates.append((pri, osp, orr))
        if not candidates:
            continue
        max_pri = max(x[0] for x in candidates)
        relatives = [(osp, orr) for pri, osp, orr in candidates if pri == max_pri]

        for e in r.get("events", []) or []:
            if _event_evidence_rank(e.get("event_evidence_level")) < 1:
                continue
            if not truthy(e.get("gene_disrupting", False)):
                continue
            et = str(e.get("event_type", "") or "")
            if et == "frameshift_induced_stop":
                continue
            carrier_ctx = _event_flank_context_from_projection(r.get("target_cds_reference_projection", ""), e, flank_nt)
            if not carrier_ctx.get("tested"):
                continue

            shared = []
            shared_intact_like = []
            callable_absent = []
            unresolved = []
            identities = []
            left_identities = []
            right_identities = []
            informative_flank_bases = []
            for osp, orr in relatives:
                other_events = orr.get("events", []) or []
                equivalent = next((oe for oe in other_events if _events_equivalent_for_reconciliation(e, oe)), None)
                other_ctx = _event_flank_context_from_projection(orr.get("target_cds_reference_projection", ""), e, flank_nt)
                if not other_ctx.get("tested"):
                    unresolved.append(osp); continue
                li, ln = _pairwise_identity_ignoring_n(carrier_ctx.get("left", ""), other_ctx.get("left", ""))
                ri, rn = _pairwise_identity_ignoring_n(carrier_ctx.get("right", ""), other_ctx.get("right", ""))
                info = ln + rn
                vals = [x for x in (li, ri) if math.isfinite(x)]
                flank_ident = min(vals) if vals else float("nan")
                if math.isfinite(flank_ident):
                    identities.append(flank_ident)
                if math.isfinite(li): left_identities.append(li)
                if math.isfinite(ri): right_identities.append(ri)
                informative_flank_bases.append(info)
                flank_good = bool(
                    info >= int(min_informative_flank_bases) and math.isfinite(flank_ident) and
                    flank_ident >= float(min_flank_identity)
                )
                if equivalent and flank_good:
                    shared.append(osp)
                    if _intact_like_comparator(orr, equivalent):
                        shared_intact_like.append(osp)
                elif not equivalent and flank_good and _as_float(other_ctx.get("center_callable_fraction"), 0.0) >= float(min_center_callable_fraction):
                    callable_absent.append(osp)
                else:
                    unresolved.append(osp)

            status = "UNRESOLVED"
            veto = False
            boosted = False
            reason = "close-relative flanking evidence was insufficient to change the event tier"
            if shared_intact_like:
                status = "SHARED_WITH_INTACT_LIKE_RELATIVE"
                veto = True
                e["cross_species_loss_veto"] = True
                e["loss_support_event"] = False
                reason = (
                    "the same lesion is present in close relative(s) with conserved flanks and independent intact-like "
                    "gene evidence; the allele may be tolerated/compensated or reflect systematic alignment placement and "
                    "cannot by itself support gene loss"
                )
                _append_reason_once(e, "event_adjudication_reason", reason)
                # Apply the same causal veto to the equivalent event in the intact-like carrier.
                # This keeps a shared allele from making one sister species CLEAR_LOSS while the
                # other remains INTACT merely because the local alignment tier differed.
                for osp in shared_intact_like:
                    orr = result_map.get(osp, {})
                    oe = next((x for x in (orr.get("events", []) or []) if _events_equivalent_for_reconciliation(e, x)), None)
                    if oe is not None:
                        oe["cross_species_loss_veto"] = True
                        oe["loss_support_event"] = False
                        oe["cross_species_reconciliation_schema"] = CROSS_SPECIES_RECONCILIATION_SCHEMA
                        oe["cross_species_reconciliation_status"] = "SHARED_WITH_INTACT_LIKE_RELATIVE"
                        oe["cross_species_intact_like_carriers"] = osp
                        _append_reason_once(oe, "event_adjudication_reason", reason)
            elif callable_absent:
                status = "LINEAGE_SPECIFIC_WITH_CONSERVED_FLANKS"
                direct_local = bool(
                    truthy(e.get("local_indel_validated")) or truthy(e.get("local_realign_validated")) or
                    truthy(e.get("direct_local_validated"))
                )
                rank = _event_evidence_rank(e.get("event_evidence_level"))
                if direct_local and rank == 1:
                    e["event_evidence_level"] = "E2_SUPPORTED"
                    boosted = True
                    _append_reason_once(e, "event_adjudication_reason",
                                        "callable close relative(s) retain the ancestral/reference state across conserved flanks; comparative evidence upgrades one locally supported candidate to E2")
                elif direct_local and rank == 2 and not et.startswith("potential_splice_") and _event_can_support_loss_after_replication(e):
                    e["event_evidence_level"] = "E3_VALIDATED"
                    e["loss_support_event"] = bool(truthy(e.get("gene_disrupting")) and truthy(e.get("central_cds_event", True)))
                    boosted = True
                    _append_reason_once(e, "event_adjudication_reason",
                                        "independent local genomic support plus callable absence in close relative(s) with conserved flanks establishes a lineage-specific lesion")
                reason = (
                    "close relative(s) are callable at the homologous site, lack the lesion, and retain conserved flanks; "
                    "this supports a lineage-specific difference rather than a reference/gap-placement artifact"
                )
            elif shared and truthy(e.get("cross_species_loss_veto", False)):
                status = "SHARED_WITH_INTACT_LIKE_RELATIVE"
                veto = True
                reason = "the shared close-relative allele already received a symmetric causal veto from the independently intact-like carrier comparison"
            elif shared:
                status = "SHARED_CLOSE_RELATIVE_EVENT"
                reason = "the same lesion is observed in close relative(s) with conserved flanks, but their gene status is not independently intact-like; no causal veto or promotion is applied"

            e["cross_species_reconciliation_schema"] = CROSS_SPECIES_RECONCILIATION_SCHEMA
            e["cross_species_reconciliation_status"] = status
            e["cross_species_relative_tier"] = max_pri
            e["cross_species_shared_relatives"] = ";".join(sorted(set(shared)))
            new_intact_carriers = ";".join(sorted(set(shared_intact_like)))
            e["cross_species_intact_like_carriers"] = new_intact_carriers or str(e.get("cross_species_intact_like_carriers", "") or "")
            e["cross_species_callable_absent_relatives"] = ";".join(sorted(set(callable_absent)))
            e["cross_species_unresolved_relatives"] = ";".join(sorted(set(unresolved)))
            e["cross_species_min_flank_identity"] = min(identities) if identities else float("nan")
            e["cross_species_left_flank_identity_min"] = min(left_identities) if left_identities else float("nan")
            e["cross_species_right_flank_identity_min"] = min(right_identities) if right_identities else float("nan")
            e["cross_species_informative_flank_bases_min"] = min(informative_flank_bases) if informative_flank_bases else 0
            e["cross_species_loss_veto"] = bool(veto or truthy(e.get("cross_species_loss_veto", False)))
            e["cross_species_tier_boost"] = bool(boosted)
            e["cross_species_reconciliation_reason"] = reason
            rows.append({
                "species_key": sp,
                "normalized_event_key": str(e.get("normalized_event_key", "") or "") or event_signature(pd.Series(e)),
                "event_type": et,
                "event_evidence_level": e.get("event_evidence_level"),
                "loss_support_event": e.get("loss_support_event"),
                "reconciliation_status": status,
                "relative_tier": max_pri,
                "shared_relatives": e.get("cross_species_shared_relatives", ""),
                "intact_like_carriers": e.get("cross_species_intact_like_carriers", ""),
                "callable_absent_relatives": e.get("cross_species_callable_absent_relatives", ""),
                "unresolved_relatives": e.get("cross_species_unresolved_relatives", ""),
                "min_flank_identity": e.get("cross_species_min_flank_identity"),
                "left_flank_identity_min": e.get("cross_species_left_flank_identity_min"),
                "right_flank_identity_min": e.get("cross_species_right_flank_identity_min"),
                "informative_flank_bases_min": e.get("cross_species_informative_flank_bases_min"),
                "loss_veto": e.get("cross_species_loss_veto"),
                "tier_boost": e.get("cross_species_tier_boost"),
                "reason": reason,
            })
    return pd.DataFrame(rows)


def _event_evidence_rank(level: Any) -> int:
    return EVENT_EVIDENCE_ORDER.get(str(level or ""), -1)


def _assembly_family_id(accession: Any) -> str:
    """Return the accession-family identifier independent of GCA/GCF prefix and version.

    GCA_030028045.1 and GCF_030028045.1 are two database representations of the same
    assembly family and must never be counted as independent biological replication.
    """
    a = str(accession or "").strip().upper()
    m = re.match(r"GC[AF]_(\d+)(?:\.(\d+))?$", a)
    if m:
        return m.group(1)
    return a.split(".", 1)[0]


def _same_assembly_family(a: Any, b: Any) -> bool:
    aa, bb = str(a or "").strip(), str(b or "").strip()
    return bool(aa and bb and _assembly_family_id(aa) == _assembly_family_id(bb))


def _assembly_independence(primary: Dict[str, Any], alternate: Dict[str, Any]) -> Tuple[bool, str]:
    """Conservative independence test for same-species validation assemblies.

    RefSeq/GenBank paired records, revision-chain accessions sharing the same numerical
    family, and assemblies from the same BioSample are not treated as independent evidence.
    """
    pacc = str(primary.get("Assembly Accession", "") or "")
    aacc = str(alternate.get("Assembly Accession", "") or "")
    if not pacc or not aacc:
        return False, "missing accession metadata"
    if pacc == aacc:
        return False, "same assembly accession"
    if _same_assembly_family(pacc, aacc):
        return False, "same GCA/GCF assembly family (database mirror or revision chain)"
    ppair = str(primary.get("Assembly Paired Assembly Accession", "") or "")
    apair = str(alternate.get("Assembly Paired Assembly Accession", "") or "")
    if (ppair and (_same_assembly_family(ppair, aacc) or ppair == aacc)) or \
       (apair and (_same_assembly_family(apair, pacc) or apair == pacc)):
        return False, "NCBI paired GenBank/RefSeq assembly"
    pbs = str(primary.get("Assembly BioSample Accession", "") or "")
    abs_ = str(alternate.get("Assembly BioSample Accession", "") or "")
    if pbs and abs_ and pbs == abs_:
        return False, f"same BioSample ({pbs})"
    pname = str(primary.get("Assembly Name", "") or "").strip()
    aname = str(alternate.get("Assembly Name", "") or "").strip()
    if pname and aname and pname == aname:
        return False, f"same assembly name ({pname})"
    return True, "distinct assembly family" + (f" and BioSample ({pbs} vs {abs_})" if pbs and abs_ else "")


def _baseline_event_level_without_replication(e: Dict[str, Any]) -> str:
    """Reconstruct a conservative pre-replication evidence tier.

    This is used to repair v3.8 result JSONs where a paired GCA/GCF record was mistakenly
    promoted to E4. It deliberately favors specificity over sensitivity.
    """
    et = str(e.get("event_type", "") or "")
    if et == "frameshift_induced_stop":
        return "E0_NOISE"
    if "inframe" in et or not truthy(e.get("gene_disrupting", False)):
        if truthy(e.get("local_indel_validated")) and truthy(e.get("local_realign_validated")):
            return "E3_VALIDATED"
        if truthy(e.get("local_indel_validated")) or truthy(e.get("local_realign_validated")):
            return "E2_SUPPORTED"
        return "E1_CANDIDATE"
    if et.startswith("potential_splice_"):
        # A motif call remains supporting evidence until transcript/read or splice-aware
        # gene-model evidence demonstrates loss of the functional splice junction.
        return "E2_SUPPORTED" if truthy(e.get("direct_local_validated")) or truthy(e.get("local_realign_validated")) else "E1_CANDIDATE"
    if et in {"premature_stop", "start_lost", "stop_lost"}:
        return "E3_VALIDATED" if truthy(e.get("direct_local_validated")) else "E1_CANDIDATE"
    if et == "probable_exon_deletion":
        # The base caller already requires flanking exons plus an assembled interval.
        return "E3_VALIDATED" if truthy(e.get("gene_disrupting", False)) else "E2_SUPPORTED"
    if "frameshift" in et:
        signals = sum([
            truthy(e.get("local_indel_validated")),
            truthy(e.get("local_realign_validated")),
            truthy(e.get("miniprot_frameshift_support")),
        ])
        if signals >= 3:
            return "E3_VALIDATED"
        if signals >= 2:
            return "E2_SUPPORTED"
        return "E1_CANDIDATE"
    return "E2_SUPPORTED" if truthy(e.get("gene_disrupting", False)) else "E1_CANDIDATE"


def _event_can_support_loss_after_replication(e: Dict[str, Any]) -> bool:
    et = str(e.get("event_type", "") or "")
    if not truthy(e.get("gene_disrupting", False)):
        return False
    if "inframe" in et or et == "frameshift_induced_stop":
        return False
    if et.startswith("potential_splice_"):
        # Replicating a noncanonical motif in another assembly verifies the allele, not that
        # the transcript cannot rescue it with an alternative splice junction.
        return False
    if not truthy(e.get("central_cds_event", True)) and et not in {"probable_exon_deletion"}:
        return False
    return True


def sanitize_replication_evidence(results: List[Dict[str, Any]]) -> int:
    """Repair stale/invalid E4 calls and mark genuinely distinct assembly-family replications.

    Returns the number of events changed. This makes --report-only safe on v3.8 outputs.
    """
    changed = 0
    for r in results or []:
        primary_acc = str(r.get("assembly_accession", "") or "")
        for e in r.get("events", []) or []:
            level = str(e.get("event_evidence_level", "") or "")
            rep = str(e.get("replicated_in_assembly", "") or "")
            if level != "E4_REPLICATED":
                # Never allow a splice motif alone to become standalone loss evidence.
                if str(e.get("event_type", "")).startswith("potential_splice_") and truthy(e.get("loss_support_event")):
                    e["loss_support_event"] = False
                    changed += 1
                continue
            invalid = (not rep) or _same_assembly_family(primary_acc, rep)
            if invalid:
                # Recompute whole-exon deletion baselines under the current rules instead of
                # trusting stale v3.8 pre-replication tiers.
                base = (_baseline_event_level_without_replication(e) if str(e.get("event_type", "")) == "probable_exon_deletion"
                        else (str(e.get("pre_replication_evidence_level", "") or "") or _baseline_event_level_without_replication(e)))
                e["event_evidence_level"] = base
                e["independent_assembly_replication"] = False
                e["replication_independence_verified"] = False
                e["replication_independence_reason"] = (
                    "v3.9 downgrade: paired/mirrored GCA/GCF or same assembly family is not independent replication"
                )
                e["loss_support_event"] = bool(
                    _event_evidence_rank(base) >= 3 and _event_can_support_loss_after_replication(e)
                )
                e["event_adjudication_reason"] = (
                    str(e.get("event_adjudication_reason", "")) +
                    "; v3.9 removed pseudo-replication from paired/same-family assembly"
                ).strip("; ")
                changed += 1
            else:
                e["replication_independence_verified"] = True
                e.setdefault("replication_independence_reason", "distinct assembly accession family")
                if not _event_can_support_loss_after_replication(e):
                    if truthy(e.get("loss_support_event")):
                        changed += 1
                    e["loss_support_event"] = False
    return changed


def _find_miniprot_exe(explicit: Optional[str] = None) -> Optional[str]:
    """Locate miniprot without making it a hard dependency.

    v3.8 uses miniprot as an independent protein-to-genome realigner. If unavailable, the
    pipeline continues conservatively, but alignment-gap candidates cannot reach E3 solely from
    BLAST geometry.
    """
    if explicit:
        p = shutil.which(str(explicit)) or (str(Path(explicit).expanduser()) if Path(explicit).expanduser().exists() else None)
        return p
    return shutil.which("miniprot")


def _find_cesar2_exe(explicit: Optional[str] = None) -> Optional[str]:
    """Locate the CESAR2 binary without making it a hard dependency."""
    if explicit:
        q = Path(str(explicit)).expanduser()
        return shutil.which(str(explicit)) or (str(q) if q.exists() else None)
    return shutil.which("cesar") or shutil.which("CESAR2") or shutil.which("cesar2")


def _parse_gff_attributes(s: str) -> Dict[str, str]:
    out = {}
    for tok in str(s or "").strip().strip(";").split(";"):
        if not tok:
            continue
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k.strip()] = urllib.parse.unquote(v.strip())
        elif " " in tok:
            k, v = tok.split(" ", 1)
            out[k.strip()] = v.strip().strip('"')
    return out


def _parse_paf_tags(fields: Sequence[str]) -> Dict[str, Any]:
    out = {}
    for x in fields:
        p = x.split(":", 2)
        if len(p) != 3:
            continue
        k, typ, v = p
        if typ == "i":
            out[k] = _as_int(v)
        elif typ == "f":
            out[k] = _as_float(v)
        else:
            out[k] = v
    return out


def _miniprot_frameshift_query_codons(cg: str, qstart: int = 0) -> List[int]:
    """Approximate reference-protein codons at miniprot F/G frameshift operations.

    The miniprot protein CIGAR consumes amino acids with M/I and one amino acid with G/U/V;
    F consumes target nucleotides only. Query positions are therefore a stable way to compare
    miniprot frameshifts with reference-CDS event coordinates without depending on target strand.
    """
    q = int(qstart or 0)
    hits = []
    for n_s, op in re.findall(r"(\d+)([MIDFGNUV])", str(cg or "")):
        n = int(n_s)
        if op == "M":
            q += n
        elif op == "I":
            q += n
        elif op == "D":
            pass
        elif op == "F":
            hits.append(q + 1)
        elif op == "G":
            hits.append(q + 1)
            q += 1
        elif op == "N":
            pass
        elif op in {"U", "V"}:
            q += 1
    return hits


def run_miniprot_candidate_models(genome_fasta: Path, fasta_index, candidates: Sequence[Dict[str, Any]],
                                  ref_protein_fasta: Path, outdir: Path, miniprot_exe: Optional[str],
                                  threads: int = 2, flank: int = 100_000,
                                  max_candidates: int = 5, max_intron: int = 500_000) -> Dict[str, Any]:
    """Protein-to-genome validation on BLAST-discovered candidate loci.

    Instead of indexing an entire mammalian genome for every gene, v3.8 extracts the top locus
    candidates plus broad flanks and lets miniprot compete those regions. This is a practical
    gene-vs-genome analogue of orthologous-locus competition: the chosen BLAST locus should also
    be the best splice/frameshift-aware protein model, and a near-tied alternative locus is an
    explicit paralog/orthology warning.
    """
    status = {
        "schema": EVENT_ADJUDICATION_SCHEMA,
        "status": "NOT_RUN",
        "reason": "",
        "models": [],
        "selected_locus_supported": False,
        "orthology_ambiguous": False,
        "orthology_conflict": False,
        "best_candidate_rank": None,
        "best_model_score": None,
        "second_best_score_ratio": None,
        "frameshift_query_codons": [],
        "stop_codon_count": None,
        "protein_identity": None,
        "protein_coverage": None,
    }
    if not miniprot_exe:
        status["reason"] = "miniprot executable unavailable"
        return status
    if not ref_protein_fasta.exists() or not candidates:
        status["reason"] = "reference protein or candidate loci unavailable"
        return status

    outdir.mkdir(parents=True, exist_ok=True)
    region_fa = outdir / "candidate_loci.fa"
    region_meta = {}
    with open(region_fa, "w") as f:
        for i, c in enumerate(list(candidates)[:max_candidates], 1):
            contig = str(c.get("contig", ""))
            if not contig:
                continue
            start = max(1, int(c.get("start", 1)) - int(flank))
            end = int(c.get("end", start)) + int(flank)
            seq = get_seq(fasta_index, contig, start, end, "+")
            if not seq:
                continue
            rid = f"cand{i:03d}"
            region_meta[rid] = {
                "candidate_rank": i, "contig": contig, "region_start": start, "region_end": end,
                "candidate_start": int(c.get("start", 0) or 0), "candidate_end": int(c.get("end", 0) or 0),
                "candidate_strand": str(c.get("strand", "")), "blast_score": _as_float(c.get("score"), 0.0),
            }
            f.write(f">{rid}\n{seq}\n")
    if not region_meta:
        status["reason"] = "candidate regions could not be extracted"
        return status

    gff = outdir / "miniprot_candidates.gff3"
    cmd = [str(miniprot_exe), "-t", str(max(1, int(threads))), "-G", str(max(10_000, int(max_intron))),
           "--gff", "--aln", "-j2", "--outn", "20", "--outs", "0.85",
           str(region_fa), str(ref_protein_fasta)]
    cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    gff.write_text(cp.stdout or "")
    (outdir / "miniprot.stderr.txt").write_text(cp.stderr or "")
    if cp.returncode != 0:
        status.update({"status":"ERROR", "reason":f"miniprot exit {cp.returncode}: {(cp.stderr or '')[-500:]}"})
        return status

    protein_len = 0
    try:
        protein_len = len(next(SeqIO.parse(str(ref_protein_fasta), "fasta")).seq)
    except Exception:
        pass
    models_by_target: Dict[str, Dict[str, Any]] = {}
    for line in (cp.stdout or "").splitlines():
        if not line:
            continue
        if line.startswith("##PAF\t"):
            fs = line.split("\t")[1:]
            if len(fs) < 12:
                continue
            qname, qlen, qs, qe, strand, target = fs[:6]
            tags = _parse_paf_tags(fs[12:])
            qlen_i = _as_int(qlen, protein_len) or protein_len
            qs_i = _as_int(qs, 0) or 0; qe_i = _as_int(qe, 0) or 0
            cov = (qe_i - qs_i) / qlen_i if qlen_i else 0.0
            score = _as_float(tags.get("AS"), 0.0)
            rec = models_by_target.setdefault(target, {**region_meta.get(target, {}), "target":target})
            # Keep the best PAF on each candidate region.
            if score >= _as_float(rec.get("alignment_score"), -1e30):
                rec.update({
                    "alignment_score": score, "protein_coverage": cov, "qstart":qs_i, "qend":qe_i,
                    "strand": strand, "frameshift_count": _as_int(tags.get("fs"), 0) or 0,
                    "stop_codon_count": _as_int(tags.get("st"), 0) or 0, "cigar": str(tags.get("cg", "") or ""),
                    "frameshift_query_codons": _miniprot_frameshift_query_codons(tags.get("cg", ""), qs_i),
                    "mapq": _as_int(fs[11], 0) or 0,
                })
        elif line.startswith("#"):
            continue
        else:
            fs = line.split("\t")
            if len(fs) != 9:
                continue
            seqid, source, feature, st, en, score_s, strand, phase, attrs_s = fs
            attrs = _parse_gff_attributes(attrs_s)
            if feature == "mRNA":
                rec = models_by_target.setdefault(seqid, {**region_meta.get(seqid, {}), "target":seqid})
                ident = _as_float(attrs.get("Identity"), float("nan"))
                target_s = str(attrs.get("Target", ""))
                m = re.search(r"\s(\d+)\s+(\d+)", target_s)
                cov = float("nan")
                if m and protein_len:
                    cov = (int(m.group(2)) - int(m.group(1)) + 1) / protein_len
                rec.update({
                    "gff_start": _as_int(st), "gff_end": _as_int(en), "gff_strand":strand,
                    "identity":ident, "positive":_as_float(attrs.get("Positive"), float("nan")),
                    "gff_frameshift_count":_as_int(attrs.get("Frameshift"), 0) or 0,
                    "gff_stop_codon_count":_as_int(attrs.get("StopCodon"), 0) or 0,
                    "gff_protein_coverage":cov,
                })
            elif feature == "CDS":
                rec = models_by_target.setdefault(seqid, {**region_meta.get(seqid, {}), "target":seqid})
                rec.setdefault("cds_segments", []).append({
                    "start": _as_int(st), "end": _as_int(en), "strand": strand,
                    "phase": _as_int(phase, 0) or 0,
                })
                if attrs.get("Donor") or attrs.get("Acceptor"):
                    rec["noncanonical_splice_count"] = int(rec.get("noncanonical_splice_count", 0)) + 1

    # Reconstruct a predicted coding sequence/protein for each competing miniprot locus.
    # This enables the v3.20 local gene-family audit to compare the selected locus and
    # alternative copies directly against several independently selected ortholog anchors.
    region_seqs = {}
    try:
        region_seqs = {str(x.id): str(x.seq).upper() for x in SeqIO.parse(str(region_fa), "fasta")}
    except Exception:
        region_seqs = {}

    models = []
    for target, rec in models_by_target.items():
        segs = [x for x in (rec.get("cds_segments", []) or []) if x.get("start") is not None and x.get("end") is not None]
        rseq = region_seqs.get(str(target), "")
        if segs and rseq:
            strand0 = str(rec.get("gff_strand", rec.get("strand", segs[0].get("strand", "+"))) or "+")
            segs = sorted(segs, key=lambda x: int(x["start"]), reverse=(strand0 == "-"))
            pieces = []
            for sg in segs:
                s0 = max(0, int(sg["start"]) - 1); e0 = min(len(rseq), int(sg["end"]))
                piece = rseq[s0:e0]
                if strand0 == "-":
                    piece = str(Seq(piece).reverse_complement())
                ph = max(0, min(2, int(sg.get("phase", 0) or 0)))
                if ph and len(piece) > ph:
                    piece = piece[ph:]
                pieces.append(piece)
            cds = "".join(pieces).upper()
            if cds:
                trim = cds[:len(cds) - (len(cds) % 3)]
                try:
                    prot = str(Seq(trim).translate()).rstrip("*") if trim else ""
                except Exception:
                    prot = ""
                rec["predicted_cds_length"] = len(cds)
                rec["predicted_protein"] = prot
                rec["predicted_protein_length"] = len(prot)
                rec["predicted_internal_stop_count"] = prot[:-1].count("*") if prot else 0

        ident = _as_float(rec.get("identity"), float("nan"))
        cov = _as_float(rec.get("protein_coverage"), _as_float(rec.get("gff_protein_coverage"), 0.0))
        raw_score = _as_float(rec.get("alignment_score"), 0.0)
        # A normalized model score is robust when AS is unavailable on unusual miniprot builds.
        norm = (ident if math.isfinite(ident) else 0.0) * max(0.0, cov)
        rec["model_score"] = raw_score if raw_score > 0 else norm * 1000.0
        rec["protein_coverage"] = cov
        models.append(rec)
    models.sort(key=lambda x: (_as_float(x.get("model_score"), 0.0), _as_float(x.get("protein_coverage"), 0.0)), reverse=True)
    status["models"] = models
    if not models:
        status.update({"status":"NO_MODEL", "reason":"miniprot returned no candidate model"})
        return status
    best = models[0]
    second = models[1] if len(models) > 1 else None
    bscore = max(1e-9, _as_float(best.get("model_score"), 0.0))
    ratio = (_as_float(second.get("model_score"), 0.0) / bscore) if second else 0.0
    best_rank = _as_int(best.get("candidate_rank"))
    selected_score = next((_as_float(x.get("model_score"), 0.0) for x in models if _as_int(x.get("candidate_rank")) == 1), 0.0)
    conflict = bool(best_rank != 1 and _as_float(best.get("model_score"), 0.0) > max(1e-9, selected_score) * 1.03)
    ambiguous = bool(second is not None and ratio >= 0.97 and _as_int(second.get("candidate_rank")) != best_rank)
    # If a competing genomic locus supports a near-full-length, clean protein model, the gene
    # cannot safely be declared lost at only one projection. This is the v3.8 all-loci safeguard.
    alternative_intact = False
    alternative_intact_models = []
    for x in models[1:]:
        xcov = _as_float(x.get("protein_coverage"), 0.0)
        xid = _as_float(x.get("identity"), float("nan"))
        xfs = _as_int(x.get("frameshift_count"), _as_int(x.get("gff_frameshift_count"), 0)) or 0
        xst = _as_int(x.get("stop_codon_count"), _as_int(x.get("gff_stop_codon_count"), 0)) or 0
        xratio = _as_float(x.get("model_score"),0.0) / bscore
        if xcov >= 0.80 and (not math.isfinite(xid) or xid >= 0.65) and xfs == 0 and xst == 0 and xratio >= 0.70:
            alternative_intact = True
            alternative_intact_models.append({"candidate_rank":_as_int(x.get("candidate_rank")), "score_ratio":xratio,
                                              "protein_coverage":xcov, "identity":xid})
    ambiguous = bool(ambiguous or alternative_intact)
    status.update({
        "status":"OK", "reason":"miniprot candidate-locus competition completed",
        "best_candidate_rank":best_rank, "best_model_score":_as_float(best.get("model_score"), 0.0),
        "second_best_score_ratio":ratio, "selected_locus_supported":bool(best_rank == 1 and not ambiguous),
        "orthology_ambiguous":ambiguous, "orthology_conflict":conflict,
        "alternative_intact_locus_model":alternative_intact,
        "alternative_intact_locus_models":alternative_intact_models,
        "frameshift_query_codons":best.get("frameshift_query_codons", []) or [],
        "frameshift_count":_as_int(best.get("frameshift_count"), _as_int(best.get("gff_frameshift_count"), 0)) or 0,
        "stop_codon_count":_as_int(best.get("stop_codon_count"), _as_int(best.get("gff_stop_codon_count"), 0)) or 0,
        "protein_identity":_as_float(best.get("identity"), float("nan")),
        "protein_coverage":_as_float(best.get("protein_coverage"), float("nan")),
        "best_model":best,
    })
    return status


def assess_gene_chain_synteny(ref_exons: List[RefExon], exon_results: Dict[int, Dict[str, Any]],
                              locus: Dict[str, Any], miniprot: Dict[str, Any],
                              max_intron: int = 500_000) -> Dict[str, Any]:
    """Assess within-gene synteny/exon-chain coherence at the selected orthologous locus.

    This is not whole-genome chain/net synteny. It asks whether independently recovered coding
    exons form one monotonic, same-strand gene chain with plausible introns and whether the
    splice-aware miniprot model supports that same candidate locus. A clean exon chain is a
    prerequisite for interpreting lesions; a broken/competing chain caps them below clear loss.
    """
    strand=str(locus.get("strand", "+"))
    recovered=[]
    for rex in sorted(ref_exons, key=lambda x:x.index):
        ex=exon_results.get(rex.index,{}) or {}
        cov=_as_float(ex.get("coverage"),0.0)
        gmin=_as_int(ex.get("genomic_min")); gmax=_as_int(ex.get("genomic_max"))
        if cov >= 0.50 and gmin is not None and gmax is not None:
            center=(gmin+gmax)/2.0
            recovered.append({"exon_index":rex.index,"coverage":cov,"genomic_min":gmin,"genomic_max":gmax,"center":center})
    centers=[x["center"] for x in recovered]
    monotonic=True
    if len(centers)>=2:
        monotonic = all(centers[i] < centers[i+1] for i in range(len(centers)-1)) if strand=="+" else all(centers[i] > centers[i+1] for i in range(len(centers)-1))
    introns=[]
    if len(recovered)>=2:
        for a,b in zip(recovered,recovered[1:]):
            if strand=="+": gap=max(0,int(b["genomic_min"])-int(a["genomic_max"])-1)
            else: gap=max(0,int(a["genomic_min"])-int(b["genomic_max"])-1)
            introns.append(gap)
    plausible_introns=all(x <= int(max_intron) for x in introns) if introns else True
    frac=len(recovered)/max(1,len(ref_exons))
    mp_same=truthy(miniprot.get("selected_locus_supported",False))
    alt=truthy(miniprot.get("alternative_intact_locus_model",False))
    clean=bool(frac>=0.50 and monotonic and plausible_introns and not truthy(miniprot.get("orthology_conflict",False)) and not alt)
    score=(0.40*min(1.0,frac) + 0.25*float(monotonic) + 0.15*float(plausible_introns) +
           0.20*float(mp_same))
    return {
        "gene_chain_synteny_tested":True,
        "gene_chain_recovered_exon_fraction":frac,
        "gene_chain_monotonic":bool(monotonic),
        "gene_chain_plausible_introns":bool(plausible_introns),
        "gene_chain_max_intron":max(introns) if introns else 0,
        "gene_chain_miniprot_same_locus":bool(mp_same),
        "gene_chain_alternative_intact_locus":bool(alt),
        "gene_chain_synteny_score":score,
        "gene_chain_synteny_supported":clean,
        "gene_chain_exons":recovered,
        "gene_chain_reason":("coherent exon chain at the selected locus" if clean else
                             "exon-chain/locus evidence is incomplete, non-monotonic, implausibly spaced, or has a competing intact locus"),
    }


def _alignment_indels(aln, ref_seq: str = "", target_seq: str = "") -> List[Dict[str, Any]]:
    coords = aln.coordinates
    out = []
    for i in range(coords.shape[1] - 1):
        r0, r1 = int(coords[0, i]), int(coords[0, i+1])
        t0, t1 = int(coords[1, i]), int(coords[1, i+1])
        dr, dt = r1-r0, t1-t0
        if dr > 0 and dt == 0:
            out.append({"type":"deletion", "ref_pos0":r0, "target_pos0":t0, "length":dr,
                        "reference_allele":ref_seq[r0:r1] if ref_seq else "", "derived_allele":""})
        elif dr == 0 and dt > 0:
            out.append({"type":"insertion", "ref_pos0":r0, "target_pos0":t0, "length":dt,
                        "reference_allele":"", "derived_allele":target_seq[t0:t1] if target_seq else ""})
    return out


def _alignment_identity_from_coords(aln, ref_seq: str, target_seq: str) -> float:
    coords = aln.coordinates
    matches = 0; aligned = 0
    for i in range(coords.shape[1] - 1):
        r0, r1 = int(coords[0, i]), int(coords[0, i+1])
        t0, t1 = int(coords[1, i]), int(coords[1, i+1])
        if r1-r0 > 0 and t1-t0 > 0:
            n = min(r1-r0, t1-t0)
            a = ref_seq[r0:r0+n]; b = target_seq[t0:t0+n]
            for x, y in zip(a, b):
                if x in DNA and y in DNA:
                    aligned += 1; matches += int(x == y)
    return matches/aligned if aligned else float("nan")


def validate_event_by_local_realign(exon: RefExon, ex: Dict[str, Any], event: Dict[str, Any],
                                    fasta_index, contig: str, strand: str,
                                    flank_nt: int = 80, min_identity: float = 0.80) -> Dict[str, Any]:
    """Independently realign a genomic window around an indel and test gap-placement stability.

    Three affine-gap parameterizations are used. A biological indel is considered stable only if
    at least two parameterizations recover the same type/length near the same homologous reference
    position, with high local identity and low target-N burden. This directly targets the failure
    mode where BLAST can slide a gap through repeats/homopolymers.
    """
    et = str(event.get("event_type", ""))
    if "insertion" not in et and "deletion" not in et:
        return {"local_realign_tested":False, "local_realign_validated":False, "local_realign_reason":"not an indel"}
    ep = _as_int(event.get("exon_pos")); ln = abs(_as_int(event.get("length"), 0) or 0)
    if not ep or not ln:
        return {"local_realign_tested":False, "local_realign_validated":False, "local_realign_reason":"indel anchor/length unavailable"}
    calls = ex.get("best_calls", {}) or {}
    left_candidates = [p for p in range(max(1, ep-flank_nt), ep) if (calls.get(p) or {}).get("scoord") is not None]
    right_start = ep + (ln if "deletion" in et else 0)
    right_candidates = [p for p in range(max(ep+1, right_start), min(exon.length, right_start+flank_nt)+1)
                        if (calls.get(p) or {}).get("scoord") is not None]
    if len(left_candidates) < 8 or len(right_candidates) < 8:
        return {"local_realign_tested":False, "local_realign_validated":False, "local_realign_reason":"insufficient mapped anchors for independent local realignment"}
    ql = left_candidates[max(0, len(left_candidates)-min(20, len(left_candidates)))]
    qr = right_candidates[min(len(right_candidates)-1, min(19, len(right_candidates)-1))]
    lc = _as_int((calls.get(ql) or {}).get("scoord")); rc = _as_int((calls.get(qr) or {}).get("scoord"))
    if lc is None or rc is None:
        return {"local_realign_tested":False, "local_realign_validated":False, "local_realign_reason":"genomic anchor coordinates unavailable"}
    ref_seq = exon.seq[ql-1:qr]
    target_seq = get_seq(fasta_index, contig, min(lc,rc), max(lc,rc), strand)
    if not ref_seq or not target_seq:
        return {"local_realign_tested":False, "local_realign_validated":False, "local_realign_reason":"local sequence extraction failed"}
    nfrac = target_seq.count("N")/len(target_seq) if target_seq else 1.0
    expected_type = "insertion" if "insertion" in et else "deletion"
    expected_rel = ep - ql + (0 if expected_type == "insertion" else -1)
    settings = [(2,-3,-5,-1),(2,-4,-6,-1),(1,-2,-4,-1)]
    hits=[]; identities=[]; all_indels=[]
    for match, mismatch, open_gap, extend_gap in settings:
        al = PairwiseAligner(); al.mode="global"
        al.match_score=match; al.mismatch_score=mismatch
        al.open_gap_score=open_gap; al.extend_gap_score=extend_gap
        try:
            aln = al.align(ref_seq, target_seq)[0]
        except Exception:
            continue
        inds = _alignment_indels(aln, ref_seq, target_seq); all_indels.append(inds)
        identities.append(_alignment_identity_from_coords(aln, ref_seq, target_seq))
        near=[x for x in inds if x["type"]==expected_type and x["length"]==ln and abs(int(x["ref_pos0"])-int(expected_rel)) <= 4]
        if near:
            hits.append(int(near[0]["ref_pos0"]))
    ident = min([x for x in identities if math.isfinite(x)], default=float("nan"))
    stable = len(hits) >= 2 and (max(hits)-min(hits) <= 4)
    ok = bool(stable and math.isfinite(ident) and ident >= float(min_identity) and nfrac <= 0.05)
    norm_local = min(hits) if hits else None
    norm_exon_pos = (ql + norm_local) if norm_local is not None else ep
    exact=[]
    if norm_local is not None:
        for inds in all_indels:
            for x in inds:
                if x.get("type")==expected_type and x.get("length")==ln and abs(int(x.get("ref_pos0",-999))-int(norm_local)) <= 4:
                    exact.append(x)
    exact_ref=next((str(x.get("reference_allele","")) for x in exact if x.get("reference_allele") is not None),"")
    exact_alt=next((str(x.get("derived_allele","")) for x in exact if x.get("derived_allele") is not None),"")
    return {
        "local_realign_tested":True, "local_realign_validated":ok,
        "local_realign_supporting_parameterizations":len(hits), "local_realign_position_spread":(max(hits)-min(hits)) if hits else None,
        "local_realign_identity_min":ident, "local_realign_target_n_fraction":nfrac,
        "local_realign_ref_anchor_start":ql, "local_realign_ref_anchor_end":qr,
        "local_realign_normalized_exon_pos":int(norm_exon_pos),
        "local_realign_reference_allele":exact_ref, "local_realign_derived_allele":exact_alt,
        "local_realign_ref_context":ref_seq[:240], "local_realign_target_context":target_seq[:240],
        "local_realign_reason":("stable independent local genomic realignment supports the indel" if ok else
                                "indel gap placement is unstable/low-identity/N-rich across independent local realignments"),
    }


def _event_cds_fraction(event: Dict[str, Any], ref_len: int) -> float:
    cp = _as_int(event.get("cds_pos"))
    return (cp/ref_len) if cp and ref_len else float("nan")


def adjudicate_assembly_events(ref_exons: List[RefExon], ref_cds: str,
                               exon_results: Dict[int, Dict[str, Any]], events: List[Dict[str, Any]],
                               fasta_index, contig: str, strand: str, miniprot: Dict[str, Any],
                               local_flank: int = 80, local_min_identity: float = 0.80,
                               terminal_fraction: float = 0.10) -> List[Dict[str, Any]]:
    """Assign evidence tiers to individual events before any phylogenetic promotion.

    E0 = likely alignment noise, E1 = candidate, E2 = supported by >=2 independent signals,
    E3 = exact locally validated genomic lesion, E4 = replicated later across an independent
    assembly/read source. In-frame indels may reach E3 as real phylogenetic variants but never
    become gene-loss evidence on their own.
    """
    mp_ok = str(miniprot.get("status")) == "OK" and truthy(miniprot.get("selected_locus_supported"))
    mp_fs = [_as_int(x) for x in (miniprot.get("frameshift_query_codons") or [])]
    mp_fs = [x for x in mp_fs if x]
    for e in events:
        e["event_adjudication_schema"] = EVENT_ADJUDICATION_SCHEMA
        et = str(e.get("event_type", ""))
        frac0 = _event_cds_fraction(e, len(ref_cds))
        e["cds_fraction"] = frac0
        e["central_cds_event"] = bool(math.isfinite(frac0) and terminal_fraction <= frac0 <= (1-terminal_fraction))
        e["miniprot_selected_locus_supported"] = bool(mp_ok)
        e["miniprot_orthology_ambiguous"] = truthy(miniprot.get("orthology_ambiguous"))
        e["miniprot_orthology_conflict"] = truthy(miniprot.get("orthology_conflict"))
        cod = _as_int(e.get("reference_codon")) or _as_int(e.get("target_codon"))
        mp_near = bool(cod and any(abs(int(x)-int(cod)) <= 4 for x in mp_fs))
        e["miniprot_frameshift_support"] = mp_near
        if "insertion" in et or "deletion" in et:
            rex = next((x for x in ref_exons if x.index == _as_int(e.get("exon_index"))), None)
            ex = exon_results.get(rex.index, {}) if rex else {}
            lr = validate_event_by_local_realign(rex, ex, e, fasta_index, contig, strand,
                                                 flank_nt=local_flank, min_identity=local_min_identity) if rex else {}
            e.update(lr)
            if lr.get("local_realign_normalized_exon_pos"):
                e["normalized_exon_pos"] = int(lr["local_realign_normalized_exon_pos"])
            else:
                e["normalized_exon_pos"] = _as_int(e.get("exon_pos"))
        else:
            e["local_realign_tested"] = False
            e["local_realign_validated"] = False
            e["normalized_exon_pos"] = _as_int(e.get("exon_pos"))

        level = "E1_CANDIDATE"; reason=[]
        loss_support = False
        if et == "frameshift_induced_stop":
            level = "E0_NOISE"; reason.append("derived downstream consequence; not independent lesion evidence")
        elif et.startswith("potential_splice_"):
            level = "E2_SUPPORTED" if mp_ok else "E1_CANDIDATE"
            reason.append("splice motif call requires independent transcript/read confirmation")
        elif et in {"premature_stop","start_lost","stop_lost"}:
            if truthy(e.get("direct_local_validated")):
                level = "E3_VALIDATED"; loss_support = True; reason.append("exact contiguous genomic codon validation")
            else:
                level = "E1_CANDIDATE"; reason.append("projected disruptive codon lacks exact genomic validation")
        elif et == "probable_exon_deletion":
            # Existing call already requires flanking exons and an assembled low-N interval. A
            # clean near-full-length miniprot model at the same locus is contradictory evidence,
            # not support for deletion.
            mp_cov=_as_float(miniprot.get("protein_coverage"),float("nan")); mp_fc=_as_int(miniprot.get("frameshift_count"),0) or 0; mp_sc=_as_int(miniprot.get("stop_codon_count"),0) or 0
            if mp_ok and math.isfinite(mp_cov) and mp_cov >= 0.95 and mp_fc == 0 and mp_sc == 0:
                level = "E2_SUPPORTED"; loss_support=False; reason.append("flanking/assembled-interval evidence exists, but a clean near-full-length miniprot model contradicts a standalone exon-loss call")
            elif mp_ok and str(e.get("confidence")) == "HIGH":
                level = "E3_VALIDATED"; loss_support=True; reason.append("assembled interval + flanking exons + gene-aware model lacks a clean full-length rescue")
            else:
                level = "E2_SUPPORTED"; reason.append("assembled interval/flanking evidence, but gene-aware confirmation incomplete")
        elif "frameshift" in et and et.startswith(("candidate_","candidate_large_")):
            checks = [truthy(e.get("local_indel_validated")), truthy(e.get("local_realign_validated")), mp_near]
            ncheck = sum(checks)
            if ncheck >= 3:
                level="E3_VALIDATED"; loss_support=True; reason.append("BLAST-independent geometry + stable local DNA realignment + miniprot frameshift agree")
            elif ncheck >= 2:
                level="E2_SUPPORTED"; reason.append("two independent frameshift signals agree")
            elif ncheck == 1:
                level="E1_CANDIDATE"; reason.append("only one independent frameshift signal")
            else:
                level="E0_NOISE"; reason.append("raw alignment gap not reproduced independently")
        elif "inframe_" in et or et.startswith("candidate_inframe_") or et.startswith("candidate_large_inframe_"):
            checks = [truthy(e.get("local_indel_validated")), truthy(e.get("local_realign_validated"))]
            level = "E3_VALIDATED" if all(checks) else "E2_SUPPORTED" if any(checks) else "E1_CANDIDATE"
            loss_support=False; reason.append("real in-frame variant may be phylogenetically informative but is not a disabling lesion by itself")
        elif et == "exon_unresolved":
            level="E1_CANDIDATE"; loss_support=False; reason.append("missing recovery is not a biological deletion")
        else:
            level="E1_CANDIDATE"; loss_support=False

        # Terminal CDS lesions are retained as real variants but a single such event is weaker
        # evidence of complete gene loss unless the lesion is a whole-exon deletion.
        if loss_support and not truthy(e.get("central_cds_event")) and et != "probable_exon_deletion":
            if _event_evidence_rank(level) >= 3:
                level="E2_SUPPORTED"; loss_support=False
                reason.append("event lies in terminal 10% of CDS; capped below standalone loss evidence")
        if truthy(miniprot.get("orthology_ambiguous")) or truthy(miniprot.get("orthology_conflict")):
            if _event_evidence_rank(level) >= 3:
                level="E2_SUPPORTED"; loss_support=False
                reason.append("orthology/locus competition unresolved; event cannot prove gene loss")
        chain=(miniprot.get("gene_chain_synteny", {}) or {})
        if chain and not truthy(chain.get("gene_chain_synteny_supported", False)):
            if _event_evidence_rank(level) >= 3:
                level="E2_SUPPORTED"; loss_support=False
                reason.append("selected locus lacks a coherent independently supported exon chain; lesion capped below clear-loss evidence")
        e["gene_chain_synteny_score"]=_as_float(chain.get("gene_chain_synteny_score"),float("nan")) if chain else float("nan")
        e["gene_chain_synteny_supported"]=truthy(chain.get("gene_chain_synteny_supported",False)) if chain else False
        e["event_evidence_level"] = level
        e["loss_support_event"] = bool(loss_support and _event_evidence_rank(level) >= 3 and truthy(e.get("gene_disrupting")))
        e["event_adjudication_reason"] = "; ".join(reason)
        npos = _as_int(e.get("normalized_exon_pos"), _as_int(e.get("exon_pos"), 0)) or 0
        ln = abs(_as_int(e.get("length"), 0) or 0)
        if "insertion" in et:
            exact_ins=str(e.get("local_realign_derived_allele","") or "")
            sm = (md5_text(exact_ins) if exact_ins else str(e.get("sequence_md5", "") or (md5_text(str(e.get("sequence", ""))) if e.get("sequence") else "noseq")))[:12]
            e["normalized_reference_allele"] = ""
            e["normalized_derived_allele"] = exact_ins or str(e.get("sequence","") or "")
            e["normalized_event_key"] = f"{et}|ex{_as_int(e.get('exon_index'),0)}|pos{npos}|len{ln}|seq{sm}"
        elif "deletion" in et:
            e["normalized_reference_allele"] = str(e.get("local_realign_reference_allele","") or e.get("sequence","") or "")
            e["normalized_derived_allele"] = ""
            e["normalized_event_key"] = f"{et}|ex{_as_int(e.get('exon_index'),0)}|pos{npos}|len{ln}"
        else:
            rallele=str(e.get("direct_reference_codon","") or "")
            dallele=str(e.get("direct_target_codon","") or "")
            if et in {"premature_stop","start_lost","stop_lost"} and rallele and dallele:
                e["normalized_reference_allele"]=rallele; e["normalized_derived_allele"]=dallele
                e["normalized_event_key"] = f"{et}|cds{_as_int(e.get('cds_pos'),0)}|{rallele}>{dallele}"
            else:
                e["normalized_event_key"] = event_signature(pd.Series(e))
    return events


def add_compensating_frameshift_damage(events: List[Dict[str, Any]], ref_cds_len: int) -> List[Dict[str, Any]]:
    """Model the damaged protein interval between compensating validated frameshifts.

    CESAR analyses showed that most compensating frameshift pairs <=12 bp apart are alignment
    ambiguities. v3.8 therefore marks short pairs as ambiguous, while long E3-supported pairs can
    create a synthetic damaging event when they corrupt a substantial central coding interval.
    """
    frames = [e for e in events if "frameshift" in str(e.get("event_type", "")) and
              str(e.get("event_type", "")) != "frameshift_induced_stop" and
              _event_evidence_rank(e.get("event_evidence_level")) >= 3 and _as_int(e.get("frame_delta"),0)]
    frames.sort(key=lambda x: _as_int(x.get("cds_pos"), 10**9) or 10**9)
    new=[]; offset=0; block=[]; start=None
    for e in frames:
        d=int(e.get("frame_delta",0) or 0)
        if offset % 3 == 0:
            block=[]; start=_as_int(e.get("cds_pos")); offset=0
        block.append(e); offset=(offset+d)%3
        if offset % 3 == 0 and start is not None:
            end=_as_int(e.get("cds_pos"), start) or start
            span=max(0,end-start)
            if span <= 12:
                for x in block:
                    x["short_compensating_pair"] = True
                    x["loss_support_event"] = False
                    if _event_evidence_rank(x.get("event_evidence_level")) >= 3:
                        x["event_evidence_level"] = "E2_SUPPORTED"
                    x["event_adjudication_reason"] = str(x.get("event_adjudication_reason", "")) + "; compensating frameshift pair <=12 bp, likely gap-placement ambiguity"
            else:
                span_codons=span/3.0
                substantial = span_codons >= max(30.0, (ref_cds_len/3.0)*0.10)
                central = all(truthy(x.get("central_cds_event")) for x in block)
                ev={
                    "event_type":"compensating_frameshift_damage", "exon":"multi", "exon_index":None,
                    "exon_pos":None, "cds_pos":start, "reference_codon":((start-1)//3+1 if start else None),
                    "codon_pos":None, "confidence":"HIGH" if substantial and central else "MEDIUM",
                    "gene_disrupting":bool(substantial and central), "frame_delta":0,
                    "damage_span_nt":span, "damage_span_codons":span_codons,
                    "component_event_keys":";".join(str(x.get("normalized_event_key", "")) for x in block),
                    "event_evidence_level":"E3_VALIDATED" if substantial and central else "E2_SUPPORTED",
                    "loss_support_event":bool(substantial and central),
                    "validation_status":"COMPENSATING_FRAME_DAMAGE_MODEL",
                    "event_adjudication_schema":EVENT_ADJUDICATION_SCHEMA,
                    "event_adjudication_reason":("two or more independently validated frameshifts restore frame only after a substantial central mistranslated interval" if substantial and central else
                                                   "compensating frameshifts are separated by >12 bp but damaged interval is not large/central enough for standalone loss evidence"),
                    "normalized_event_key":f"compensating_frameshift_damage|cds{start}-{end}",
                    "central_cds_event":central,
                }
                new.append(ev)
            offset=0; block=[]; start=None
    return events + new


GENE_LEVEL_SAFEGUARD_SCHEMA = "v3.17-gene-level-indel-conflict-v3"

def _event_has_causal_veto(e: Dict[str, Any]) -> bool:
    """Return True when comparative/gene-level evidence forbids an event from driving loss."""
    return any(truthy(e.get(k, False)) for k in (
        "cross_species_loss_veto",
        "ancestral_alignment_loss_veto",
        "gene_level_loss_veto",
        "cesar2_loss_veto",
        "raw_read_loss_veto",
        "short_compensating_pair",
    ))

def apply_gene_level_indel_safeguards(results: List[Dict[str, Any]], panel: pd.DataFrame,
                                       max_compensating_span_nt: int = 15) -> pd.DataFrame:
    """Reconcile nearby frame-restoring indels and preserve outgroup annotation conflicts.

    This is intentionally a *gene-level* pass. Event-level aligners can split one local haplotype
    difference into a -1/+1 pair a few bases apart. Such a pair may be a real compensated allele
    or merely gap-placement ambiguity, but it is not evidence for persistent frameshift-mediated
    pseudogenization when the reading frame is restored locally.

    The pass also records whether a terrestrial/hippo species has the specific pattern that should
    remain a conflict: one replicated disabling lesion plus an otherwise complete, concordant,
    exception-rescued/intact coding model. The TOGA-like layer consumes this flag and cannot
    silently turn the earlier structural UNKNOWN back into CLEAR_LOSS without independent
    read/transcript confirmation or a second disabling lesion.
    """
    role_map = dict(zip(panel.get("Species Key", pd.Series(dtype=str)).astype(str),
                        panel.get("Panel Role", pd.Series(dtype=str)).astype(str))) if panel is not None and not panel.empty else {}
    rows: List[Dict[str, Any]] = []
    for r in results or []:
        if r.get("status") != "ok":
            continue
        sp = str(r.get("species_key", ""))
        events = r.get("events", []) or []
        # Reset only fields owned by this layer so report-only reruns are deterministic.
        for e in events:
            for k in (
                "gene_level_loss_veto", "gene_level_safeguard_reason",
                "compensating_indel_cluster", "compensating_indel_cluster_id",
                "compensating_indel_span_nt", "compensating_indel_net_frame_delta",
            ):
                e.pop(k, None)

        frames = []
        for e in events:
            et = str(e.get("event_type", ""))
            if "frameshift" not in et or et == "frameshift_induced_stop":
                continue
            d = _as_int(e.get("frame_delta"), 0) or 0
            cp = _as_int(e.get("cds_pos"), None)
            if not d or cp is None:
                continue
            if str(e.get("confidence", "MEDIUM")) not in {"HIGH", "MEDIUM"}:
                continue
            frames.append((cp, e))
        frames.sort(key=lambda z: z[0])

        # Find the shortest local block whose cumulative frame offset returns to zero.
        used = set()
        cluster_no = 0
        for i, (start_pos, _) in enumerate(frames):
            if i in used:
                continue
            cum = 0
            block_idx = []
            for j in range(i, len(frames)):
                pos, e = frames[j]
                if pos - start_pos > int(max_compensating_span_nt):
                    break
                block_idx.append(j)
                cum += int(_as_int(e.get("frame_delta"), 0) or 0)
                if len(block_idx) >= 2 and cum % 3 == 0:
                    cluster_no += 1
                    cid = f"{safe_name(sp)}:COMP{cluster_no}"
                    span = max(0, pos - start_pos)
                    members = [frames[k][1] for k in block_idx]
                    for m in members:
                        m["compensating_indel_cluster"] = True
                        m["compensating_indel_cluster_id"] = cid
                        m["compensating_indel_span_nt"] = span
                        m["compensating_indel_net_frame_delta"] = cum
                        m["gene_level_loss_veto"] = True
                        m["loss_support_event"] = False
                        msg = (
                            f"nearby frameshift candidates restore the reading frame within {span} nt "
                            f"(net frame delta {cum}, modulo 3 = 0); treat as a compensated allele or "
                            "local gap-placement ambiguity rather than persistent pseudogenization"
                        )
                        m["gene_level_safeguard_reason"] = msg
                        prev = str(m.get("event_adjudication_reason", "") or "")
                        if msg not in prev:
                            m["event_adjudication_reason"] = prev + ("; " if prev else "") + msg
                    used.update(block_idx)
                    rows.append({
                        "species_key": sp, "safeguard": "SHORT_COMPENSATING_INDEL_CLUSTER",
                        "cluster_id": cid, "event_keys": ";".join(str(m.get("normalized_event_key", "")) for m in members),
                        "span_nt": span, "net_frame_delta": cum, "loss_veto": True,
                        "reason": members[0].get("gene_level_safeguard_reason", ""),
                    })
                    break

        ann = r.get("annotation_audit", {}) or {}
        orf = r.get("orf_qc", {}) or {}
        role = str(role_map.get(sp, "")).lower()
        ann_intact = truthy(ann.get("intact_annotation", False))
        ann_conc = str(ann.get("selected_locus_annotation_concordance", ""))
        callable_ex = r.get("exons", []) or []
        callable_n = sum(1 for x in callable_ex if str(x.get("confidence", "")) in {"HIGH", "MEDIUM"} and _as_float(x.get("coverage"), 0.0) >= 0.70)
        callable_frac = callable_n / max(1, len(callable_ex))
        active_e3 = [e for e in events if truthy(e.get("gene_disrupting")) and truthy(e.get("loss_support_event"))
                     and _event_evidence_rank(e.get("event_evidence_level")) >= 3 and not _event_has_causal_veto(e)]
        active_e4 = [e for e in active_e3 if str(e.get("event_evidence_level", "")) == "E4_REPLICATED"
                     and truthy(e.get("replication_independence_verified"))]
        outgroup_single_conflict = bool(
            role in {"land", "hippo"} and len(active_e3) == 1 and len(active_e4) == 1 and
            ann_intact and ann_conc.startswith("CONCORDANT") and callable_frac >= 0.90 and
            not truthy(active_e4[0].get("raw_read_validated", False))
        )
        r["gene_level_outgroup_single_lesion_conflict"] = outgroup_single_conflict
        r["gene_level_compensating_indel_cluster_count"] = cluster_no
        r["gene_level_loss_veto_event_count"] = sum(1 for e in events if truthy(e.get("gene_level_loss_veto")))
        if outgroup_single_conflict:
            e = active_e4[0]
            msg = (
                "single replicated disabling lesion in a terrestrial/hippo species conflicts with an otherwise complete, "
                "locus-concordant intact/exception-rescued coding model; preserve as genomic-vs-annotation CONFLICT until "
                "raw reads/transcripts or a second independent disabling lesion resolve the discrepancy"
            )
            r["gene_level_conflict_reason"] = msg
            e["gene_level_outgroup_single_lesion_conflict"] = True
            rows.append({
                "species_key": sp, "safeguard": "OUTGROUP_SINGLE_REPLICATED_LESION_CONFLICT",
                "cluster_id": "", "event_keys": str(e.get("normalized_event_key", "")),
                "span_nt": "", "net_frame_delta": _as_int(e.get("frame_delta"), 0) or 0,
                "loss_veto": False, "reason": msg,
            })
        else:
            r.pop("gene_level_conflict_reason", None)
    return pd.DataFrame(rows)


# -----------------------------------------------------------------------------
# v3.17 TOGA/CESAR-inspired post-hoc evidence layers
# -----------------------------------------------------------------------------

def _cesar2_ref_exon_sequence(exon: RefExon) -> str:
    """Encode split-codon phase for CESAR2 by lower-casing partial codon bases."""
    seq = str(exon.seq).upper()
    start_phase = int(exon.phase_at_start or 0) % 3
    n_start = (3 - start_phase) % 3 if start_phase else 0
    end_phase = int(exon.cds_end or 0) % 3
    n_end = end_phase if end_phase else 0
    chars = list(seq)
    for i in range(min(n_start, len(chars))):
        chars[i] = chars[i].lower()
    for i in range(max(0, len(chars) - n_end), len(chars)):
        chars[i] = chars[i].lower()
    return "".join(chars)


def _parse_cesar_fasta_text(text: str) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    name = None
    buf: List[str] = []
    for raw in str(text or "").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(buf)))
            name = line[1:].strip() or f"record_{len(records)+1}"
            buf = []
        elif name is not None:
            buf.append(re.sub(r"\s+", "", line))
    if name is not None:
        records.append((name, "".join(buf)))
    return records


def _internal_gap_runs(ref_aln: str, qry_aln: str) -> List[Dict[str, Any]]:
    """Return internal insertion/deletion runs from an equal-length pairwise alignment."""
    if not ref_aln or len(ref_aln) != len(qry_aln):
        return []
    out = []
    n = len(ref_aln)
    i = 0
    while i < n:
        r = ref_aln[i]
        q = qry_aln[i]
        kind = None
        if r != "-" and q == "-":
            kind = "deletion"
        elif r == "-" and q != "-":
            kind = "insertion"
        if not kind:
            i += 1
            continue
        j = i + 1
        while j < n:
            r2, q2 = ref_aln[j], qry_aln[j]
            if kind == "deletion" and r2 != "-" and q2 == "-":
                j += 1; continue
            if kind == "insertion" and r2 == "-" and q2 != "-":
                j += 1; continue
            break
        # Ignore terminal padding. CESAR query windows include genomic flank and
        # terminal gaps are not coding indels.
        left_ref = any(c != "-" for c in ref_aln[:i])
        right_ref = any(c != "-" for c in ref_aln[j:])
        if left_ref and right_ref:
            out.append({"kind":kind, "start_col":i, "end_col":j-1, "length":j-i,
                        "frameshifting":((j-i) % 3 != 0)})
        i = j
    return out


def _score_cesar2_alignment(ref_aln: str, qry_aln: str) -> Dict[str, Any]:
    """Conservative parser for direct CESAR2 exon-mode FASTA output."""
    ref_aln = re.sub(r"\s+", "", str(ref_aln or ""))
    qry_aln = re.sub(r"\s+", "", str(qry_aln or ""))
    if not ref_aln or len(ref_aln) != len(qry_aln):
        return {"parsed":False, "reason":"CESAR2 output did not provide an equal-length reference/query alignment"}
    runs = _internal_gap_runs(ref_aln, qry_aln)
    informative = matches = 0
    qry_coding: List[str] = []
    for r, q in zip(ref_aln.upper(), qry_aln.upper()):
        if r in DNA and q in DNA:
            informative += 1
            matches += int(r == q)
        # Query bases aligned to a coding reference base are coding; query bases
        # in internal insertion columns are retained as putative coding insertions.
        if q in DNA and (r in DNA or r == "-"):
            qry_coding.append(q)
    qseq = "".join(qry_coding)
    aa = ""
    internal_stops = 0
    if len(qseq) >= 3:
        trim = qseq[:len(qseq) - (len(qseq) % 3)]
        try:
            aa = str(Seq(trim).translate())
            internal_stops = aa[:-1].count("*") if aa else 0
        except Exception:
            aa = ""
    fs_runs = [x for x in runs if x.get("frameshifting")]
    return {
        "parsed":True,
        "alignment_length":len(ref_aln),
        "informative_bases":informative,
        "identity":matches / informative if informative else float("nan"),
        "indel_run_count":len(runs),
        "frameshift_indel_count":len(fs_runs),
        "frameshift_indels":fs_runs,
        "query_coding_length":len(qseq),
        "query_length_mod3":len(qseq) % 3,
        "internal_stop_count":internal_stops,
        "query_orf_intact":bool(len(qseq) >= 3 and len(qseq) % 3 == 0 and internal_stops == 0 and len(fs_runs) == 0),
    }


def _run_cesar2_once(cesar_exe: str, input_fasta: Path, out_prefix: Path,
                       extra_args: Optional[Sequence[str]] = None) -> Dict[str, Any]:
    """Run CESAR2 directly, first with mammalian splice profiles, then without explicit clade.

    For single-exon mode, callers should pass --firstexon/--lastexon when appropriate;
    CESAR2 otherwise assumes an internal exon and can fail on terminal coding exons.
    """
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    extra = list(extra_args or [])
    attempts = [
        [cesar_exe, str(input_fasta), "--clade", "human", *extra],
        [cesar_exe, str(input_fasta), *extra],
    ]
    last = None
    for cmd in attempts:
        cp = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
        last = cp
        if cp.returncode == 0 and (cp.stdout or "").strip():
            (out_prefix.with_suffix(".stdout.fa")).write_text(cp.stdout or "")
            (out_prefix.with_suffix(".stderr.txt")).write_text(cp.stderr or "")
            return {"status":"OK", "command":" ".join(map(str, cmd)), "stdout":cp.stdout or "", "stderr":cp.stderr or ""}
    if last is not None:
        (out_prefix.with_suffix(".stderr.txt")).write_text(last.stderr or "")
        return {"status":"ERROR", "returncode":last.returncode, "stderr":last.stderr or "", "command":" ".join(map(str, attempts[-1]))}
    return {"status":"ERROR", "reason":"CESAR2 was not executed"}


def run_cesar2_posthoc_for_results(results: List[Dict[str, Any]], ref_exons: List[RefExon],
                                    cesar_exe: Optional[str], outdir: Path,
                                    *, panel: Optional[pd.DataFrame] = None,
                                    cache_root: Optional[Path] = None,
                                    datasets_exe: Optional[str] = None,
                                    exon_flank: int = 120, gene_flank: int = 5000,
                                    enabled: bool = True) -> pd.DataFrame:
    """Run real CESAR2 gene-aware/exon-aware realignment on cached selected loci.

    The full-gene CESAR2 call is retained as an audit artifact. Exon-mode calls are
    parsed conservatively and used only as an independent cross-check of candidate
    frameshifts/splice structure. Failure to run or parse CESAR2 never changes a call.
    """
    rows: List[Dict[str, Any]] = []
    croot = outdir / "selection_and_timing" / "cesar2"
    croot.mkdir(parents=True, exist_ok=True)
    if not enabled or not cesar_exe:
        status = "SKIPPED" if not enabled else "CESAR2_NOT_FOUND"
        for r in results:
            if r.get("status") == "ok":
                r["cesar2"] = {"status":status, "schema":CESAR2_QC_SCHEMA_VERSION}
        pd.DataFrame([{"status":status, "schema":CESAR2_QC_SCHEMA_VERSION}]).to_csv(croot/"cesar2_status.tsv", sep="\t", index=False)
        return pd.DataFrame()

    for r in results:
        if r.get("status") != "ok":
            continue
        sp = str(r.get("species_key", "")); acc = str(r.get("assembly_accession", ""))
        genome = Path(str(r.get("genome_fasta", "") or ""))
        locus = r.get("locus", {}) or {}
        temporary_genome = False
        # Normal full runs intentionally delete the uncompressed per-species scratch FASTA
        # immediately after the primary analysis, retaining only the shared validated .fna.gz
        # cache.  CESAR2 runs later, so rematerialize exactly one genome at a time when the
        # original scratch path no longer exists.  This also makes --report-only CESAR2-capable
        # without permanently retaining dozens of mammalian FASTAs.
        if not genome.exists() and cache_root is not None and panel is not None and not panel.empty:
            try:
                prow = panel.loc[panel["Assembly Accession"].astype(str) == acc]
                if not prow.empty:
                    prow_dict = prow.iloc[0].to_dict()
                    gz = ensure_shared_compressed_genome(prow_dict, Path(cache_root), str(datasets_exe or "datasets"))
                    cesar_scratch = Path(cache_root) / "scratch" / "cesar2"
                    genome = materialize_genome(gz, cesar_scratch, acc)
                    temporary_genome = True
                    logging.info("CESAR2 rematerialized cached genome %s for %s", acc, sp)
            except Exception as exc:
                logging.warning("CESAR2 could not rematerialize genome %s for %s: %s", acc, sp, exc)
        if not genome.exists() or not locus.get("contig"):
            r["cesar2"] = {
                "status":"GENOME_OR_LOCUS_UNAVAILABLE",
                "schema":CESAR2_QC_SCHEMA_VERSION,
                "genome_path":str(genome),
                "genome_exists":bool(genome.exists()),
                "locus_contig":str(locus.get("contig", "")),
            }
            continue
        sdir = croot / safe_name(sp) / safe_name(acc)
        sdir.mkdir(parents=True, exist_ok=True)
        idx = None
        try:
            idx = SeqIO.index(str(genome), "fasta")
            strand = str(locus.get("strand", "+"))
            contig = str(locus.get("contig"))
            # Whole-gene audit using all coding exons and the selected genomic locus.
            gs = max(1, int(locus.get("start", 1)) - int(gene_flank))
            ge = int(locus.get("end", gs)) + int(gene_flank)
            gene_query = get_seq(idx, contig, gs, ge, strand)
            gene_in = sdir / "gene_mode_input.fa"
            with open(gene_in, "w") as fh:
                for ex in ref_exons:
                    fh.write(f">REF_exon_{ex.index:03d}\n{_cesar2_ref_exon_sequence(ex)}\n")
                fh.write("####\n")
                fh.write(f">QUERY_{safe_name(sp)}\n{gene_query}\n")
            gene_run = _run_cesar2_once(str(cesar_exe), gene_in, sdir / "gene_mode")

            exon_by_idx = {_as_int(x.get("exon_index")): x for x in (r.get("exons", []) or []) if _as_int(x.get("exon_index")) is not None}
            exon_qc = []
            for ex in ref_exons:
                er = exon_by_idx.get(ex.index, {}) or {}
                gmin, gmax = _as_int(er.get("genomic_min")), _as_int(er.get("genomic_max"))
                coord_source = "analysis_json"
                if gmin is None or gmax is None:
                    gmin, gmax, coord_source = _cesar_fallback_exon_coords(outdir, acc, ex, locus, strand)
                if gmin is None or gmax is None:
                    exon_qc.append({"exon_index":ex.index, "status":"NO_GENOMIC_COORDINATES", "parsed":False, "coordinate_source":"unavailable"})
                    continue
                qstart = max(1, min(gmin, gmax) - int(exon_flank))
                qend = max(gmin, gmax) + int(exon_flank)
                qseq = get_seq(idx, contig, qstart, qend, strand)
                inp = sdir / f"exon_{ex.index:03d}_input.fa"
                inp.write_text(f">REF_exon_{ex.index:03d}\n{_cesar2_ref_exon_sequence(ex)}\n####\n>QUERY_{safe_name(sp)}_exon_{ex.index:03d}\n{qseq}\n")
                terminal_args = []
                if ex.index == 1:
                    terminal_args.append("--firstexon")
                if ex.index == len(ref_exons):
                    terminal_args.append("--lastexon")
                run = _run_cesar2_once(str(cesar_exe), inp, sdir / f"exon_{ex.index:03d}", terminal_args)
                row = {"exon_index":ex.index, "status":run.get("status", "ERROR"),
                       "terminal_mode": ";".join(terminal_args) if terminal_args else "INTERNAL"}
                if run.get("status") == "OK":
                    recs = _parse_cesar_fasta_text(run.get("stdout", ""))
                    if len(recs) >= 2:
                        # Direct CESAR2 exon mode returns a reference alignment followed by query alignment.
                        ref_aln = recs[0][1]
                        # Prefer the last record as query in case CESAR emitted additional reference/profile records.
                        qry_aln = recs[-1][1]
                        row.update(_score_cesar2_alignment(ref_aln, qry_aln))
                        row["reference_record"] = recs[0][0]; row["query_record"] = recs[-1][0]
                    else:
                        row.update({"parsed":False, "reason":"CESAR2 stdout was not parseable as >=2 FASTA records"})
                exon_qc.append(row)
                rows.append({"species_key":sp, "assembly_accession":acc, **row})

            parsed = [x for x in exon_qc if truthy(x.get("parsed"))]
            fs_exons = sorted({int(x["exon_index"]) for x in parsed if (_as_int(x.get("frameshift_indel_count"),0) or 0) > 0})
            stop_exons = sorted({int(x["exon_index"]) for x in parsed if (_as_int(x.get("internal_stop_count"),0) or 0) > 0})
            intact_exons = sorted({int(x["exon_index"]) for x in parsed if truthy(x.get("query_orf_intact")) and (_as_float(x.get("identity"),0.0) or 0.0) >= 0.75})
            exon_evidence_status = "AVAILABLE" if parsed else "CESAR2_EXON_EVIDENCE_UNAVAILABLE"
            info = {
                "status":"OK" if parsed else ("EXON_EVIDENCE_UNAVAILABLE" if gene_run.get("status") == "OK" else "UNPARSED"),
                "exon_evidence_status": exon_evidence_status,
                "schema":CESAR2_QC_SCHEMA_VERSION,
                "executable":str(cesar_exe),
                "gene_mode_status":gene_run.get("status", "ERROR"),
                "parsed_exon_count":len(parsed),
                "expected_exon_count":len(ref_exons),
                "frameshift_exons":fs_exons,
                "internal_stop_exons":stop_exons,
                "clean_intact_exons":intact_exons,
                "frameshift_exon_count":len(fs_exons),
                "internal_stop_exon_count":len(stop_exons),
                "clean_intact_exon_count":len(intact_exons),
                "all_parsed_exons_intact":bool(parsed and len(parsed) == len(ref_exons) and len(fs_exons) == 0 and len(stop_exons) == 0 and len(intact_exons) == len(parsed)),
                "exons":exon_qc,
            }
            r["cesar2"] = info

            # Independent event cross-check. A clean CESAR2 exon can veto an alignment-derived
            # candidate as a *loss* signal, while preserving the underlying genomic variant for audit.
            for e in r.get("events", []) or []:
                ei = _as_int(e.get("exon_index"))
                et = str(e.get("event_type", ""))
                if ei is None or "frameshift" not in et:
                    continue
                e["cesar2_tested"] = ei in {int(x.get("exon_index")) for x in parsed}
                e["cesar2_frameshift_support"] = ei in fs_exons
                e["cesar2_clean_exon_veto"] = ei in intact_exons and ei not in fs_exons
                if truthy(e.get("cesar2_clean_exon_veto")) and str(e.get("event_evidence_level", "")) != "E4_REPLICATED":
                    e["cesar2_loss_veto"] = True
                    e["loss_support_event"] = False
                    _append_reason_once(
                        e, "event_adjudication_reason",
                        "CESAR2 gene-aware exon realignment reconstructs an intact reading frame at this exon; the alignment-derived frameshift is retained as a variant/candidate but cannot by itself support gene loss"
                    )
                elif ei in fs_exons:
                    e["cesar2_loss_veto"] = False
                    _append_reason_once(
                        e, "event_adjudication_reason",
                        "CESAR2 independently reproduces a frameshifting indel in the same coding exon"
                    )
        except Exception as exc:
            r["cesar2"] = {"status":"ERROR", "schema":CESAR2_QC_SCHEMA_VERSION, "reason":f"{type(exc).__name__}: {exc}"}
        finally:
            if idx is not None:
                try: idx.close()
                except Exception: pass
            if temporary_genome:
                try:
                    genome.unlink(missing_ok=True)
                    for suffix in [".fai", ".nhr", ".nin", ".nsq", ".ndb", ".not", ".ntf", ".nto"]:
                        Path(str(genome) + suffix).unlink(missing_ok=True)
                except Exception as exc:
                    logging.debug("Could not remove temporary CESAR2 genome %s: %s", genome, exc)
    if rows:
        pd.DataFrame(rows).to_csv(croot/"cesar2_exon_audit.tsv", sep="\t", index=False)
    status_rows = []
    for r in results:
        if r.get("status") == "ok":
            c = r.get("cesar2", {}) or {}
            status_rows.append({"species_key":r.get("species_key"), "assembly_accession":r.get("assembly_accession"),
                                "status":c.get("status"), "gene_mode_status":c.get("gene_mode_status"),
                                "parsed_exon_count":c.get("parsed_exon_count"), "frameshift_exon_count":c.get("frameshift_exon_count"),
                                "internal_stop_exon_count":c.get("internal_stop_exon_count"), "clean_intact_exon_count":c.get("clean_intact_exon_count"),
                                "all_parsed_exons_intact":c.get("all_parsed_exons_intact"),
                                "exon_evidence_status":c.get("exon_evidence_status", "CESAR2_EXON_EVIDENCE_UNAVAILABLE"),
                                "schema":CESAR2_QC_SCHEMA_VERSION})
    if status_rows:
        pd.DataFrame(status_rows).to_csv(croot/"cesar2_status.tsv", sep="\t", index=False)
    return pd.DataFrame(rows)


def _gff_gene_symbol(attrs: Dict[str, str]) -> str:
    for k in ("gene", "gene_name", "Name", "locus_tag"):
        v = str(attrs.get(k, "") or "").strip()
        if v:
            return v
    v = str(attrs.get("ID", "") or "")
    return re.sub(r"^(?:gene:|GeneID:)", "", v)


def _gff_gene_neighborhood(gff_gz: Optional[Path], contig: str, start: int, end: int,
                           strand: str, focal_gene: str, flank: int, n_neighbors: int) -> Dict[str, Any]:
    if not gff_gz or not Path(gff_gz).exists():
        return {"status":"GFF_UNAVAILABLE"}
    genes = []
    lo, hi = max(1, int(start)-int(flank)), int(end)+int(flank)
    try:
        with gzip.open(gff_gz, "rt", errors="replace") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                fs = line.rstrip("\n").split("\t")
                if len(fs) < 9 or fs[0] != contig or fs[2] != "gene":
                    continue
                gs, ge = _as_int(fs[3]), _as_int(fs[4])
                if gs is None or ge is None or ge < lo or gs > hi:
                    continue
                attrs = _parse_gff3_attrs(fs[8])
                sym = _gff_gene_symbol(attrs)
                if not sym:
                    continue
                genes.append({"symbol":sym, "start":gs, "end":ge, "strand":fs[6]})
    except Exception as exc:
        return {"status":"ERROR", "reason":f"{type(exc).__name__}: {exc}"}
    # Remove the focal overlapping gene and uninformative self-like records.
    fg = str(focal_gene or "").upper()
    keep=[]
    for g in genes:
        overlap = int(g["end"]) >= int(start) and int(g["start"]) <= int(end)
        if overlap and (str(g["symbol"]).upper() == fg or overlap):
            continue
        keep.append(g)
    left = sorted([g for g in keep if int(g["end"]) < int(start)], key=lambda g: int(start)-int(g["end"]))[:int(n_neighbors)]
    right = sorted([g for g in keep if int(g["start"]) > int(end)], key=lambda g: int(g["start"])-int(end))[:int(n_neighbors)]
    if str(strand) == "-":
        upstream, downstream = right, left
    else:
        upstream, downstream = left, right
    return {
        "status":"OK",
        "upstream_symbols":[g["symbol"] for g in upstream],
        "downstream_symbols":[g["symbol"] for g in downstream],
        "upstream":upstream, "downstream":downstream,
        "annotated_gene_count_in_window":len(keep),
    }


def build_wide_locus_synteny(results: List[Dict[str, Any]], panel: pd.DataFrame, gene: str,
                              datasets_exe: Optional[str], cache_root: Path, outdir: Path,
                              *, flank: int = 1000000, n_neighbors: int = 5,
                              enabled: bool = True) -> pd.DataFrame:
    """Validate the selected locus using neighboring annotated genes over a broad genomic window."""
    rows=[]
    pmap={str(x.get("Species Key","")):x for x in panel.to_dict(orient="records")}
    primary_result={}
    for r in results:
        sp=str(r.get("species_key","")); pr=pmap.get(sp,{})
        target_acc=str(pr.get("Assembly Accession","") or "")
        if sp not in primary_result or str(r.get("assembly_accession","")) == target_acc:
            primary_result[sp]=r
    if not enabled:
        for r in results:
            if r.get("status") == "ok": r["wide_locus_synteny"]={"status":"SKIPPED", "schema":WIDE_SYNTENY_SCHEMA_VERSION}
        return pd.DataFrame()
    for sp,r in primary_result.items():
        if r.get("status") != "ok": continue
        loc=r.get("locus",{}) or {}; acc=str(r.get("assembly_accession","") or "")
        prof={"status":"GFF_UNAVAILABLE"}
        if datasets_exe and acc and loc.get("contig"):
            try:
                gff=_cached_assembly_gff3(acc,datasets_exe,cache_root)
                prof=_gff_gene_neighborhood(gff,str(loc.get("contig")),int(loc.get("start",1)),int(loc.get("end",1)),str(loc.get("strand","+")),gene,flank,n_neighbors)
            except Exception as exc:
                prof={"status":"ERROR","reason":f"{type(exc).__name__}: {exc}"}
        prof.update({"schema":WIDE_SYNTENY_SCHEMA_VERSION,"species_key":sp,"assembly_accession":acc})
        r["wide_locus_synteny"]=prof

    # Consensus neighborhood from independently intact-looking non-cetacean references.
    refs=[]
    for sp,r in primary_result.items():
        pr=pmap.get(sp,{})
        if str(pr.get("Panel Role","")).lower() == "cetacean": continue
        a=r.get("annotation_audit",{}) or {}; mp=r.get("miniprot",{}) or {}; orf=r.get("orf_qc",{}) or {}
        intact_like = bool(truthy(a.get("annotation_can_veto_loss",False)) or
                           (truthy(orf.get("orf_structurally_intact",False)) and str(mp.get("status",""))=="OK" and
                            truthy(mp.get("selected_locus_supported",False)) and (_as_int(mp.get("frameshift_count"),0) or 0)==0 and (_as_int(mp.get("stop_codon_count"),0) or 0)==0))
        prof=r.get("wide_locus_synteny",{}) or {}
        if intact_like and prof.get("status")=="OK": refs.append(prof)
    def consensus_side(side:str)->List[str]:
        out=[]
        for i in range(int(n_neighbors)):
            vals=[str(x.get(f"{side}_symbols",[])[i]) for x in refs if len(x.get(f"{side}_symbols",[]) or [])>i]
            if not vals: continue
            c=Counter(vals); sym,n=c.most_common(1)[0]
            if n>=max(1,min(2,len(refs))): out.append(sym)
        return out
    cu=consensus_side("upstream"); cd=consensus_side("downstream")
    for sp,r in primary_result.items():
        prof=r.get("wide_locus_synteny",{}) or {}
        if prof.get("status")!="OK":
            rows.append({"species_key":sp,"assembly_accession":r.get("assembly_accession"),"status":prof.get("status","NOT_TESTED"),
                         "consensus_upstream":";".join(cu),"consensus_downstream":";".join(cd),"schema":WIDE_SYNTENY_SCHEMA_VERSION})
            continue
        up=[str(x) for x in prof.get("upstream_symbols",[])]; dn=[str(x) for x in prof.get("downstream_symbols",[])]
        expected=cu+cd; observed=up+dn
        positional_hits=sum(1 for a,b in zip(up,cu) if a==b)+sum(1 for a,b in zip(dn,cd) if a==b)
        set_hits=len(set(expected)&set(observed))
        denom=max(1,len(expected))
        positional_score=positional_hits/denom; set_score=set_hits/denom
        score=max(positional_score,0.85*set_score)
        compared=len(expected)
        supported=bool(compared>=2 and score>=0.50)
        strong=bool(compared>=3 and score>=0.67)
        prof.update({"consensus_upstream":cu,"consensus_downstream":cd,"neighbor_comparison_count":compared,
                     "wide_synteny_score":score,"wide_synteny_supported":supported,"wide_synteny_strong":strong})
        rows.append({"species_key":sp,"assembly_accession":r.get("assembly_accession"),"status":"OK",
                     "upstream_symbols":";".join(up),"downstream_symbols":";".join(dn),
                     "consensus_upstream":";".join(cu),"consensus_downstream":";".join(cd),
                     "neighbor_comparison_count":compared,"wide_synteny_score":score,
                     "wide_synteny_supported":supported,"wide_synteny_strong":strong,"schema":WIDE_SYNTENY_SCHEMA_VERSION})
    # Propagate the primary-assembly neighborhood to other same-species assembly results for species-level inference.
    for r in results:
        sp=str(r.get("species_key",""))
        if sp in primary_result and r is not primary_result[sp]:
            r["wide_locus_synteny"]=dict(primary_result[sp].get("wide_locus_synteny",{}) or {})
    df=pd.DataFrame(rows)
    if not df.empty:
        (outdir/"tables").mkdir(parents=True,exist_ok=True)
        df.to_csv(outdir/"tables"/"wide_locus_synteny.tsv",sep="\t",index=False)
    return df


def _event_cds_position(e: Dict[str, Any]) -> Optional[int]:
    for k in ("cds_pos", "cds_start", "reference_cds_pos"):
        v=_as_int(e.get(k))
        if v is not None and v>0: return v
    return None




def _load_reference_manifest_rows(outdir: Path, limit: int = 5) -> List[Dict[str, Any]]:
    p = outdir / "references" / "reference_manifest.tsv"
    if not p.exists():
        return []
    try:
        df = pd.read_csv(p, sep="\t")
    except Exception:
        return []
    rows=[]
    for _, rr in df.head(max(1, int(limit))).iterrows():
        d=rr.to_dict()
        rdir=Path(str(d.get("reference_directory", "") or ""))
        if rdir.exists() and (rdir / "coding_exons.fa").exists():
            rows.append(d)
    return rows


def run_multireference_projection_consensus(results: List[Dict[str, Any]], panel: pd.DataFrame,
                                             outdir: Path, cache_root: Path,
                                             datasets_exe: Optional[str], blastn_exe: Optional[str],
                                             *, max_references: int = 5,
                                             min_informative: int = 3,
                                             consensus_fraction: float = 0.67,
                                             max_locus_gap: int = 2_000_000,
                                             threads: int = 2,
                                             enabled: bool = True) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Independently project several QC-passed reference transcript models into each target genome.

    This is deliberately independent of the primary-coordinate projection.  Each reference model
    gets its own exon BLAST, locus clustering, and reconstructed ORF.  The integrated result is
    used as orthology/intactness support, not as a substitute for exact genomic lesion validation.
    """
    tdir=outdir/"selection_and_timing"/"multireference_projection"; tdir.mkdir(parents=True,exist_ok=True)
    refs=_load_reference_manifest_rows(outdir, max_references)
    if (not enabled) or (not blastn_exe) or len(refs) < 2:
        st="SKIPPED" if not enabled else "BLAST_OR_REFERENCES_UNAVAILABLE"
        pd.DataFrame([{"status":st,"schema":MULTIREF_PROJECTION_SCHEMA_VERSION,"reference_count":len(refs)}]).to_csv(tdir/"status.tsv",sep="\t",index=False)
        return pd.DataFrame(), pd.DataFrame()
    pmap={str(x.get("Assembly Accession","")):x for x in panel.to_dict(orient="records")}
    rows=[]; summary=[]
    scratch=Path(cache_root)/"scratch"/"multiref_projection"
    for r in results:
        if r.get("status") != "ok": continue
        sp=str(r.get("species_key","")); acc=str(r.get("assembly_accession","")); primary=r.get("locus",{}) or {}
        genome=Path(str(r.get("genome_fasta","") or "")); temporary=False
        if not genome.exists() and acc in pmap and datasets_exe:
            try:
                gz=ensure_shared_compressed_genome(pmap[acc], Path(cache_root), str(datasets_exe))
                genome=materialize_genome(gz, scratch, acc); temporary=True
            except Exception as exc:
                logging.warning("Multi-reference projection could not rematerialize %s: %s", acc, exc)
        species_rows=[]
        if not genome.exists():
            r["multireference_projection"]={"status":"GENOME_UNAVAILABLE","schema":MULTIREF_PROJECTION_SCHEMA_VERSION}
            continue
        idx=None
        try:
            idx=SeqIO.index(str(genome),"fasta")
            sdir=tdir/safe_name(sp)/safe_name(acc); sdir.mkdir(parents=True,exist_ok=True)
            for j, meta in enumerate(refs,1):
                rdir=Path(str(meta.get("reference_directory",""))); qfa=rdir/"coding_exons.fa"
                try:
                    rex, rcds=load_reference_exons(qfa)
                    bout=sdir/f"R{j:02d}_blast.tsv.gz"
                    run_blast_sensitive(qfa, genome, bout, str(blastn_exe), max(1,int(threads)), False)
                    bdf=load_blast(bout); cands=locus_candidates(bdf,rex,int(max_locus_gap))
                except Exception as exc:
                    species_rows.append({"species_key":sp,"assembly_accession":acc,"reference_index":j,"reference_species":meta.get("taxname",meta.get("query_species","")),"reference_transcript":meta.get("transcript_accession",""),"status":"ERROR","reason":f"{type(exc).__name__}: {exc}","schema":MULTIREF_PROJECTION_SCHEMA_VERSION})
                    continue
                if not cands:
                    species_rows.append({"species_key":sp,"assembly_accession":acc,"reference_index":j,"reference_species":meta.get("taxname",meta.get("query_species","")),"reference_transcript":meta.get("transcript_accession",""),"status":"NO_LOCUS","same_primary_locus":False,"schema":MULTIREF_PROJECTION_SCHEMA_VERSION})
                    continue
                best=cands[0]; same=False
                try:
                    same=(str(best.get("contig"))==str(primary.get("contig")) and str(best.get("strand"))==str(primary.get("strand")) and int(best.get("end",0)) >= int(primary.get("start",0))-250000 and int(best.get("start",0)) <= int(primary.get("end",0))+250000)
                except Exception: same=False
                bestdf=bdf.loc[best["indices"]].copy()
                exres={}
                for ex in rex:
                    hsps=bestdf[bestdf.qseqid==ex.exon].copy()
                    exres[ex.index]=merge_exon_calls(ex,hsps,idx,str(best.get("contig")),str(best.get("strand")),50)
                raw,_=build_target_cds(rex,exres)
                oq=assess_orf_integrity(raw,len(rcds))
                callable_exons=sum(_as_float(exres[x.index].get("coverage"),0)>=0.50 for x in rex)/max(1,len(rex))
                pclass="PARTIAL"
                if callable_exons>=0.80 and truthy(oq.get("orf_structurally_intact",False)): pclass="INTACT"
                elif callable_exons>=0.70 and truthy(oq.get("severe_orf_disruption",False)): pclass="DISRUPTED"
                rec={"species_key":sp,"assembly_accession":acc,"reference_index":j,"reference_species":meta.get("taxname",meta.get("query_species","")),"reference_transcript":meta.get("transcript_accession",""),"status":"OK","same_primary_locus":same,"candidate_contig":best.get("contig"),"candidate_start":best.get("start"),"candidate_end":best.get("end"),"candidate_strand":best.get("strand"),"candidate_score":best.get("score"),"callable_exon_fraction":callable_exons,"reconstructed_cds_length":len(raw),"length_mod3":oq.get("length_mod3"),"internal_stop_count":oq.get("internal_stop_count"),"orf_structurally_intact":oq.get("orf_structurally_intact"),"severe_orf_disruption":oq.get("severe_orf_disruption"),"projection_class":pclass,"schema":MULTIREF_PROJECTION_SCHEMA_VERSION}
                species_rows.append(rec)
        finally:
            if idx is not None: idx.close()
            if temporary:
                genome.unlink(missing_ok=True)
                Path(str(genome)+".fai").unlink(missing_ok=True)
        rows.extend(species_rows)
        ok=[x for x in species_rows if x.get("status")=="OK"]
        same=[x for x in ok if truthy(x.get("same_primary_locus",False))]
        informative=[x for x in same if _as_float(x.get("callable_exon_fraction"),0)>=0.50 and x.get("projection_class") in {"INTACT","DISRUPTED","PARTIAL"}]
        intact=sum(x.get("projection_class")=="INTACT" for x in informative); disrupted=sum(x.get("projection_class")=="DISRUPTED" for x in informative)
        denom=max(1,len(informative)); locus_frac=(len(same)/len(ok)) if ok else float("nan")
        consensus="INSUFFICIENT"
        if len(ok)>=min_informative and math.isfinite(locus_frac) and locus_frac < float(consensus_fraction): consensus="ORTHOLOGY_CONFLICT"
        elif len(informative)>=min_informative and intact/denom >= float(consensus_fraction): consensus="INTACT_CONSENSUS"
        elif len(informative)>=min_informative and disrupted/denom >= float(consensus_fraction): consensus="DISRUPTED_CONSENSUS"
        elif len(informative)>=min_informative: consensus="MIXED"
        sm={"species_key":sp,"assembly_accession":acc,"status":"OK","reference_projection_count":len(ok),"same_primary_locus_count":len(same),"same_primary_locus_fraction":locus_frac,"informative_projection_count":len(informative),"intact_projection_count":intact,"disrupted_projection_count":disrupted,"intact_fraction":intact/denom if informative else float("nan"),"disrupted_fraction":disrupted/denom if informative else float("nan"),"consensus":consensus,"schema":MULTIREF_PROJECTION_SCHEMA_VERSION}
        summary.append(sm); r["multireference_projection"]=sm
    rdf=pd.DataFrame(rows); sdf=pd.DataFrame(summary)
    rdf.to_csv(tdir/"projection_details.tsv",sep="\t",index=False); sdf.to_csv(tdir/"projection_summary.tsv",sep="\t",index=False)
    return rdf,sdf


_SPLICEAI_MODEL_CACHE = None

def _load_spliceai_custom_models():
    global _SPLICEAI_MODEL_CACHE
    if _SPLICEAI_MODEL_CACHE is not None: return _SPLICEAI_MODEL_CACHE
    try:
        import numpy as np
        try:
            from tensorflow.keras.models import load_model
        except Exception:
            from keras.models import load_model
        try:
            from importlib.resources import files as resource_files
            import spliceai
            paths=[str(resource_files("spliceai").joinpath("models",f"spliceai{i}.h5")) for i in range(1,6)]
        except Exception:
            from pkg_resources import resource_filename
            paths=[resource_filename("spliceai",f"models/spliceai{i}.h5") for i in range(1,6)]
        from spliceai.utils import one_hot_encode
        models=[load_model(x,compile=False) for x in paths]
        _SPLICEAI_MODEL_CACHE=(models,one_hot_encode,np,None)
    except Exception as exc:
        _SPLICEAI_MODEL_CACHE=(None,None,None,f"{type(exc).__name__}: {exc}")
    return _SPLICEAI_MODEL_CACHE


def _spliceai_custom_probabilities(seq: str, models, one_hot_encode, npmod):
    seq=''.join(c if c in 'ACGT' else 'N' for c in str(seq).upper())
    pad='N'*5000
    x=one_hot_encode(pad+seq+pad)[None,:]
    ys=[]
    for m in models:
        try: y=m.predict(x,verbose=0)
        except TypeError: y=m.predict(x)
        ys.append(y)
    y=npmod.mean(ys,axis=0)
    return y[0,:,1], y[0,:,2]


def run_spliceai_splice_rescue(results: List[Dict[str,Any]], panel: pd.DataFrame, outdir: Path,
                               cache_root: Path, datasets_exe: Optional[str], *, enabled: bool=True,
                               context_flank: int=5000, rescue_threshold: float=0.50,
                               nearby_window: int=50) -> pd.DataFrame:
    """Use SpliceAI on transcript-oriented genomic sequence around provisional splice events.

    SpliceAI is used only as a rescue/veto channel.  A strong predicted expected or nearby cryptic
    splice site can prevent a provisional motif change from driving loss; absence of a prediction
    never promotes an event to validated loss because the model is not species-specific.
    """
    tdir=outdir/"selection_and_timing"/"spliceai"; tdir.mkdir(parents=True,exist_ok=True)
    if not enabled:
        pd.DataFrame([{"status":"SKIPPED","schema":SPLICEAI_QC_SCHEMA_VERSION}]).to_csv(tdir/"status.tsv",sep="\t",index=False); return pd.DataFrame()
    events_exist=any(any(str(e.get("event_type","")).startswith("potential_splice_") for e in (r.get("events",[]) or [])) for r in results)
    if not events_exist:
        pd.DataFrame([{"status":"NO_SPLICE_EVENTS","schema":SPLICEAI_QC_SCHEMA_VERSION}]).to_csv(tdir/"status.tsv",sep="\t",index=False); return pd.DataFrame()
    models,onehot,npm,err=_load_spliceai_custom_models()
    if models is None:
        pd.DataFrame([{"status":"SPLICEAI_UNAVAILABLE","reason":err,"schema":SPLICEAI_QC_SCHEMA_VERSION}]).to_csv(tdir/"status.tsv",sep="\t",index=False); return pd.DataFrame()
    pmap={str(x.get("Assembly Accession","")):x for x in panel.to_dict(orient="records")}; rows=[]; scratch=Path(cache_root)/"scratch"/"spliceai"
    for r in results:
        sev=[e for e in (r.get("events",[]) or []) if str(e.get("event_type","")).startswith("potential_splice_")]
        if r.get("status")!="ok" or not sev: continue
        sp=str(r.get("species_key","")); acc=str(r.get("assembly_accession","")); loc=r.get("locus",{}) or {}; genome=Path(str(r.get("genome_fasta","") or "")); temporary=False
        if not genome.exists() and acc in pmap and datasets_exe:
            try:
                gz=ensure_shared_compressed_genome(pmap[acc],Path(cache_root),str(datasets_exe)); genome=materialize_genome(gz,scratch,acc); temporary=True
            except Exception as exc:
                logging.warning("SpliceAI could not rematerialize %s: %s",acc,exc)
        if not genome.exists() or not loc.get("contig"): continue
        idx=None
        try:
            idx=SeqIO.index(str(genome),"fasta"); contig=str(loc.get("contig")); strand=str(loc.get("strand","+"))
            for e in sev:
                pos=_as_int(e.get("genomic_start")); et=str(e.get("event_type","")); key=str(e.get("normalized_event_key","") or event_signature(pd.Series(e)))
                if not pos: continue
                gs=max(1,pos-int(context_flank)); ge=pos+int(context_flank); seq=get_seq(idx,contig,gs,ge,strand)
                if not seq: continue
                center=(pos-gs) if strand=='+' else (ge-pos)
                try: ap,dp=_spliceai_custom_probabilities(seq,models,onehot,npm)
                except Exception as exc:
                    rows.append({"species_key":sp,"normalized_event_key":key,"status":"ERROR","reason":f"{type(exc).__name__}: {exc}","schema":SPLICEAI_QC_SCHEMA_VERSION}); continue
                probs=ap if 'acceptor' in et else dp; n=len(probs); center=max(0,min(n-1,int(center)))
                elo=max(0,center-3); ehi=min(n,center+4); expected=float(max(probs[elo:ehi])) if ehi>elo else float('nan')
                lo=max(0,center-int(nearby_window)); hi=min(n,center+int(nearby_window)+1)
                best=float('-inf'); best_i=None
                for ii in range(lo,hi):
                    if elo<=ii<ehi: continue
                    vv=float(probs[ii])
                    if vv>best: best=vv; best_i=ii
                nearby=best if best_i is not None else float('nan'); offset=(best_i-center) if best_i is not None else None
                cls='NO_RESCUE'; veto=False
                if math.isfinite(expected) and expected>=float(rescue_threshold): cls='EXPECTED_SITE_RETAINED'; veto=True
                elif math.isfinite(nearby) and nearby>=float(rescue_threshold): cls='NEARBY_CRYPTIC_SITE_RESCUE'; veto=True
                elif max(expected if math.isfinite(expected) else 0, nearby if math.isfinite(nearby) else 0)>=0.20: cls='AMBIGUOUS'
                e['spliceai_schema']=SPLICEAI_QC_SCHEMA_VERSION; e['spliceai_status']=cls; e['spliceai_expected_site_score']=expected; e['spliceai_nearby_site_score']=nearby; e['spliceai_nearby_offset']=offset; e['spliceai_loss_veto']=veto
                if veto:
                    e['loss_support_event']=False
                    _append_reason_once(e,'event_adjudication_reason',f"SpliceAI {cls}: expected score={expected:.3f}, nearby score={nearby:.3f}, nearby offset={offset}; provisional splice motif change cannot independently support loss")
                rows.append({"species_key":sp,"assembly_accession":acc,"normalized_event_key":key,"event_type":et,"status":"OK","spliceai_class":cls,"expected_site_score":expected,"nearby_site_score":nearby,"nearby_offset":offset,"loss_veto":veto,"schema":SPLICEAI_QC_SCHEMA_VERSION})
        finally:
            if idx is not None: idx.close()
            if temporary: genome.unlink(missing_ok=True)
    df=pd.DataFrame(rows); df.to_csv(tdir/"spliceai_splice_audit.tsv",sep="\t",index=False); return df


def build_isoform_aware_gene_evidence(annotation_df: pd.DataFrame, results: List[Dict[str,Any]], outdir: Path,
                                       *, enabled: bool=True) -> pd.DataFrame:
    rows=[]; rmap={str(r.get('species_key','')):r for r in results}
    if (not enabled) or annotation_df is None or annotation_df.empty:
        df=pd.DataFrame(); df.to_csv(outdir/'tables'/'isoform_aware_gene_state.tsv',sep='\t',index=False); return df
    for _,a in annotation_df.iterrows():
        sp=str(a.get('species_key','')); total=_as_int(a.get('annotation_transcript_models_seen'),0) or 0; intact=_as_int(a.get('annotation_intact_transcript_count'),0) or 0; clean=_as_int(a.get('annotation_clean_intact_transcript_count'),0) or 0
        accepted=_as_int(a.get('annotation_accepted_transcript_count'),0) or 0
        state='NO_ANNOTATED_ISOFORM'
        if intact>0: state='INTACT_ISOFORM_PRESENT'
        elif total>=2: state='ALL_ANNOTATED_ISOFORMS_NONINTACT'
        elif total==1: state='NO_INTACT_ISOFORM'
        rec={'species_key':sp,'isoform_state':state,'transcript_models_seen':total,'accepted_transcript_count':accepted,'intact_transcript_count':intact,'clean_intact_transcript_count':clean,'isoform_table':a.get('annotation_isoform_table',''),'all_intact_isoforms_cds_fasta':a.get('annotation_all_intact_isoforms_cds_fasta',''),'schema':ISOFORM_QC_SCHEMA_VERSION}
        rows.append(rec)
        if sp in rmap: rmap[sp]['isoform_evidence']=rec
    df=pd.DataFrame(rows); df.to_csv(outdir/'tables'/'isoform_aware_gene_state.tsv',sep='\t',index=False); return df


def build_paralog_copy_audit(results: List[Dict[str,Any]], ref_exons: List[RefExon], ref_cds: str,
                             outdir: Path, *, enabled: bool=True,
                             processed_span_ratio: float=2.0) -> Tuple[pd.DataFrame,pd.DataFrame]:
    """Classify competing miniprot loci as selected ortholog, processed-pseudogene-like, or copy/paralog candidates."""
    rows=[]; sums=[]; expected_exons=len(ref_exons); cds_len=max(1,len(ref_cds))
    if not enabled:
        return pd.DataFrame(),pd.DataFrame()
    for r in results:
        if r.get('status')!='ok': continue
        sp=str(r.get('species_key','')); acc=str(r.get('assembly_accession','')); mp=r.get('miniprot',{}) or {}; models=mp.get('models',[]) or []
        alt_clean=0; processed=0; nonprocessed=0
        for m in models:
            rank=_as_int(m.get('candidate_rank')); cov=_as_float(m.get('protein_coverage'),0); ident=_as_float(m.get('identity'),float('nan')); fs=_as_int(m.get('frameshift_count'),_as_int(m.get('gff_frameshift_count'),0)) or 0; st=_as_int(m.get('stop_codon_count'),_as_int(m.get('gff_stop_codon_count'),0)) or 0
            cstart=_as_int(m.get('candidate_start')); cend=_as_int(m.get('candidate_end')); span=(abs(cend-cstart)+1) if cstart is not None and cend is not None else None; ratio=(span/cds_len) if span else float('nan')
            clean=bool(cov>=0.80 and (not math.isfinite(ident) or ident>=0.65) and fs==0 and st==0)
            cls='SELECTED_ORTHOLOG_LOCUS' if rank==1 else 'WEAK_ALTERNATIVE_LOCUS'
            processed_like=bool(rank!=1 and clean and expected_exons>=2 and math.isfinite(ratio) and ratio<=float(processed_span_ratio))
            if rank!=1 and clean:
                alt_clean+=1
                if processed_like: cls='PROCESSED_PSEUDOGENE_LIKE'; processed+=1
                else: cls='PARALOG_OR_COPY_CANDIDATE'; nonprocessed+=1
            rows.append({'species_key':sp,'assembly_accession':acc,'candidate_rank':rank,'candidate_contig':m.get('contig',''),'candidate_start':cstart,'candidate_end':cend,'candidate_span':span,'span_to_cds_ratio':ratio,'protein_coverage':cov,'protein_identity':ident,'frameshift_count':fs,'stop_codon_count':st,'clean_intact_model':clean,'copy_class':cls,'processed_pseudogene_like':processed_like,'model_score':m.get('model_score'),'schema':COPY_AUDIT_SCHEMA_VERSION})
        processed_only=bool(alt_clean>0 and nonprocessed==0 and processed==alt_clean)
        sm={'species_key':sp,'assembly_accession':acc,'alternative_clean_copy_count':alt_clean,'processed_pseudogene_like_count':processed,'nonprocessed_copy_candidate_count':nonprocessed,'processed_only_alternative_intact':processed_only,'copy_conflict':bool(nonprocessed>0),'schema':COPY_AUDIT_SCHEMA_VERSION}
        sums.append(sm); r['copy_audit']=sm
    rdf=pd.DataFrame(rows); sdf=pd.DataFrame(sums); rdf.to_csv(outdir/'tables'/'paralog_copy_audit.tsv',sep='\t',index=False); sdf.to_csv(outdir/'tables'/'paralog_copy_summary.tsv',sep='\t',index=False); return rdf,sdf



def _global_protein_identity(a: str, b: str) -> float:
    """Conservative global amino-acid identity for local gene-family placement."""
    a = re.sub(r"[^A-Z]", "", str(a or "").upper().replace("*", ""))
    b = re.sub(r"[^A-Z]", "", str(b or "").upper().replace("*", ""))
    if not a or not b:
        return float("nan")
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -0.5
    try:
        aln = aligner.align(a, b)[0]
        coords = aln.coordinates
        matches = 0
        for k in range(coords.shape[1] - 1):
            a0, a1 = int(coords[0, k]), int(coords[0, k + 1])
            b0, b1 = int(coords[1, k]), int(coords[1, k + 1])
            if a1 > a0 and b1 > b0 and (a1 - a0) == (b1 - b0):
                matches += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
        return matches / max(len(a), len(b))
    except Exception:
        return float("nan")


def _reference_anchor_proteins(outdir: Path, limit: int = 8) -> Dict[str, str]:
    anchors = {}
    for i, meta in enumerate(_load_reference_manifest_rows(outdir, limit), 1):
        rdir = Path(str(meta.get("reference_directory", "") or ""))
        qfa = rdir / "coding_exons.fa"
        try:
            rex, cds = load_reference_exons(qfa)
            prot = str(Seq(cds[:len(cds) - (len(cds) % 3)]).translate()).rstrip("*")
        except Exception:
            prot = ""
        if len(prot) >= 30:
            sp = str(meta.get("taxname", meta.get("query_species", f"REF{i}")) or f"REF{i}")
            anchors[f"REF_{safe_name(sp)}_{i}"] = prot
    return anchors


def _write_gene_family_tree(seqmap: Dict[str, str], path: Path) -> bool:
    items = [(safe_name(k)[:60], v) for k, v in seqmap.items() if len(str(v or "")) >= 30]
    # Keep tree construction bounded for unusual high-copy families.
    items = items[:120]
    if len(items) < 3:
        return False
    names = []
    seqs = []
    used = set()
    for nm, seq in items:
        base = nm or "SEQ"; x = base; j = 2
        while x in used:
            x = f"{base[:50]}_{j}"; j += 1
        used.add(x); names.append(x); seqs.append(seq)
    matrix = []
    for i in range(len(names)):
        row = []
        for j in range(i + 1):
            if i == j:
                row.append(0.0)
            else:
                ident = _global_protein_identity(seqs[i], seqs[j])
                row.append(max(0.0, min(1.0, 1.0 - (ident if math.isfinite(ident) else 0.0))))
        matrix.append(row)
    try:
        dm = DistanceMatrix(names, matrix)
        tree = DistanceTreeConstructor().nj(dm)
        path.parent.mkdir(parents=True, exist_ok=True)
        Phylo.write(tree, str(path), "newick")
        return True
    except Exception as exc:
        logging.warning("Gene-family tree construction failed: %s", exc)
        return False


def build_gene_family_orthology_audit(results: List[Dict[str, Any]], outdir: Path,
                                      ref_cds: str, *, enabled: bool = True,
                                      min_selected_identity: float = 0.60,
                                      conflict_margin: float = 0.05,
                                      processed_span_ratio: float = 2.0) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Score selected/alternative loci against multiple ortholog protein anchors.

    This is a local gene-family safeguard rather than a full reconciled species/gene tree.  It is
    designed to resolve paralog-rich families by asking whether the selected genomic copy is at
    least as close to several independently selected ortholog anchors as competing intact copies.
    """
    tdir = outdir / "selection_and_timing" / "gene_family_orthology"
    tdir.mkdir(parents=True, exist_ok=True)
    if not enabled:
        pd.DataFrame([{"status":"SKIPPED","schema":GENE_FAMILY_SCHEMA_VERSION}]).to_csv(tdir/"status.tsv",sep="\t",index=False)
        return pd.DataFrame(), pd.DataFrame()
    anchors = _reference_anchor_proteins(outdir, 8)
    rows=[]; sums=[]; tree_seqs=dict(anchors)
    if len(anchors) < 2:
        pd.DataFrame([{"status":"INSUFFICIENT_REFERENCE_ANCHORS","anchor_count":len(anchors),"schema":GENE_FAMILY_SCHEMA_VERSION}]).to_csv(tdir/"status.tsv",sep="\t",index=False)
    for r in results:
        if r.get("status") != "ok":
            continue
        sp=str(r.get("species_key","")); acc=str(r.get("assembly_accession","")); mp=r.get("miniprot",{}) or {}
        models=mp.get("models",[]) or []
        scored=[]
        for m in models:
            prot=str(m.get("predicted_protein","") or "")
            rank=_as_int(m.get("candidate_rank"))
            cov=_as_float(m.get("protein_coverage"),0.0)
            span=None
            cs=_as_int(m.get("candidate_start")); ce=_as_int(m.get("candidate_end"))
            if cs is not None and ce is not None: span=abs(ce-cs)+1
            span_ratio=(span/max(1,len(ref_cds))) if span else float("nan")
            processed_like=bool(rank != 1 and cov >= 0.80 and math.isfinite(span_ratio) and span_ratio <= float(processed_span_ratio))
            ids=[_global_protein_identity(prot, ap) for ap in anchors.values()] if prot else []
            ids=[x for x in ids if math.isfinite(x)]
            med=statistics.median(ids) if ids else _as_float(m.get("identity"),float("nan"))
            clean=bool(cov>=0.70 and (_as_int(m.get("frameshift_count"),_as_int(m.get("gff_frameshift_count"),0)) or 0)==0 and (_as_int(m.get("stop_codon_count"),_as_int(m.get("gff_stop_codon_count"),0)) or 0)==0)
            rec={"species_key":sp,"assembly_accession":acc,"candidate_rank":rank,"protein_coverage":cov,
                 "median_identity_to_ortholog_anchors":med,"anchor_count":len(ids),"clean_model":clean,
                 "processed_pseudogene_like":processed_like,"candidate_contig":m.get("contig",""),
                 "candidate_start":cs,"candidate_end":ce,"schema":GENE_FAMILY_SCHEMA_VERSION}
            rows.append(rec); scored.append((m,rec))
            if prot:
                tree_seqs[f"{safe_name(sp)}_copy{rank or len(scored)}"] = prot
        selected=next((x for x in scored if x[1].get("candidate_rank")==1), None)
        alternatives=[x for x in scored if x[1].get("candidate_rank")!=1 and not truthy(x[1].get("processed_pseudogene_like"))]
        selected_id=_as_float(selected[1].get("median_identity_to_ortholog_anchors"),float("nan")) if selected else float("nan")
        alt_ids=[_as_float(x[1].get("median_identity_to_ortholog_anchors"),float("nan")) for x in alternatives if truthy(x[1].get("clean_model"))]
        alt_ids=[x for x in alt_ids if math.isfinite(x)]
        best_alt=max(alt_ids) if alt_ids else float("nan")
        selected_support=bool(selected and truthy(selected[1].get("clean_model")) and math.isfinite(selected_id) and selected_id>=float(min_selected_identity) and (not math.isfinite(best_alt) or selected_id+0.03>=best_alt))
        conflict=bool(math.isfinite(best_alt) and (not math.isfinite(selected_id) or best_alt >= selected_id + float(conflict_margin)))
        sm={"species_key":sp,"assembly_accession":acc,"status":"OK" if scored else "NO_MODELS",
            "reference_anchor_count":len(anchors),"selected_family_identity":selected_id,
            "best_nonprocessed_alternative_identity":best_alt,"gene_family_selected_support":selected_support,
            "gene_family_conflict":conflict,"scored_copy_count":len(scored),"schema":GENE_FAMILY_SCHEMA_VERSION}
        sums.append(sm); r["gene_family_orthology"]=sm
    rdf=pd.DataFrame(rows); sdf=pd.DataFrame(sums)
    rdf.to_csv(tdir/"copy_scores.tsv",sep="\t",index=False); sdf.to_csv(tdir/"species_summary.tsv",sep="\t",index=False)
    _write_gene_family_tree(tree_seqs, tdir/"local_copy_tree.nwk")
    pd.DataFrame([{"status":"COMPLETED" if len(anchors)>=2 else "LOW_REFERENCE_SUPPORT","anchor_count":len(anchors),"schema":GENE_FAMILY_SCHEMA_VERSION}]).to_csv(tdir/"status.tsv",sep="\t",index=False)
    return rdf,sdf


def _evidence_level(score: float) -> str:
    if not math.isfinite(score): return "UNAVAILABLE"
    if score >= 0.80: return "VERY_HIGH"
    if score >= 0.70: return "HIGH"
    if score >= 0.55: return "MODERATE"
    if score >= 0.40: return "LOW"
    return "UNRESOLVED"


def compute_species_confidence_scores(results: List[Dict[str,Any]], outdir: Path) -> pd.DataFrame:
    """Separate orthology, loss and intactness evidence scores (heuristic, not probabilities)."""
    (outdir / "tables").mkdir(parents=True, exist_ok=True)
    rows=[]
    for r in results:
        if r.get("status") != "ok": continue
        sp=str(r.get("species_key","")); mp=r.get("miniprot",{}) or {}; mr=r.get("multireference_projection",{}) or {}; wide=r.get("wide_locus_synteny",{}) or {}; chain=r.get("gene_chain_synteny",{}) or {}; fam=r.get("gene_family_orthology",{}) or {}; cp=r.get("copy_audit",{}) or {}; ann=r.get("annotation_audit",{}) or {}; iso=r.get("isoform_evidence",{}) or {}; ces=r.get("cesar2",{}) or {}; rf=r.get("toga_reading_frame",{}) or {}
        comps=[]
        def add(v,w,name):
            if v is not None and math.isfinite(float(v)): comps.append((float(v),float(w),name))
        add(1.0 if truthy(mp.get("selected_locus_supported")) else 0.0,0.18,"miniprot")
        add(_as_float(mr.get("same_primary_locus_fraction"),float("nan")),0.22,"multireference")
        add(_as_float(wide.get("wide_synteny_score"),float("nan")),0.20,"wide_synteny")
        add(_as_float(chain.get("gene_chain_synteny_score"),float("nan")),0.15,"exon_chain")
        famid=_as_float(fam.get("selected_family_identity"),float("nan")); add(famid,0.12,"gene_family_sequence")
        if truthy(fam.get("local_family_exact_gene_match",False)):
            add(1.0,0.13,"local_family_exact_gene")
        annconc=str(ann.get("selected_locus_annotation_concordance", ann.get("annotation_locus_concordance","")))
        if annconc: add(1.0 if annconc.startswith("CONCORDANT") else 0.0,0.10,"annotation")
        orth=(sum(v*w for v,w,_ in comps)/sum(w for _,w,_ in comps)) if comps else float("nan")
        penalties=0.0
        if truthy(mp.get("orthology_conflict")): penalties+=0.25
        local_exact=truthy(fam.get("local_family_exact_gene_match",False))
        family_hard=truthy(fam.get("local_family_hard_conflict",False)) or truthy(fam.get("gene_family_conflict",False))
        if truthy(cp.get("copy_conflict")) and not (local_exact and not family_hard): penalties+=0.20
        if str(mr.get("consensus",""))=="ORTHOLOGY_CONFLICT": penalties+=0.25
        if family_hard: penalties+=0.30
        if math.isfinite(orth): orth=max(0.0,min(1.0,orth-penalties))

        events=r.get("events",[]) or []
        active=[e for e in events if truthy(e.get("gene_disrupting")) and truthy(e.get("loss_support_event")) and not _event_has_causal_veto(e)]
        e4=sum(str(e.get("event_evidence_level",""))=="E4_REPLICATED" and truthy(e.get("replication_independence_verified")) for e in active)
        e3=sum(_event_evidence_rank(e.get("event_evidence_level"))>=3 for e in active)
        loss=min(1.0,0.45*min(1,e4)+0.22*min(2,e3)+0.18*truthy(rf.get("multi_exon_loss_criterion",False))+0.10*min(1,_as_int(ces.get("frameshift_exon_count"),0) or 0)+0.08*(str(mr.get("consensus",""))=="DISRUPTED_CONSENSUS"))
        intact=min(1.0,0.30*truthy(ann.get("annotation_can_veto_loss",False))+0.20*truthy(mp.get("selected_locus_supported",False))+0.18*(str(mr.get("consensus",""))=="INTACT_CONSENSUS")+0.15*(_as_int(iso.get("clean_intact_transcript_count"),0) or 0 > 0)+0.12*truthy(ces.get("all_parsed_exons_intact",False))+0.10*truthy(wide.get("wide_synteny_supported",False)))
        rec={"species_key":sp,"orthology_confidence_score":orth,"orthology_confidence":_evidence_level(orth),"loss_evidence_score":loss,"loss_evidence_level":_evidence_level(loss),"intact_evidence_score":intact,"intact_evidence_level":_evidence_level(intact),"orthology_component_count":len(comps),"orthology_penalty":penalties,"schema":ORTHOLOGY_CONFIDENCE_SCHEMA_VERSION}
        rows.append(rec); r["confidence_scores"]=rec
    df=pd.DataFrame(rows); df.to_csv(outdir/"tables"/"species_confidence_scores.tsv",sep="\t",index=False); return df




def _family_prefix(gene: str) -> str:
    """Conservative symbol-family prefix used only for local paralog discovery."""
    g = re.sub(r'[^A-Za-z0-9]', '', str(gene or '').upper())
    # ADH4 -> ADH; AADACL3 -> AADACL; AANAT remains AANAT.
    m = re.match(r'^([A-Z]{3,})(?:\d+)$', g)
    return m.group(1) if m else g


def _parse_local_family_context(gff_gz: Optional[Path], contig: str, start: int, end: int,
                                gene: str, flank: int = 1_000_000) -> Dict[str, Any]:
    """Return annotated local gene-family members and the symbol overlapping the selected locus."""
    if not gff_gz or not Path(gff_gz).exists():
        return {"status":"GFF_UNAVAILABLE", "family_members":[]}
    prefix = _family_prefix(gene)
    lo, hi = max(1, int(start)-int(flank)), int(end)+int(flank)
    genes=[]
    try:
        with gzip.open(gff_gz, 'rt', errors='replace') as fh:
            for line in fh:
                if not line or line.startswith('#'):
                    continue
                fs=line.rstrip('\n').split('\t')
                if len(fs)<9 or fs[0]!=str(contig) or fs[2] != 'gene':
                    continue
                gs, ge = _as_int(fs[3]), _as_int(fs[4])
                if gs is None or ge is None or ge < lo or gs > hi:
                    continue
                attrs=_parse_gff3_attrs(fs[8]); sym=_gff_gene_symbol(attrs)
                if not sym:
                    continue
                overlap = ge >= int(start) and gs <= int(end)
                fam = str(sym).upper().startswith(prefix) if len(prefix)>=3 else False
                genes.append({"symbol":sym,"start":gs,"end":ge,"strand":fs[6],"overlaps_selected":overlap,"family_like":fam,"id":attrs.get('ID','')})
    except Exception as exc:
        return {"status":"ERROR","reason":f"{type(exc).__name__}: {exc}","family_members":[]}
    fam=[x for x in genes if x['family_like']]
    overlapping=[x for x in genes if x['overlaps_selected']]
    exact=[x for x in overlapping if str(x['symbol']).upper()==str(gene).upper()]
    otherfam=[x for x in overlapping if x['family_like'] and str(x['symbol']).upper()!=str(gene).upper()]
    nearest_exact=None
    exact_all=[x for x in genes if str(x['symbol']).upper()==str(gene).upper()]
    if exact_all:
        nearest_exact=min(exact_all,key=lambda x:min(abs(int(x['start'])-int(end)),abs(int(x['end'])-int(start))))
    return {
        "status":"OK","family_prefix":prefix,"family_members":fam,"family_member_count":len(fam),
        "overlapping_gene_symbols":[x['symbol'] for x in overlapping],
        "selected_exact_gene_overlap":bool(exact),
        "selected_other_family_overlap":bool(otherfam),
        "selected_other_family_symbols":[x['symbol'] for x in otherfam],
        "nearest_exact_gene":nearest_exact or {},
    }


def _upgma_newick(labels: Sequence[str], distances: Dict[Tuple[str,str], float]) -> str:
    """Tiny dependency-free UPGMA writer used for local family similarity diagnostics."""
    labs=list(dict.fromkeys(map(str,labels)))
    if not labs:
        return ';'
    if len(labs)==1:
        return f"{safe_name(labs[0])};"
    clusters={x:{'members':[x],'newick':safe_name(x),'height':0.0} for x in labs}
    def cdist(a,b):
        vals=[]
        for x in clusters[a]['members']:
            for y in clusters[b]['members']:
                key=tuple(sorted((x,y)))
                vals.append(float(distances.get(key,1.0)))
        return statistics.mean(vals) if vals else 1.0
    n=0
    while len(clusters)>1:
        keys=list(clusters)
        a,b=min(((a,b) for i,a in enumerate(keys) for b in keys[i+1:]), key=lambda ab: cdist(*ab))
        d=max(0.0,cdist(a,b)); h=d/2.0
        ca,cb=clusters[a],clusters[b]
        la=max(0.0,h-ca['height']); lb=max(0.0,h-cb['height'])
        nw=f"({ca['newick']}:{la:.5f},{cb['newick']}:{lb:.5f})"
        mem=ca['members']+cb['members']; del clusters[a]; del clusters[b]
        n+=1; clusters[f'_C{n}']={'members':mem,'newick':nw,'height':h}
    return next(iter(clusters.values()))['newick']+';'


def build_local_family_orthology_audit(results: List[Dict[str,Any]], panel: pd.DataFrame, gene: str,
                                        datasets_exe: Optional[str], cache_root: Path, outdir: Path,
                                        *, flank: int = 1_000_000, enabled: bool = True) -> pd.DataFrame:
    """Resolve paralog-rich loci using local family annotation and candidate-locus placement.

    This is not a replacement for whole-genome chain orthology.  It is a targeted local family
    audit: selected/competing miniprot loci are assigned to annotated family members within ±flank,
    and a small similarity tree is written when annotated family proteins are available.
    """
    tdir=outdir/'selection_and_timing'/'gene_family_orthology'; tdir.mkdir(parents=True,exist_ok=True)
    rows=[]
    if not enabled:
        pd.DataFrame().to_csv(tdir/'family_orthology.tsv',sep='\t',index=False); return pd.DataFrame()
    for r in results:
        if r.get('status')!='ok':
            continue
        sp=str(r.get('species_key','')); acc=str(r.get('assembly_accession','')); loc=r.get('locus',{}) or {}
        if not loc.get('contig'):
            continue
        gff=_cached_assembly_gff3(acc,datasets_exe,cache_root) if datasets_exe else None
        ctx=_parse_local_family_context(gff,str(loc.get('contig')),int(loc.get('start',1)),int(loc.get('end',1)),gene,flank)
        mp=r.get('miniprot',{}) or {}; models=mp.get('models',[]) or []
        fam=ctx.get('family_members',[]) or []
        assignments=[]
        for m in models:
            cs,ce=_as_int(m.get('candidate_start')),_as_int(m.get('candidate_end'))
            sym=''; dist=None
            if cs is not None and ce is not None and fam:
                ov=[g for g in fam if int(g['end'])>=min(cs,ce) and int(g['start'])<=max(cs,ce)]
                if ov:
                    sym=str(ov[0]['symbol']); dist=0
                else:
                    near=min(fam,key=lambda g:min(abs(int(g['start'])-max(cs,ce)),abs(int(g['end'])-min(cs,ce))))
                    dist=min(abs(int(near['start'])-max(cs,ce)),abs(int(near['end'])-min(cs,ce)))
                    if dist<=50_000:
                        sym=str(near['symbol'])
            assignments.append({'rank':_as_int(m.get('candidate_rank')),'symbol':sym,'distance_to_gene':dist,'model_score':m.get('model_score'),'identity':m.get('identity',m.get('protein_identity')),'coverage':m.get('protein_coverage')})
        selected=next((x for x in assignments if x.get('rank')==1),{})
        selected_symbol=str(selected.get('symbol',''))
        exact_selected=bool(selected_symbol and selected_symbol.upper()==str(gene).upper()) or truthy(ctx.get('selected_exact_gene_overlap'))
        wrong_family_selected=bool((selected_symbol and selected_symbol.upper()!=str(gene).upper() and selected_symbol.upper().startswith(_family_prefix(gene))) or truthy(ctx.get('selected_other_family_overlap')))
        exact_alt=any(x.get('rank')!=1 and str(x.get('symbol','')).upper()==str(gene).upper() for x in assignments)
        family_conflict=bool(wrong_family_selected and exact_alt)
        # Lightweight family similarity tree from the miniprot candidate similarities to the reference protein.
        labels=['REFERENCE_'+str(gene)]
        dists={}
        for x in assignments:
            if x.get('rank') is None:
                continue
            lab=f"cand{x['rank']}_{x.get('symbol') or 'unannotated'}"
            labels.append(lab)
            ident=_as_float(x.get('identity'),float('nan'))
            if not math.isfinite(ident):
                ident=min(1.0,max(0.0,_as_float(x.get('coverage'),0.0)))
            dists[tuple(sorted((labels[0],lab)))]=max(0.0,1.0-ident)
        for i,a in enumerate(labels[1:]):
            for b in labels[1+i:]:
                dists.setdefault(tuple(sorted((a,b))),1.0)
        tree=_upgma_newick(labels,dists)
        sdir=tdir/safe_name(sp); sdir.mkdir(parents=True,exist_ok=True)
        (sdir/'local_family_similarity_tree.nwk').write_text(tree+'\n')
        info={
            'status':ctx.get('status'),'schema':FAMILY_ORTHOLOGY_SCHEMA_VERSION,'species_key':sp,'assembly_accession':acc,
            'family_prefix':ctx.get('family_prefix',_family_prefix(gene)),'family_member_count':ctx.get('family_member_count',0),
            'family_symbols':';'.join(str(x.get('symbol','')) for x in fam),
            'selected_candidate_annotated_symbol':selected_symbol,'selected_exact_gene_match':exact_selected,
            'selected_wrong_family_member':wrong_family_selected,'alternative_exact_gene_candidate':exact_alt,
            'hard_family_conflict':family_conflict,'tree_file':str((sdir/'local_family_similarity_tree.nwk').relative_to(outdir)),
            'candidate_assignments':assignments,
        }
        r['family_orthology']=info
        gf=dict(r.get('gene_family_orthology',{}) or {})
        gf.update({
            'local_family_status':info.get('status'),
            'local_family_prefix':info.get('family_prefix'),
            'local_family_member_count':info.get('family_member_count'),
            'local_family_symbols':info.get('family_symbols'),
            'local_family_selected_symbol':selected_symbol,
            'local_family_exact_gene_match':exact_selected,
            'local_family_wrong_gene_match':wrong_family_selected,
            'local_family_alternative_exact_gene':exact_alt,
            'local_family_hard_conflict':family_conflict,
            'local_family_tree_file':info.get('tree_file'),
        })
        # Exact annotated placement of the selected locus is strong local evidence; an alternative
        # candidate annotated as the exact requested gene while the selected locus maps to another
        # family member is a hard paralog conflict.
        gf['gene_family_selected_support'] = bool(truthy(gf.get('gene_family_selected_support')) or exact_selected)
        gf['gene_family_conflict'] = bool(truthy(gf.get('gene_family_conflict')) or family_conflict)
        r['gene_family_orthology']=gf
        rows.append({k:v for k,v in info.items() if k!='candidate_assignments'} | {'candidate_assignments_json':json.dumps(assignments,default=str)})
    df=pd.DataFrame(rows); df.to_csv(tdir/'family_orthology.tsv',sep='\t',index=False); return df




def _cesar_fallback_exon_coords(outdir: Path, accession: str, exon: RefExon, locus: Dict[str,Any], strand: str) -> Tuple[Optional[int],Optional[int],str]:
    """Recover exon coordinates from persisted BLAST HSPs when analysis.json lacks them."""
    adir=outdir/'assemblies'/safe_name(accession)
    candidates=[adir/'primary_sensitive_blast.tsv.gz', adir/'blast.tsv.gz']
    for bp in candidates:
        if not bp.exists():
            continue
        try:
            df=load_blast(bp)
            x=df[(df.qseqid.astype(str)==str(exon.exon)) & (df.sseqid.astype(str)==str(locus.get('contig',''))) & (df.strand.astype(str)==str(strand))]
            if not x.empty:
                return int(x.gmin.min()), int(x.gmax.max()), str(bp)
        except Exception:
            continue
    return None,None,''




def compute_toga_style_reading_frame_metrics(results: List[Dict[str, Any]], ref_exons: List[RefExon],
                                              ref_cds: str, outdir: Path,
                                              *, central_fraction: float = 0.80,
                                              lost_max_intact_frame: float = 0.60,
                                              sense_lost_threshold: float = 0.35,
                                              sense_ul_threshold: float = 0.50) -> pd.DataFrame:
    """Compute TOGA-style transcript damage metrics from final adjudicated genomic events.

    This does not pretend to reproduce TOGA's chain/CESAR internals. It implements the published
    decision structure: focus on the central CDS, require multiple independent GIMs in multiple
    exons for LOST, and separately detect extensive frame-preserving deletion by sense-codon fraction.
    """
    nnt=len(ref_cds); ncod=nnt//3
    terminal=(1.0-float(central_fraction))/2.0
    cstart=max(1,int(math.floor(nnt*terminal))+1)
    cend=min(nnt,int(math.ceil(nnt*(1.0-terminal))))
    exon_len={ex.index:ex.length for ex in ref_exons}
    total_exons=max(1,len(ref_exons))
    min_loss_exons = 1 if total_exons==1 else (max(2, int(math.ceil(0.20*total_exons))) if total_exons>10 else 2)
    rows=[]
    for r in results:
        if r.get("status")!="ok": continue
        sp=str(r.get("species_key","")); events=r.get("events",[]) or []
        # Effective GIMs require final causal support and no gene-level/CESAR/ancestral/close-relative veto.
        gims=[]
        for e in events:
            if not truthy(e.get("gene_disrupting")): continue
            if _event_has_causal_veto(e) or truthy(e.get("gene_level_loss_veto")) or truthy(e.get("cesar2_loss_veto")): continue
            rank=_event_evidence_rank(e.get("event_evidence_level"))
            if not truthy(e.get("loss_support_event")) or rank<3: continue
            pos=_event_cds_position(e)
            if pos is None: continue
            e2=dict(e); e2["_cds_pos_int"]=pos
            gims.append(e2)
        central_gims=[e for e in gims if cstart<=int(e["_cds_pos_int"])<=cend]
        direct_gim_exons=sorted({int(_as_int(e.get("exon_index")) or -1) for e in central_gims if _as_int(e.get("exon_index")) is not None})
        cesar = r.get("cesar2", {}) or {}
        cesar_fs_exons = sorted({int(x) for x in (cesar.get("frameshift_exons", []) or []) if _as_int(x) is not None})
        central_exon_ids = {ex.index for ex in ref_exons if ex.cds_end >= cstart and ex.cds_start <= cend}
        cesar_central_fs_exons = sorted(set(cesar_fs_exons) & central_exon_ids)
        gim_exons=sorted(set(direct_gim_exons) | set(cesar_central_fs_exons))
        # Mark codons affected by persistent frame offsets and terminal stops. CESAR2-only
        # frameshift exons are conservatively treated as damaged across the exon until a direct
        # genomic event resolves the exact frame transition.
        damaged=[False]*ncod
        for ei in cesar_central_fs_exons:
            ex=next((x for x in ref_exons if x.index==ei),None)
            if ex:
                for ci in range((ex.cds_start-1)//3, min(ncod,(ex.cds_end+2)//3)):
                    if cstart<=ci*3+2<=cend:
                        damaged[ci]=True
        fs=[]; stops=[]
        for e in central_gims:
            et=str(e.get("event_type","")); p=int(e["_cds_pos_int"])
            if "frameshift" in et and et!="frameshift_induced_stop":
                d=_as_int(e.get("frame_delta"))
                if d is None:
                    L=_as_int(e.get("length"),1) or 1
                    d = L if "insertion" in et else -L
                fs.append((p,int(d)))
            elif et in {"premature_stop","start_lost","stop_lost"}:
                stops.append(p)
            elif et=="probable_exon_deletion":
                ei=_as_int(e.get("exon_index")); ex=next((x for x in ref_exons if x.index==ei),None)
                if ex:
                    for ci in range((ex.cds_start-1)//3, min(ncod,(ex.cds_end+2)//3)):
                        damaged[ci]=True
            elif et.startswith("potential_splice_") or et.startswith("splice_"):
                ei=_as_int(e.get("exon_index")); ex=next((x for x in ref_exons if x.index==ei),None)
                if ex:
                    for ci in range((ex.cds_start-1)//3, min(ncod,(ex.cds_end+2)//3)):
                        damaged[ci]=True
        fs.sort(); offset=0; j=0
        for ci in range(ncod):
            nt=ci*3+1
            while j<len(fs) and fs[j][0]<=nt:
                offset=(offset+fs[j][1])%3; j+=1
            if offset!=0: damaged[ci]=True
        if stops:
            first=min(stops)
            for ci in range(max(0,(first-1)//3),ncod): damaged[ci]=True
        # Reference-coordinate projection gives an independent measure of callable/sense codons.
        # TOGA is deliberately conservative when distinguishing UL from L: assembly-missing codons
        # are assumed to be sense codons rather than counted as deleted. We mirror that behavior and
        # only count sequence as absent for the loss fraction when an independently supported deletion
        # event maps to that reference-coordinate interval.
        proj=str(r.get("target_cds_reference_projection","") or "").upper()
        confirmed_deleted=[False]*ncod
        for e in events:
            if _event_has_causal_veto(e) or truthy(e.get("gene_level_loss_veto")) or truthy(e.get("cesar2_loss_veto")):
                continue
            rank=_event_evidence_rank(e.get("event_evidence_level"))
            et=str(e.get("event_type", ""))
            if rank < 3:
                continue
            if et=="probable_exon_deletion":
                ei=_as_int(e.get("exon_index")); ex=next((x for x in ref_exons if x.index==ei),None)
                if ex:
                    for ci in range((ex.cds_start-1)//3, min(ncod,(ex.cds_end+2)//3)):
                        confirmed_deleted[ci]=True
            elif "deletion" in et:
                pos=_event_cds_position(e); L=_as_int(e.get("length"),0) or 0
                if pos and L>0:
                    a=max(0,(int(pos)-1)//3); b=min(ncod,(int(pos)+int(L)-2)//3+1)
                    for ci in range(a,b): confirmed_deleted[ci]=True

        observed_sense=callable_codons=0
        conservative_loss_sense=0
        central_observed_sense=central_callable=central_loss_sense=0
        for ci in range(ncod):
            cod=proj[ci*3:ci*3+3] if len(proj)>=ci*3+3 else ""
            is_call=bool(len(cod)==3 and all(b in DNA for b in cod))
            is_sense=False
            if is_call:
                callable_codons+=1
                try: is_sense=str(Seq(cod).translate())!="*"
                except Exception: is_sense=False
                observed_sense+=int(is_sense)
            # Missing/unresolved assembly sequence is treated as potentially sense for LOSS/UL
            # discrimination. A validated deletion is not.
            loss_sense = False if confirmed_deleted[ci] else (is_sense if is_call else True)
            conservative_loss_sense += int(loss_sense)
            mid=ci*3+2
            if cstart<=mid<=cend:
                central_callable+=int(is_call)
                central_observed_sense+=int(is_sense)
                central_loss_sense+=int(loss_sense)
        central_codons=max(1,sum(1 for ci in range(ncod) if cstart<=ci*3+2<=cend))
        intact_frame_fraction=1.0 - (sum(1 for ci in range(ncod) if damaged[ci] and cstart<=ci*3+2<=cend)/central_codons)
        observed_sense_fraction=observed_sense/max(1,ncod)
        sense_fraction=conservative_loss_sense/max(1,ncod)
        central_sense_fraction=central_observed_sense/max(1,central_callable) if central_callable else 0.0
        central_loss_sense_fraction=central_loss_sense/max(1,central_codons)
        central_callable_fraction=central_callable/max(1,central_codons)
        # TOGA-like mutation-count / exon-distribution criterion.
        large_exon_exception=False
        if total_exons>1:
            for ei in gim_exons:
                direct_n=sum(1 for e in central_gims if _as_int(e.get("exon_index"))==ei)
                cesar_n=1 if ei in cesar_central_fs_exons else 0
                if exon_len.get(ei,0)/max(1,nnt)>=0.40 and (direct_n+cesar_n)>=2:
                    large_exon_exception=True
        combined_gim_signal_count = len(central_gims) + len([x for x in cesar_central_fs_exons if x not in direct_gim_exons])
        multi_exon_loss = bool(
            (total_exons==1 and combined_gim_signal_count>=2) or
            (total_exons>1 and ((len(gim_exons)>=min_loss_exons and combined_gim_signal_count>=2) or large_exon_exception))
        )
        class_hint="NO_DIRECT_GIM"
        if sense_fraction<float(sense_lost_threshold):
            class_hint="L_EXTENSIVE_DELETION"
        elif multi_exon_loss and intact_frame_fraction<=float(lost_max_intact_frame):
            class_hint="L_MULTI_EXON_GIM"
        elif combined_gim_signal_count or sense_fraction<float(sense_ul_threshold):
            class_hint="UL"
        elif central_callable_fraction>=0.80 and central_sense_fraction>=0.95 and intact_frame_fraction>=0.95:
            class_hint="INTACT_READING_FRAME"
        info={
            "status":"OK","schema":READING_FRAME_SCHEMA_VERSION,
            "central_fraction":float(central_fraction),"central_cds_start":cstart,"central_cds_end":cend,
            "central_gim_count":len(central_gims),"central_direct_gim_exon_count":len(direct_gim_exons),
            "cesar2_central_frameshift_exon_count":len(cesar_central_fs_exons),"cesar2_central_frameshift_exons":cesar_central_fs_exons,
            "combined_gim_signal_count":combined_gim_signal_count,"central_gim_exon_count":len(gim_exons),"central_gim_exons":gim_exons,
            "minimum_loss_exon_count":min_loss_exons,"multi_exon_loss_criterion":multi_exon_loss,
            "large_exon_exception":large_exon_exception,"intact_reading_frame_fraction":intact_frame_fraction,
            "sense_codon_fraction":sense_fraction,"observed_sense_codon_fraction":observed_sense_fraction,
            "central_sense_codon_fraction":central_sense_fraction,"central_loss_sense_codon_fraction":central_loss_sense_fraction,
            "callable_codon_fraction":callable_codons/max(1,ncod),"central_callable_codon_fraction":central_callable_fraction,
            "confirmed_deleted_codon_count":sum(confirmed_deleted),"class_hint":class_hint,
        }
        r["toga_reading_frame"]=info
        rows.append({"species_key":sp,"assembly_accession":r.get("assembly_accession"),**info})
    df=pd.DataFrame(rows)
    if not df.empty:
        (outdir/"tables").mkdir(parents=True,exist_ok=True)
        df.to_csv(outdir/"tables"/"toga_style_reading_frame.tsv",sep="\t",index=False)
    return df


# -----------------------------------------------------------------------------
# One assembly
# -----------------------------------------------------------------------------

def analyze_assembly(row: Dict[str, str], args_dict: Dict[str, Any], ref_serialized: List[Dict[str,Any]], ref_cds: str,
                     genome_map: Dict[str,str]) -> Dict[str, Any]:
    args = argparse.Namespace(**args_dict)
    ref_exons = [RefExon(**x) for x in ref_serialized]
    accession = row["Assembly Accession"]
    organism = row["Organism Name"]
    species = row.get("Species Key") or species_key(organism)
    adir = Path(args.outdir) / "assemblies" / safe_name(accession)
    adir.mkdir(parents=True, exist_ok=True)
    analysis_json = adir / "analysis.json"
    if args.resume and analysis_json.exists() and analysis_json.stat().st_size > 100:
        try:
            with open(analysis_json) as f:
                previous = json.load(f)
            previous_status = previous.get("status", "")
            previous_schema = previous.get("analysis_schema_version", "")
            if previous_status in {"ok", "no_blast_hit", "no_primary_reference_hit"} and previous_schema == ANALYSIS_SCHEMA_VERSION:
                return previous
            logging.info("Retrying %s because existing analysis.json has status=%s schema=%s (need %s)",
                         accession, previous_status or "<missing>", previous_schema or "<legacy>", ANALYSIS_SCHEMA_VERSION)
        except Exception as e:
            logging.warning("Could not reuse existing analysis.json for %s (%s); re-running assembly",
                            accession, e)

    result: Dict[str, Any] = {
        "pipeline_version": VERSION,
        "analysis_schema_version": ANALYSIS_SCHEMA_VERSION,
        "gene": getattr(args, "gene", ""),
        "target_taxon": getattr(args, "taxon", ""),
        "assembly_accession": accession,
        "assembly_name": row.get("Assembly Name", ""),
        "organism_name": organism,
        "species_key": species,
        "organism_taxid": row.get("Organism TaxID", ""),
        "assembly_level": row.get("Assembly Level", ""),
        "assembly_release_date": row.get("Assembly Release Date", ""),
        "assembly_qc_score": row.get("Assembly QC Score", ""),
        "status": "started",
        "error": "",
        "query_mode": "primary",
        "rescue_locus_hint": {},
        "locus": {},
        "locus_candidates": [],
        "exons": [],
        "events": [],
        "all_variants": [],
        "miniprot": {},
        "event_adjudication": {},
    }
    downloaded_here = False
    try:
        if accession in genome_map:
            genome = Path(genome_map[accession])
            if not genome.exists():
                raise FileNotFoundError(f"Genome map path does not exist: {genome}")
            if str(genome).lower().endswith(".gz"):
                raise ValueError("Local --genome-map FASTA must be uncompressed for BLAST/SeqIO random access")
        else:
            ensure_disk_headroom(Path(args.outdir), _as_int(row.get("Total Sequence Length")),
                                 getattr(args, "min_free_space_gb", 5.0))
            genome = download_genome(
                accession, Path(args.outdir) / "cache" / "genomes", args.datasets_exe,
                retries=args.download_retries, backoff=args.download_backoff,
                ftp_fallback=not args.no_ftp_fallback,
            )
            downloaded_here = True
        result["genome_fasta"] = str(genome)

        primary_blast = adir / "blast.tsv.gz"
        run_blast(Path(args.exons), genome, primary_blast, args.blastn_exe,
                  args.blast_threads, args.force_blast)
        blast = load_blast(primary_blast)
        candidates = locus_candidates(blast, ref_exons, args.max_locus_gap)
        expected = max(1, len(ref_exons))

        # Species-specific NCBI annotation is a locus hint, never a source of mutation coordinates.
        # It is particularly important for paralogous gene families (e.g. ADH clusters).
        annotation_hint = None
        aq_text = str(getattr(args, "species_annotation_query", "") or "").strip()
        aq = Path(aq_text) if aq_text else None
        if aq is not None and aq.exists() and aq.is_file() and aq.stat().st_size > 0:
            try:
                annotation_hint = rescue_locus_hint(
                    aq, genome, adir / "annotation_locus_blast.tsv.gz", args.blastn_exe,
                    args.blast_threads, args.max_locus_gap, args.force_blast
                )
                if annotation_hint:
                    result["annotation_locus_hint"] = annotation_hint
                    candidates = prioritize_candidates_with_rescue(
                        candidates, annotation_hint, min(getattr(args, "rescue_locus_flank", 500_000), 250_000)
                    )
            except Exception as e:
                result["annotation_locus_hint_error"] = f"{type(e).__name__}: {e}"

        weak = (not candidates or
                candidates[0].get("exon_count", 0) < max(1, int(math.ceil(expected * getattr(args, "rescue_trigger_exon_fraction", 0.40)))) or
                candidates[0].get("coverage_sum", 0.0) / expected < getattr(args, "rescue_trigger_coverage", 0.45))

        hint = annotation_hint
        blast_used = blast
        if weak and getattr(args, "discovery_queries", ""):
            dq = Path(args.discovery_queries)
            if dq.exists() and dq.stat().st_size > 0:
                try:
                    panel_hint = rescue_locus_hint(
                        dq, genome, adir / "rescue_panel_blast.tsv.gz", args.blastn_exe,
                        args.blast_threads, args.max_locus_gap, args.force_blast)
                    if panel_hint:
                        result["rescue_locus_hint"] = panel_hint
                    if hint is None:
                        hint = panel_hint
                    # Always re-search with the primary coordinate reference at higher sensitivity.
                    # Secondary orthologs may identify the neighborhood, but never define event coordinates.
                    sensitive_path = adir / "primary_sensitive_blast.tsv.gz"
                    run_blast_sensitive(Path(args.exons), genome, sensitive_path,
                                        args.blastn_exe, args.blast_threads, args.force_blast)
                    sensitive = load_blast(sensitive_path)
                    scands = locus_candidates(sensitive, ref_exons, args.max_locus_gap)
                    scands = prioritize_candidates_with_rescue(scands, hint,
                                                               getattr(args, "rescue_locus_flank", 500_000))
                    if scands:
                        # Prefer the rescue-consistent candidate. If there is no hint, prefer the
                        # sensitive result only when its standard locus score is stronger.
                        if hint or not candidates or scands[0].get("score", 0) > candidates[0].get("score", 0):
                            candidates = scands
                            blast_used = sensitive
                            result["query_mode"] = "multi_reference_rescue_then_primary_sensitive"
                except Exception as e:
                    logging.warning("Rescue-query stage failed for %s: %s", accession, e)
                    result["rescue_error"] = f"{type(e).__name__}: {e}"

        result["locus_candidates"] = [
            {k:v for k,v in c.items() if k != "indices"}
            for c in candidates[:args.keep_locus_candidates]
        ]
        if not candidates:
            result["status"] = "no_primary_reference_hit"
            reason = "No primary-reference coding exon BLAST hit passed the search settings."
            if hint:
                reason += " Close-ortholog rescue queries found a candidate locus, but the primary reference could not be recovered sufficiently for coordinate-consistent disruption calling."
            reason += " This is not by itself evidence of gene loss."
            result["events"] = [{
                "event_type": "gene_unresolved_no_hit", "exon":"", "exon_index":None,
                "confidence":"LOW", "gene_disrupting":False, "reason": reason,
            }]
            with open(analysis_json,"w") as f:
                json.dump(result,f,indent=2,default=str)
            if downloaded_here and not getattr(args, "keep_genomes", False):
                shutil.rmtree(Path(args.outdir)/"cache"/"genomes"/safe_name(accession), ignore_errors=True)
            return result

        best = candidates[0]
        best_df = blast_used.loc[best["indices"]].copy()
        locus = {k:v for k,v in best.items() if k != "indices"}
        locus["expected_exon_count"] = len(ref_exons)
        locus["query_mode"] = result["query_mode"]
        if annotation_hint:
            ahs, ahe = int(annotation_hint.get("start", 0)), int(annotation_hint.get("end", 0))
            annotation_overlap = (
                locus.get("contig") == annotation_hint.get("contig") and
                locus.get("strand") == annotation_hint.get("strand") and
                int(locus.get("end", 0)) >= ahs - 250_000 and
                int(locus.get("start", 0)) <= ahe + 250_000
            )
            locus["annotation_locus_concordant"] = bool(annotation_overlap)
            if not annotation_overlap:
                result["orthology_warning"] = (
                    "primary-reference locus does not overlap the species-specific annotated gene locus; "
                    "possible paralog/transcript mismatch"
                )
        if hint:
            locus["rescue_reference_panel_id"] = hint.get("reference_panel_id", "")
            locus["rescue_contig"] = hint.get("contig", "")
            locus["rescue_start"] = hint.get("start")
            locus["rescue_end"] = hint.get("end")
        result["locus"] = locus

        idx = SeqIO.index(str(genome), "fasta")
        try:
            locus_seq = get_seq(idx, best["contig"], max(1,best["start"]-args.locus_flank),
                                best["end"]+args.locus_flank, "+")
            locus_ns = n_stats(locus_seq)
            locus.update({f"locus_{k}":v for k,v in locus_ns.items()})

            exon_results: Dict[int, Dict[str, Any]] = {}
            for exon in ref_exons:
                hsps = best_df[best_df.qseqid == exon.exon].copy()
                ex = merge_exon_calls(exon, hsps, idx, best["contig"], best["strand"],
                                      args.large_indel_threshold)
                score, grade = exon_confidence(ex, best, len(ref_exons))
                ex["confidence_score"] = score
                ex["confidence"] = grade
                ex["splice"] = splice_motifs(ex, exon, idx, best["contig"], best["strand"], len(ref_exons))
                if ex["genomic_min"] is not None:
                    local = get_seq(idx, best["contig"], ex["genomic_min"]-args.exon_n_flank,
                                    ex["genomic_max"]+args.exon_n_flank, "+")
                    ex["genomic_n_context"] = n_stats(local)
                else:
                    ex["genomic_n_context"] = n_stats("")
                exon_results[exon.index] = ex

            events, allvars = call_events(ref_exons, ref_cds, exon_results, idx,
                                          best["contig"], best["strand"], locus_ns)

            # v3.8 independent protein-to-genome validation. BLAST discovers candidate loci;
            # miniprot then competes the top candidate regions with splice/frameshift-aware
            # protein alignment. This provides an orthology/locus check independent of BLAST
            # gap placement without repeatedly indexing whole mammalian genomes per gene.
            ref_protein_fa = adir / "reference_protein.fa"
            ref_protein = str(Seq(ref_cds).translate()).rstrip("*")
            ref_protein_fa.write_text(f">{safe_name(getattr(args, 'gene', 'gene'))}_reference_protein\n{ref_protein}\n")
            miniprot_info = run_miniprot_candidate_models(
                genome, idx, candidates, ref_protein_fa, adir / "miniprot",
                getattr(args, "miniprot_exe", None), threads=max(1, int(getattr(args, "miniprot_threads", 2))),
                flank=int(getattr(args, "miniprot_locus_flank", 100000)),
                max_candidates=int(getattr(args, "keep_locus_candidates", 5)),
                max_intron=int(getattr(args, "miniprot_max_intron", 500000)),
            )
            gene_chain = assess_gene_chain_synteny(ref_exons, exon_results, locus, miniprot_info,
                                                    max_intron=int(getattr(args, "miniprot_max_intron", 500000)))
            miniprot_info["gene_chain_synteny"] = gene_chain
            result["gene_chain_synteny"] = gene_chain
            result["miniprot"] = miniprot_info
            if truthy(miniprot_info.get("orthology_conflict")) or truthy(miniprot_info.get("orthology_ambiguous")) or not truthy(gene_chain.get("gene_chain_synteny_supported", False)):
                old_warn = str(result.get("orthology_warning", "") or "")
                mp_warn = ("miniprot/exon-chain locus validation indicates a competing/paralogous or incoherent locus"
                           if not truthy(gene_chain.get("gene_chain_synteny_supported", False)) else
                           "miniprot candidate-locus competition indicates a competing/paralogous locus")
                result["orthology_warning"] = (old_warn + "; " if old_warn else "") + mp_warn

            events = adjudicate_assembly_events(
                ref_exons, ref_cds, exon_results, events, idx, best["contig"], best["strand"], miniprot_info,
                local_flank=int(getattr(args, "event_local_flank", 80)),
                local_min_identity=float(getattr(args, "event_local_min_identity", 0.80)),
                terminal_fraction=float(getattr(args, "event_terminal_fraction", 0.10)),
            )
            events = add_compensating_frameshift_damage(events, len(ref_cds))
            result["event_adjudication"] = {
                "schema": EVENT_ADJUDICATION_SCHEMA,
                "e3_validated": sum(_event_evidence_rank(e.get("event_evidence_level")) >= 3 for e in events),
                "loss_support_events": sum(truthy(e.get("loss_support_event")) for e in events),
                "e0_noise": sum(str(e.get("event_evidence_level")) == "E0_NOISE" for e in events),
                "miniprot_status": miniprot_info.get("status", "NOT_RUN"),
            }

            # Persist two CDS reconstructions needed by the cetacean timing layer.
            # raw_target_cds retains supported insertions and omits explicit deletions.
            # reference_projection is exactly reference-length, ignores insertions and
            # represents deletions/unresolved positions as N.  The latter provides a
            # deterministic frame-corrected coordinate system for codon alignment.
            raw_target_cds, raw_target_map = build_target_cds(ref_exons, exon_results)
            projection_parts = []
            for rex in ref_exons:
                ex = exon_results[rex.index]
                for base, kind in zip(ex["projected"], ex["projected_kind"]):
                    projection_parts.append(base if kind == "base" and base in DNA else "N")
            reference_projection = "".join(projection_parts)
            result["target_cds_raw"] = raw_target_cds
            result["target_cds_reference_projection"] = reference_projection
            result["target_cds_raw_reference_map"] = raw_target_map
            (adir / "target_cds_raw.fa").write_text(
                f">{safe_name(species)}|{accession}|raw_reconstructed_CDS\n{raw_target_cds}\n"
            )
            (adir / "target_cds_reference_projection.fa").write_text(
                f">{safe_name(species)}|{accession}|reference_coordinate_projection\n{reference_projection}\n"
            )

            ex_out = []
            for exon in ref_exons:
                ex = exon_results[exon.index]
                keep = {k:v for k,v in ex.items()
                        if k not in {"best_calls", "projected", "projected_kind", "primary_hsps"}}
                ex_out.append(keep)
            result["exons"] = ex_out
            result["events"] = events
            result["all_variants"] = allvars
            result["status"] = "ok"
        finally:
            idx.close()

        with open(analysis_json, "w") as f:
            json.dump(result, f, indent=2, default=str)

        if downloaded_here and not getattr(args, "keep_genomes", False):
            shutil.rmtree(Path(args.outdir)/"cache"/"genomes"/safe_name(accession), ignore_errors=True)
        return result
    except Exception as e:
        if logging.getLogger().isEnabledFor(logging.DEBUG):
            logging.exception("Assembly %s failed", accession)
        else:
            logging.error("Assembly %s failed: %s: %s", accession, type(e).__name__, e)
        result["status"] = "error"
        result["error"] = f"{type(e).__name__}: {e}"
        with open(analysis_json, "w") as f:
            json.dump(result, f, indent=2, default=str)
        # Failed downloads are intentionally retained to make --resume and diagnosis possible.
        return result


# -----------------------------------------------------------------------------
# Repeat annotation
# -----------------------------------------------------------------------------

def collect_insertions(results: List[Dict[str,Any]], min_len: int = 6) -> pd.DataFrame:
    rows=[]
    for r in results:
        for e in r.get("events",[]):
            if "insertion" not in e.get("event_type",""):
                continue
            seq = e.get("sequence","") or ""
            length = int(e.get("length",len(seq)) or 0)
            if length < min_len or not seq:
                continue
            rid = "INS_" + md5_text("|".join([r["assembly_accession"], str(e.get("exon_index")), str(e.get("exon_pos")), seq]))[:16]
            rows.append({
                "repeat_id": rid,
                "assembly_accession": r["assembly_accession"],
                "organism_name": r["organism_name"],
                "species_key": r["species_key"],
                "exon": e.get("exon"),
                "exon_index": e.get("exon_index"),
                "exon_pos": e.get("exon_pos"),
                "cds_pos": e.get("cds_pos"),
                "length": length,
                "sequence": seq,
                "event_type": e.get("event_type"),
                "confidence": e.get("confidence"),
            })
    return pd.DataFrame(rows)


def simple_repeat_features(seq: str) -> Dict[str,Any]:
    s = seq.upper()
    if not s:
        return {"gc_fraction":float("nan"),"entropy":float("nan"),"best_tandem_period":None,"best_tandem_match":0.0}
    gc=(s.count("G")+s.count("C"))/len(s)
    counts=Counter(c for c in s if c in DNA)
    total=sum(counts.values())
    entropy=0.0
    if total:
        for n in counts.values():
            p=n/total; entropy -= p*math.log2(p)
    best_p=None; best_match=0.0
    for p in range(1,min(21,max(2,len(s)//2+1))):
        comps=sum(1 for i in range(p,len(s)) if s[i] == s[i-p])
        denom=max(1,len(s)-p)
        m=comps/denom
        if m>best_match:
            best_match=m; best_p=p
    return {"gc_fraction":gc,"entropy":entropy,"best_tandem_period":best_p,"best_tandem_match":best_match}


def run_repeatmasker(insertions: pd.DataFrame, outdir: Path, threads: int,
                     repeatmasker_exe: Optional[str]) -> pd.DataFrame:
    if insertions.empty:
        return insertions.copy()
    d=outdir/"repeats"; d.mkdir(parents=True,exist_ok=True)
    fa=d/"insertions.fa"
    with open(fa,"w") as f:
        for _,r in insertions.iterrows():
            f.write(f">{r.repeat_id}\n{r.sequence}\n")

    ann = {rid:{"repeat_name":"","repeat_class_family":"","repeat_divergence":float("nan"),"repeat_coverage":0.0,"repeat_method":"simple"}
           for rid in insertions.repeat_id}

    if repeatmasker_exe:
        cmd=[repeatmasker_exe,"-species","mammal","-pa",str(max(1,threads)),"-dir",str(d),str(fa)]
        try:
            run_cmd(cmd)
            out=Path(str(fa)+".out")
            if not out.exists():
                out=d/(fa.name+".out")
            if out.exists():
                fragments=defaultdict(list)
                with open(out,errors="replace") as f:
                    for line in f:
                        if not line.strip() or line.lstrip().startswith(("SW","score")):
                            continue
                        parts=line.split()
                        if len(parts) < 11 or not re.match(r"^\d",parts[0]):
                            continue
                        try:
                            div=float(parts[1]); qname=parts[4]; qstart=int(parts[5]); qend=int(parts[6])
                            if parts[8] == "C":
                                rname=parts[9]; rclass=parts[10]
                            else:
                                rname=parts[8]; rclass=parts[9]
                        except Exception:
                            continue
                        fragments[qname].append((qstart,qend,rname,rclass,div))
                lens=dict(zip(insertions.repeat_id,insertions.length))
                for rid,fr in fragments.items():
                    if rid not in ann: continue
                    cov=union_coverage([(a,b) for a,b,*_ in fr],lens[rid])/lens[rid]
                    best=max(fr,key=lambda x:x[1]-x[0]+1)
                    ann[rid]={"repeat_name":best[2],"repeat_class_family":best[3],
                              "repeat_divergence":mean_or_nan(x[4] for x in fr),
                              "repeat_coverage":cov,"repeat_method":"RepeatMasker"}
        except Exception as e:
            logging.warning("RepeatMasker failed; retaining sequence-composition fallback: %s", e)

    rows=[]
    for _,r in insertions.iterrows():
        dct=r.to_dict()
        dct.update(simple_repeat_features(r.sequence))
        dct.update(ann[r.repeat_id])
        if not dct["repeat_name"]:
            # conservative fallback labels only sequence architecture, not TE family
            if dct["best_tandem_match"] >= 0.80 and dct["best_tandem_period"] and dct["best_tandem_period"] <= 20:
                dct["repeat_name"]="tandem-repeat-like"
                dct["repeat_class_family"]="simple/tandem"
            elif dct["entropy"] < 1.2:
                dct["repeat_name"]="low-complexity-like"
                dct["repeat_class_family"]="low_complexity"
        rows.append(dct)
    return pd.DataFrame(rows)


# -----------------------------------------------------------------------------
# Aggregation
# -----------------------------------------------------------------------------

def flatten_results(results: List[Dict[str,Any]]) -> Tuple[pd.DataFrame,pd.DataFrame,pd.DataFrame,pd.DataFrame]:
    locus_rows=[]; exon_rows=[]; event_rows=[]; variant_rows=[]
    for r in results:
        base={
            "assembly_accession":r.get("assembly_accession"),
            "assembly_name":r.get("assembly_name"),
            "organism_name":r.get("organism_name"),
            "species_key":r.get("species_key"),
            "assembly_level":r.get("assembly_level"),
            "status":r.get("status"),
        }
        lr={**base, **{k:v for k,v in r.get("locus",{}).items() if not isinstance(v,(dict,list))}, "error":r.get("error","")}
        locus_rows.append(lr)
        for ex in r.get("exons",[]):
            row={**base}
            for k,v in ex.items():
                if k in {"substitutions","deletion_blocks","insertions","missing_blocks"}: continue
                if isinstance(v,dict):
                    for k2,v2 in v.items(): row[f"{k}_{k2}"]=v2
                elif not isinstance(v,list): row[k]=v
            exon_rows.append(row)
        for i,e in enumerate(r.get("events",[]),1):
            event_rows.append({**base,"assembly_event_id":f"{r.get('assembly_accession')}:E{i}",**e})
        for i,v in enumerate(r.get("all_variants",[]),1):
            variant_rows.append({**base,"assembly_variant_id":f"{r.get('assembly_accession')}:V{i}",**v})
    return pd.DataFrame(locus_rows),pd.DataFrame(exon_rows),pd.DataFrame(event_rows),pd.DataFrame(variant_rows)


def species_exon_summary(exon_df: pd.DataFrame) -> pd.DataFrame:
    if exon_df.empty: return pd.DataFrame()
    rows=[]
    for (sp,ei,exon),g in exon_df.groupby(["species_key","exon_index","exon"],dropna=False):
        good=g[g.status=="ok"]
        rows.append({
            "species_key":sp,"exon_index":ei,"exon":exon,
            "assemblies_total":g.assembly_accession.nunique(),
            "assemblies_ok":good.assembly_accession.nunique(),
            "coverage_median":median_or_nan(good.coverage),
            "coverage_max":max(good.coverage) if len(good) else float("nan"),
            "callable_fraction_median":median_or_nan(good.callable_fraction),
            "identity_median":median_or_nan(good.identity),
            "n_aligned_fraction_median":median_or_nan(good.n_aligned_fraction),
            "confidence_score_median":median_or_nan(good.confidence_score),
            "high_conf_assemblies":int((good.confidence=="HIGH").sum()) if len(good) else 0,
            "medium_or_high_assemblies":int(good.confidence.isin(["HIGH","MEDIUM"]).sum()) if len(good) else 0,
        })
    return pd.DataFrame(rows)


def event_signature(row: pd.Series) -> str:
    et=str(row.get("event_type", ""))
    exon=int(row.get("exon_index") or 0) if not pd.isna(row.get("exon_index")) else 0
    pos=row.get("exon_pos")
    pos=int(pos) if pos is not None and not pd.isna(pos) else 0
    if et in {"premature_stop","frameshift_induced_stop"}:
        cod=row.get("reference_codon")
        cod=int(cod) if cod is not None and not pd.isna(cod) else int(row.get("target_codon") or 0)
        return f"{et}|ex{exon}|codon{cod}"
    if "insertion" in et or "deletion" in et:
        ln=row.get("length"); ln=int(ln) if ln is not None and not pd.isna(ln) else 0
        # Reference exon position anchors homologous indels. For insertions, sequence identity
        # is also required; equal-length gaps at the same alignment anchor are not necessarily
        # the same biological mutation.
        if "insertion" in et:
            sm = str(row.get("sequence_md5", "") or "")
            if not sm:
                seq = str(row.get("sequence", "") or "")
                sm = md5_text(seq) if seq else "noseq"
            return f"{et}|ex{exon}|pos{pos}|len{ln}|seq{sm[:12]}"
        return f"{et}|ex{exon}|pos{pos}|len{ln}"
    if et in {"probable_exon_deletion","exon_unresolved"}:
        return f"{et}|ex{exon}"
    if et.startswith("potential_splice_"):
        return f"{et}|ex{exon}|{row.get('motif','')}"
    if et in {"start_lost","stop_lost"}:
        return et
    return f"{et}|ex{exon}|pos{pos}"


def aggregate_species_events(event_df: pd.DataFrame, exon_df: pd.DataFrame) -> pd.DataFrame:
    if event_df.empty: return pd.DataFrame()
    e=event_df.copy()
    e["event_key"]=e.apply(event_signature,axis=1)
    rows=[]
    for (sp,key),g in e.groupby(["species_key","event_key"],dropna=False):
        # determine callable assemblies from exon confidence where possible
        exi=g.exon_index.dropna().iloc[0] if g.exon_index.notna().any() else None
        if exi is not None and not exon_df.empty:
            exi_int = int(float(exi))
            eg=exon_df[(exon_df.species_key==sp)&(pd.to_numeric(exon_df["exon_index"], errors="coerce")==exi_int)]
            callable_acc=set(eg[eg.confidence.isin(["HIGH","MEDIUM"])].assembly_accession)
        else:
            callable_acc=set(exon_df[exon_df.species_key==sp].assembly_accession) if not exon_df.empty else set()
        support_acc=set(g[g.confidence.isin(["HIGH","MEDIUM"])].assembly_accession)
        support_all=set(g.assembly_accession)
        callable_n=len(callable_acc)
        support_n=len(support_acc)
        support_fraction=support_n/callable_n if callable_n else float("nan")
        # Prefer the strongest independently adjudicated observation, then legacy confidence.
        gg=g.copy()
        gg["_evrank"] = gg.get("event_evidence_level", pd.Series([""]*len(gg), index=gg.index)).map(EVENT_EVIDENCE_ORDER).fillna(-1)
        gg["_cfrank"] = gg["confidence"].map({"HIGH":3,"MEDIUM":2,"LOW":1,"UNRESOLVED":0}).fillna(-1)
        representative=gg.sort_values(["_evrank","_cfrank"],ascending=False).iloc[0]
        if support_n >= 2 and callable_n and support_fraction >= 0.6:
            conf="HIGH"
        elif support_n >= 1 and (not callable_n or support_fraction >= 0.5):
            conf="MEDIUM"
        else:
            conf="LOW"
        rows.append({
            "species_key":sp,"event_key":key,"event_type":representative.event_type,
            "exon":representative.get("exon"),"exon_index":representative.get("exon_index"),
            "exon_pos":representative.get("exon_pos"),"cds_pos":representative.get("cds_pos"),
            "reference_codon":representative.get("reference_codon"),
            "length":representative.get("length"),"motif":representative.get("motif"),
            "sequence_md5":representative.get("sequence_md5", ""),
            "gene_disrupting":truthy(representative.get("gene_disrupting",False)),
            "evidence_class":representative.get("evidence_class", ""),
            "validation_status":representative.get("validation_status", ""),
            "local_indel_validated":truthy(representative.get("local_indel_validated", False)),
            "local_left_flank_identity":representative.get("local_left_flank_identity"),
            "local_right_flank_identity":representative.get("local_right_flank_identity"),
            "local_observed_delta":representative.get("local_observed_delta"),
            "local_expected_delta":representative.get("local_expected_delta"),
            "event_evidence_level":representative.get("event_evidence_level", ""),
            "loss_support_event":truthy(representative.get("loss_support_event", False)),
            "event_adjudication_reason":representative.get("event_adjudication_reason", ""),
            "ancestral_polarization":representative.get("ancestral_polarization", ""),
            "local_realign_validated":truthy(representative.get("local_realign_validated", False)),
            "local_realign_identity_min":representative.get("local_realign_identity_min"),
            "miniprot_frameshift_support":truthy(representative.get("miniprot_frameshift_support", False)),
            "miniprot_selected_locus_supported":truthy(representative.get("miniprot_selected_locus_supported", False)),
            "central_cds_event":truthy(representative.get("central_cds_event", False)),
            "normalized_event_key":representative.get("normalized_event_key", key),
            "supporting_assemblies":len(support_all),"medium_high_supporting_assemblies":support_n,
            "callable_assemblies":callable_n,"support_fraction":support_fraction,
            "species_event_confidence":conf,
            "support_accessions":";".join(sorted(support_acc)),
        })
    return pd.DataFrame(rows)


# -----------------------------------------------------------------------------
# Phylogenetic inference
# -----------------------------------------------------------------------------

def clade_label(clade) -> str:
    if clade.name:
        return str(clade.name)
    tips=[t.name for t in clade.get_terminals()]
    if len(tips)==1:return tips[0]
    return f"MRCA[{len(tips)}]: {tips[0]} .. {tips[-1]}"


def assign_parents(tree) -> Tuple[Dict[int,Any],Dict[int,int]]:
    parents={id(tree.root):None}; depth={id(tree.root):0}
    for cl in tree.find_clades(order="preorder"):
        for child in cl.clades:
            parents[id(child)]=cl; depth[id(child)]=depth[id(cl)]+1
    return parents,depth


def fitch_event(tree, states: Dict[str,Optional[int]]) -> Dict[str,Any]:
    sets={}
    score=0
    for cl in tree.find_clades(order="postorder"):
        if cl.is_terminal():
            st=states.get(cl.name,None)
            sets[id(cl)]={0,1} if st is None else {int(st)}
        else:
            childsets=[sets[id(c)] for c in cl.clades]
            inter=set.intersection(*childsets) if childsets else {0,1}
            if inter:
                sets[id(cl)]=inter
            else:
                sets[id(cl)]=set.union(*childsets)
                score += 1
    # Root intact when equally parsimonious.
    assigned={id(tree.root): (0 if 0 in sets[id(tree.root)] else 1)}
    origins=[]; reversions=[]
    parents,depth=assign_parents(tree)
    for cl in tree.find_clades(order="preorder"):
        if cl is tree.root: continue
        p=parents[id(cl)]
        pst=assigned[id(p)]
        sset=sets[id(cl)]
        st=pst if pst in sset else (0 if 0 in sset else 1)
        assigned[id(cl)]=st
        if pst==0 and st==1:
            origins.append({"node":clade_label(cl),"depth":depth[id(cl)],"n_descendants":len(cl.get_terminals()),
                            "descendants":[t.name for t in cl.get_terminals()]})
        elif pst==1 and st==0:
            reversions.append({"node":clade_label(cl),"depth":depth[id(cl)],"n_descendants":len(cl.get_terminals()),
                               "descendants":[t.name for t in cl.get_terminals()]})
    return {"parsimony_score":score,"origins":origins,"reversions":reversions}


def phylogenetic_summary(species_events: pd.DataFrame, species_exons: pd.DataFrame,
                         tree_path: Path) -> pd.DataFrame:
    if species_events.empty or not tree_path.exists(): return pd.DataFrame()
    tree=Phylo.read(str(tree_path),"newick")
    tips={t.name for t in tree.get_terminals()}
    rows=[]
    for key,g in species_events.groupby("event_key"):
        rep=g.iloc[0]
        exi=rep.get("exon_index")
        states={sp:None for sp in tips}
        if truthy(rep.get("gene_disrupting", False)) and "event_evidence_level" in g.columns and (g["event_evidence_level"].astype(str).str.len() > 0).any():
            positives=set(g[_validated_loss_support_mask(g)].species_key) & tips
        else:
            positives=set(g[g.species_event_confidence.isin(["HIGH","MEDIUM"])].species_key) & tips
        for sp in positives: states[sp]=1
        # High/medium exon recovery provides evidence of absence if the event is not called.
        if exi is not None and not pd.isna(exi) and not species_exons.empty:
            exi_int = int(float(exi))
            sg=species_exons[pd.to_numeric(species_exons["exon_index"], errors="coerce")==exi_int]
            for _,r in sg.iterrows():
                sp=r.species_key
                if sp not in tips or sp in positives: continue
                if (r.medium_or_high_assemblies or 0) >= 1 and (r.coverage_max or 0) >= 0.75:
                    states[sp]=0
        else:
            for sp in tips-positives: states[sp]=0
        inf=fitch_event(tree,states)
        # MRCA summary for all positive tips
        mrca=""; mrca_fraction=float("nan"); outside_pos=0
        if positives:
            m=tree.common_ancestor(list(positives)) if len(positives)>1 else next(t for t in tree.get_terminals() if t.name in positives)
            mrca=clade_label(m)
            desc={t.name for t in m.get_terminals()}
            callable_desc=[sp for sp in desc if states.get(sp) is not None]
            mrca_fraction=sum(states.get(sp)==1 for sp in callable_desc)/len(callable_desc) if callable_desc else float("nan")
            outside_pos=sum(states.get(sp)==1 for sp in tips-desc)
        rows.append({
            "event_key":key,"event_type":rep.event_type,"exon":rep.get("exon"),"exon_index":exi,
            "positive_species":len(positives),"positive_species_list":";".join(sorted(positives)),
            "mrca":mrca,"mrca_callable_support_fraction":mrca_fraction,"positive_species_outside_mrca":outside_pos,
            "parsimony_score":inf["parsimony_score"],
            "inferred_origins":" | ".join(x["node"] for x in inf["origins"]),
            "origin_details":json.dumps(inf["origins"],sort_keys=True),
            "inferred_reversions":" | ".join(x["node"] for x in inf["reversions"]),
            "chronology_note":"Relative phylogenetic chronology only; no absolute age inferred without a dated tree.",
        })
    return pd.DataFrame(rows).sort_values(["positive_species","event_key"],ascending=[False,True])


def annotate_repeat_event_keys(repeat_df: pd.DataFrame) -> pd.DataFrame:
    if repeat_df.empty: return repeat_df
    r=repeat_df.copy()
    def key(x):
        fam=x.get("repeat_class_family") or x.get("repeat_name") or "unclassified"
        # ±10 nt anchor tolerance approximated by 20-nt bins for split-HSP placement jitter.
        pos=int(x.get("exon_pos") or 0)
        bucket=int(round(pos/20)*20)
        return f"repeat_insertion|ex{int(x.exon_index)}|pos~{bucket}|{fam}"
    r["repeat_event_key"]=r.apply(key,axis=1)
    return r


def aggregate_species_repeats(repeat_df: pd.DataFrame, species_exons: pd.DataFrame) -> pd.DataFrame:
    if repeat_df.empty:
        return pd.DataFrame()
    rows=[]
    for (sp,key),g in repeat_df.groupby(["species_key","repeat_event_key"]):
        exi=int(float(g.exon_index.iloc[0]))
        eg=species_exons[(species_exons.species_key==sp)&(pd.to_numeric(species_exons["exon_index"],errors="coerce")==exi)] if not species_exons.empty else pd.DataFrame()
        callable_n=int(eg.medium_or_high_assemblies.iloc[0]) if len(eg) and not pd.isna(eg.medium_or_high_assemblies.iloc[0]) else 0
        support_acc=set(g.assembly_accession)
        support_n=len(support_acc)
        sf=support_n/callable_n if callable_n else float("nan")
        if support_n>=2 and callable_n and sf>=0.6:
            conf="HIGH"
        elif support_n>=1 and (not callable_n or sf>=0.5):
            conf="MEDIUM"
        else:
            conf="LOW"
        fam=g.repeat_class_family.replace("",pd.NA).dropna() if "repeat_class_family" in g.columns else pd.Series(dtype=object)
        rn=g.repeat_name.replace("",pd.NA).dropna() if "repeat_name" in g.columns else pd.Series(dtype=object)
        rows.append({
            "species_key":sp,"repeat_event_key":key,"exon_index":exi,
            "exon_pos_median":median_or_nan(g.exon_pos),"length_median":median_or_nan(g.length),
            "repeat_class_family":fam.mode().iloc[0] if len(fam) else "unclassified",
            "repeat_name":rn.mode().iloc[0] if len(rn) else "unclassified",
            "supporting_assemblies":support_n,"callable_assemblies":callable_n,
            "support_fraction":sf,"species_repeat_confidence":conf,
            "support_accessions":";".join(sorted(support_acc)),
        })
    return pd.DataFrame(rows)


def repeat_phylogeny(species_repeat_df: pd.DataFrame, species_exons: pd.DataFrame, tree_path: Path) -> pd.DataFrame:
    if species_repeat_df.empty or not tree_path.exists(): return pd.DataFrame()
    tree=Phylo.read(str(tree_path),"newick"); tips={t.name for t in tree.get_terminals()}
    rows=[]
    for key,g in species_repeat_df.groupby("repeat_event_key"):
        positives=set(g[g.species_repeat_confidence.isin(["HIGH","MEDIUM"])].species_key)&tips
        exi=int(float(g.exon_index.iloc[0]))
        states={sp:None for sp in tips}
        for sp in positives: states[sp]=1
        eg=species_exons[pd.to_numeric(species_exons["exon_index"], errors="coerce")==int(float(exi))] if not species_exons.empty else pd.DataFrame()
        for _,r in eg.iterrows():
            sp=r.species_key
            if sp in tips and sp not in positives and (r.medium_or_high_assemblies or 0)>=1 and (r.coverage_max or 0)>=0.75:
                states[sp]=0
        inf=fitch_event(tree,states)
        rows.append({
            "repeat_event_key":key,"exon_index":exi,
            "repeat_class_family":g.repeat_class_family.replace("",pd.NA).dropna().mode().iloc[0] if g.repeat_class_family.replace("",pd.NA).dropna().size else "unclassified",
            "repeat_name":g.repeat_name.replace("",pd.NA).dropna().mode().iloc[0] if g.repeat_name.replace("",pd.NA).dropna().size else "unclassified",
            "positive_species":len(positives),"positive_species_list":";".join(sorted(positives)),
            "parsimony_score":inf["parsimony_score"],
            "inferred_origins":" | ".join(x["node"] for x in inf["origins"]),
            "origin_details":json.dumps(inf["origins"],sort_keys=True),
            "chronology_note":"Relative phylogenetic chronology inferred from presence/absence; RepeatMasker divergence is reported separately when available.",
        })
    return pd.DataFrame(rows).sort_values(["positive_species","repeat_event_key"],ascending=[False,True])


# -----------------------------------------------------------------------------
# HTML report and SVG tree
# -----------------------------------------------------------------------------

def _validated_loss_support_mask(df: pd.DataFrame) -> pd.Series:
    """Return the events allowed to color/report a species as disrupted.

    v3.9 reports adjudicated E3/E4 loss-support lesions, not raw medium/high BLAST-gap
    candidates. Legacy results without adjudication columns retain the old fallback.
    """
    if df is None or df.empty:
        return pd.Series([], dtype=bool)
    if "event_evidence_level" in df.columns and "loss_support_event" in df.columns:
        levels = df["event_evidence_level"].astype(str)
        if (levels.str.len() > 0).any():
            ranks = levels.map(EVENT_EVIDENCE_ORDER).fillna(-1)
            loss = df["loss_support_event"].map(truthy)
            return (ranks >= 3) & loss
    return (df.get("gene_disrupting", False) == True) & df.get("species_event_confidence", pd.Series(["LOW"]*len(df), index=df.index)).isin(["HIGH","MEDIUM"])


def status_counts(species_events: pd.DataFrame) -> Dict[str,int]:
    if species_events.empty: return {}
    d=defaultdict(int)
    for sp,g in species_events.groupby("species_key"):
        d[sp]=int(_validated_loss_support_mask(g).sum())
    return dict(d)


def tree_svg(tree_path: Path, species_events: pd.DataFrame, species_exons: pd.DataFrame) -> str:
    if not tree_path.exists(): return "<p>Tree unavailable.</p>"
    tree=Phylo.read(str(tree_path),"newick")
    tips=tree.get_terminals(); y={id(t):30+i*22 for i,t in enumerate(tips)}
    depth={id(tree.root):0}
    for cl in tree.find_clades(order="preorder"):
        for c in cl.clades: depth[id(c)]=depth[id(cl)]+1
    def calc_y(cl):
        if cl.is_terminal(): return y[id(cl)]
        vals=[calc_y(c) for c in cl.clades]; y[id(cl)]=sum(vals)/len(vals); return y[id(cl)]
    calc_y(tree.root)
    maxd=max(depth.values()) if depth else 1
    xscale=150; x0=20
    counts=status_counts(species_events)
    cov={}
    if not species_exons.empty:
        for sp,g in species_exons.groupby("species_key"):
            cov[sp]=mean_or_nan(g.coverage_max)
    lines=[]; texts=[]
    for cl in tree.find_clades(order="preorder"):
        x=x0+depth[id(cl)]*xscale; yy=y[id(cl)]
        if cl.clades:
            cys=[y[id(c)] for c in cl.clades]
            lines.append(f'<line x1="{x}" y1="{min(cys):.1f}" x2="{x}" y2="{max(cys):.1f}" class="branch"/>')
            for c in cl.clades:
                cx=x0+depth[id(c)]*xscale; cy=y[id(c)]
                lines.append(f'<line x1="{x}" y1="{cy:.1f}" x2="{cx}" y2="{cy:.1f}" class="branch"/>')
            if cl.name:
                texts.append(f'<text x="{x+3}" y="{yy-3:.1f}" class="internal">{html.escape(str(cl.name))}</text>')
        else:
            sp=cl.name; n=counts.get(sp,0); c=cov.get(sp,float("nan"))
            cls="disrupted" if n else ("uncertain" if pd.isna(c) or c<0.75 else "intact")
            label=html.escape(sp)
            texts.append(f'<a href="#species-{anchor_id(sp)}"><circle cx="{x+4}" cy="{yy:.1f}" r="5" class="{cls}"><title>{label}; disruptions={n}; mean max exon recovery={c:.3f}</title></circle><text x="{x+14}" y="{yy+4:.1f}" class="tip">{label}</text></a>')
    width=x0+(maxd+1)*xscale+340; height=50+len(tips)*22
    return f'''<div class="tree-scroll"><svg class="tree" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
    {''.join(lines)}{''.join(texts)}</svg></div>'''


def fmt_pct(x) -> str:
    try:
        if pd.isna(x): return "NA"
        return f"{100*float(x):.1f}%"
    except Exception:return "NA"


def html_table(df: pd.DataFrame, cols: List[str], max_rows: Optional[int]=None, id_:str="") -> str:
    if df is None or df.empty: return "<p>No records.</p>"
    d=df[cols].copy() if set(cols).issubset(df.columns) else df.copy()
    if max_rows: d=d.head(max_rows)
    out=[f'<table id="{id_}"><thead><tr>']
    out += [f'<th>{html.escape(str(c))}</th>' for c in d.columns]
    out.append('</tr></thead><tbody>')
    for _,r in d.iterrows():
        out.append('<tr>')
        for c,v in r.items():
            if isinstance(v,float) and pd.isna(v): s=""
            elif isinstance(v,float): s=f"{v:.4g}"
            else:s=str(v)
            out.append(f'<td>{html.escape(s)}</td>')
        out.append('</tr>')
    out.append('</tbody></table>')
    return ''.join(out)


def exon_boxes(sp: str, g: pd.DataFrame, sev: pd.DataFrame, n_exons: int) -> str:
    boxes=[]
    for i in range(1, n_exons + 1):
        x = g[pd.to_numeric(g["exon_index"], errors="coerce") == i] if (g is not None and not g.empty and "exon_index" in g.columns) else pd.DataFrame()
        if len(x):
            r=x.iloc[0]; cov=float(r.coverage_max) if not pd.isna(r.coverage_max) else 0.0
            conf=int(r.medium_or_high_assemblies or 0)
        else: cov=0.0; conf=0
        events = sev[pd.to_numeric(sev["exon_index"], errors="coerce") == i] if (sev is not None and not sev.empty and "exon_index" in sev.columns) else pd.DataFrame()
        ndis=int(_validated_loss_support_mask(events).sum()) if len(events) else 0
        cls="exon-bad" if ndis else ("exon-low" if cov<0.75 else "exon-good")
        boxes.append(f'<div class="exonbox {cls}"><b>Exon {i}</b><span>{fmt_pct(cov)} recovered</span><span>{conf} callable assemblies</span><span>{ndis} disruption(s)</span></div>')
    return '<div class="exonrow">'+''.join(boxes)+'</div>'


def write_html_report(outdir: Path, targets: pd.DataFrame, locus_df: pd.DataFrame, exon_df: pd.DataFrame,
                      event_df: pd.DataFrame, species_exons: pd.DataFrame, species_events: pd.DataFrame,
                      phylo_df: pd.DataFrame, repeats: pd.DataFrame, repeat_phylo_df: pd.DataFrame,
                      tree_path: Path, ref_exons: List[RefExon], ref_cds: str,
                      run_meta: Optional[Dict[str, Any]] = None) -> Path:
    run_meta = run_meta or {}
    gene = str(run_meta.get("gene", "gene"))
    taxon = str(run_meta.get("taxon_name") or run_meta.get("taxon") or "target taxon")
    primary = run_meta.get("primary_reference", {}) or {}
    primary_species = str(primary.get("taxname") or primary.get("query_species") or "automatically selected reference")
    primary_tx = str(primary.get("transcript_accession") or "")
    report=outdir/"report.html"
    species=sorted(set(targets["Species Key"]))
    failed=int((locus_df.status!="ok").sum()) if not locus_df.empty else len(targets)
    disruptive=species_events[_validated_loss_support_mask(species_events)] if not species_events.empty else pd.DataFrame()
    shared=phylo_df[phylo_df.positive_species>=2] if not phylo_df.empty else pd.DataFrame()
    tree=tree_svg(tree_path,species_events,species_exons)
    generated=time.strftime("%Y-%m-%d %H:%M:%S")

    css='''
    body{font-family:Arial,Helvetica,sans-serif;margin:0;color:#18202a;background:#f5f7fa}header{background:#162332;color:white;padding:24px 34px;position:sticky;top:0;z-index:5}header h1{margin:0 0 5px 0;font-size:24px}main{max-width:1500px;margin:auto;padding:25px}.card{background:white;border:1px solid #dce2e8;border-radius:10px;padding:18px;margin:14px 0;box-shadow:0 1px 3px #0001}.metrics{display:flex;gap:12px;flex-wrap:wrap}.metric{background:#eef3f7;padding:12px 16px;border-radius:8px;min-width:150px}.metric b{display:block;font-size:22px}.toc a{margin-right:16px}table{border-collapse:collapse;width:100%;font-size:12px;margin:10px 0}th,td{border:1px solid #dfe4ea;padding:6px;vertical-align:top}th{background:#edf2f6;position:sticky;top:78px}.warn{background:#fff4d6;border-left:4px solid #d89400;padding:10px}.good{background:#e8f6ed}.bad{background:#fdeaea}.tree-scroll{overflow:auto;max-height:900px;border:1px solid #ddd;background:white}.branch{stroke:#657180;stroke-width:1}.tip{font-size:11px;fill:#111}.internal{font-size:9px;fill:#52606d}.intact{fill:#2f855a}.disrupted{fill:#c53030}.uncertain{fill:#b7791f}.exonrow{display:flex;gap:8px;flex-wrap:wrap}.exonbox{width:145px;padding:10px;border-radius:7px;border:1px solid #ccd3db}.exonbox span{display:block;font-size:11px;margin-top:3px}.exon-good{background:#e9f7ef}.exon-low{background:#fff5d9}.exon-bad{background:#fdecec}.species h3{margin-bottom:6px}details{margin:8px 0}code{background:#eef1f4;padding:2px 4px}.small{font-size:11px;color:#52606d}.pill{display:inline-block;padding:2px 7px;border-radius:12px;background:#e8edf2;margin:1px 3px;font-size:11px}a{color:#245b8a;text-decoration:none}a:hover{text-decoration:underline}
    '''
    parts=[f'''<!doctype html><html><head><meta charset="utf-8"><title>{html.escape(gene)} {html.escape(taxon)} comparative genomics</title><style>{css}</style></head><body>
    <header><h1>{html.escape(gene)} comparative genomics across {html.escape(taxon)}</h1><div>Primary reference: {html.escape(primary_species)} {html.escape(primary_tx)}; generated {html.escape(generated)}</div></header><main>
    <div class="card toc"><b>Navigation:</b> <a href="#overview">Overview</a><a href="#tree">Phylogeny</a><a href="#shared">Shared disruptions</a><a href="#repeats">Repeat insertions</a><a href="#species">Per-species reports</a><a href="#methods">Methods / confidence</a></div>
    <section id="overview" class="card"><h2>Overview</h2>
    <div class="metrics"><div class="metric"><b>{len(targets)}</b>assembly targets</div><div class="metric"><b>{len(species)}</b>species/labels</div><div class="metric"><b>{len(ref_exons)}</b>coding exons</div><div class="metric"><b>{len(ref_cds)}</b>reference CDS nt</div><div class="metric"><b>{failed}</b>assemblies not fully analyzed</div><div class="metric"><b>{len(disruptive)}</b>validated loss-support species-event calls</div></div>
    <p class="warn"><b>Interpretation:</b> failure to recover an exon is not automatically a deletion. The pipeline calls a probable exon deletion only when flanking exons support the same locus and the intervening genomic interval is assembled with low N-content. Otherwise it reports the exon as unresolved.</p>
    <p>All assembly-level data are retained. Species-level calls summarize agreement across independent assemblies. Hybrids may be analyzed but are excluded from ordinary bifurcating phylogenetic inference unless represented in the supplied tree.</p>
    <p><b>Reference strategy:</b> disruptive-event coordinates are always defined by one QC-passed primary transcript. Additional phylogenetically close orthologs are used only to rescue locus discovery, after which the primary reference is re-searched at higher sensitivity. This avoids mixing exon coordinates among isoforms or species.</p>
    <p><b>Storage strategy:</b> genome ZIP packages are removed after validation, successful downloaded genomes are removed after analysis unless <code>--keep-genomes</code> is used, and raw BLAST tables are gzip-compressed.</p>
    <p><b>Machine-readable data:</b> <a href="tables/assembly_locus_summary.tsv">loci</a> · <a href="tables/assembly_exon_metrics.tsv">exon metrics</a> · <a href="tables/assembly_events.tsv">assembly events</a> · <a href="tables/assembly_all_variants.tsv">all variants</a> · <a href="tables/species_events.tsv">species events</a> · <a href="tables/phylogenetic_event_summary.tsv">phylogenetic events</a> · <a href="tables/repeat_insertions.tsv">repeat insertions</a> · <a href="tables/species_repeat_summary.tsv">species repeat consensus</a></p></section>''']

    parts.append(f'<section id="tree" class="card"><h2>Phylogenetic overview</h2><p>Tip circles link to species reports. Red indicates at least one adjudicated E3/E4 event that is allowed to support gene loss; green indicates no validated loss-support lesion with generally recoverable exons; amber indicates insufficient recovery.</p>{tree}</section>')

    parts.append('<section id="shared" class="card"><h2>Shared gene-disrupting events and inferred chronology</h2>')
    if not shared.empty:
        show=shared[shared.event_key.isin(set(disruptive.event_key))] if not disruptive.empty else shared
        parts.append(html_table(show,["event_key","event_type","exon","positive_species","mrca","mrca_callable_support_fraction","parsimony_score","inferred_origins","inferred_reversions","chronology_note"]))
    else: parts.append('<p>No event is currently supported in two or more species.</p>')
    parts.append('</section>')

    parts.append('<section id="repeats" class="card"><h2>Repeat insertions</h2>')
    if not repeat_phylo_df.empty:
        parts.append('<h3>Phylogenetic repeat-insertion groups</h3>')
        parts.append(html_table(repeat_phylo_df,["repeat_event_key","exon_index","repeat_class_family","repeat_name","positive_species","positive_species_list","parsimony_score","inferred_origins","chronology_note"]))
    if not repeats.empty:
        parts.append('<details><summary>All insertion/repeat annotations</summary>')
        parts.append(html_table(repeats,[c for c in ["repeat_id","assembly_accession","species_key","exon_index","exon_pos","length","repeat_name","repeat_class_family","repeat_divergence","repeat_coverage","repeat_method","best_tandem_period","best_tandem_match","entropy"] if c in repeats.columns]))
        parts.append('</details>')
    else: parts.append('<p>No insertion sequences at or above the configured minimum repeat length were recovered.</p>')
    parts.append('</section>')

    parts.append('<section id="species"><h2>Per-species reports</h2>')
    for sp in species:
        sg=species_exons[species_exons.species_key==sp] if not species_exons.empty else pd.DataFrame()
        se=species_events[species_events.species_key==sp] if not species_events.empty else pd.DataFrame()
        assemblies=locus_df[locus_df.species_key==sp] if not locus_df.empty else pd.DataFrame()
        raw_events=event_df[event_df.species_key==sp] if not event_df.empty else pd.DataFrame()
        parts.append(f'<article id="species-{anchor_id(sp)}" class="card species"><h3>{html.escape(sp)}</h3>')
        parts.append(exon_boxes(sp,sg,se,len(ref_exons)))
        parts.append(f'<p><span class="pill">{len(assemblies)} assemblies</span><span class="pill">{len(se)} species-level events</span></p>')
        if not assemblies.empty and "assembly_accession" in assemblies.columns:
            blast_links = " · ".join(f'<a href="assemblies/{safe_name(str(a))}/blast.tsv.gz">{html.escape(str(a))}</a>' for a in assemblies.assembly_accession if str(a))
            if blast_links:
                parts.append(f'<p class="small"><b>Raw BLAST:</b> {blast_links}</p>')
        if not se.empty:
            parts.append('<h4>Species consensus events (raw + adjudicated)</h4>')
            parts.append(html_table(se,[c for c in ["event_key","event_type","exon","exon_pos","cds_pos","reference_codon","length","gene_disrupting","event_evidence_level","loss_support_event","ancestral_polarization","event_adjudication_reason","supporting_assemblies","callable_assemblies","support_fraction","species_event_confidence","support_accessions"] if c in se.columns]))
        if not sg.empty:
            parts.append('<details><summary>Exon recovery and confidence</summary>')
            parts.append(html_table(sg,[c for c in ["exon_index","exon","assemblies_total","assemblies_ok","coverage_median","coverage_max","callable_fraction_median","identity_median","n_aligned_fraction_median","confidence_score_median","high_conf_assemblies","medium_or_high_assemblies"] if c in sg.columns]))
            parts.append('</details>')
        if not assemblies.empty:
            parts.append('<details><summary>Assembly/locus details</summary>')
            parts.append(html_table(assemblies,[c for c in ["assembly_accession","assembly_name","organism_name","assembly_level","status","contig","strand","start","end","span","exon_count","order_coherence","score","locus_n_fraction","locus_longest_n_run","error"] if c in assemblies.columns]))
            parts.append('</details>')
        if not raw_events.empty:
            parts.append('<details><summary>All assembly-level event calls (raw evidence; see E0-E4 adjudication columns)</summary>')
            parts.append(html_table(raw_events,[c for c in ["assembly_event_id","assembly_accession","organism_name","event_type","exon","exon_pos","cds_pos","reference_codon","length","confidence","gene_disrupting","event_evidence_level","loss_support_event","ancestral_polarization","event_adjudication_reason","motif","reason"] if c in raw_events.columns]))
            parts.append('</details>')
        parts.append('<p class="small"><a href="#tree">Back to tree</a> | <a href="#overview">Back to overview</a></p></article>')
    parts.append('</section>')

    parts.append('''<section id="methods" class="card"><h2>Methods and confidence framework</h2>
    <p><b>Ortholog locus:</b> BLAST HSPs are clustered by contig, strand and genomic proximity. Candidate loci are scored using the number of recovered exons, exon coverage, exon-order coherence and BLAST bit score. The best coherent locus is analyzed.</p>
    <p><b>Exon recovery:</b> sequence-recovered fraction is the fraction of primary-reference coding-exon positions with an aligned subject base. Callable fraction excludes N and gaps. Identity is computed over callable aligned A/C/G/T positions.</p>
    <p><b>Frameshifts:</b> BLAST gaps are discovery candidates only. A frameshift can color a species as disrupted only after v3.9 adjudication reaches E3/E4 loss-support status using independent local realignment/gene-model evidence; paired GCA/GCF representations never count as independent replication.</p>
    <p><b>Premature stops:</b> codons are projected to the primary-reference CDS coordinates. Stops created at callable codons before the reference terminal stop are reported. The reconstructed target CDS is additionally translated to identify stops downstream of frame-changing indels.</p>
    <p><b>Missing exons:</b> low recovery becomes a probable exon deletion only when adjacent exons identify the same locus and the genomic interval spanning the missing exon is assembled and low in N. Otherwise the result remains unresolved.</p>
    <p><b>Splice sites:</b> noncanonical two-base motifs at well-recovered exon boundaries are flagged as potential disruptions, not definitive loss, because transcript annotation and rare splice classes may require manual validation.</p>
    <p><b>Phylogenetic chronology:</b> event presence, confident absence and unknown states are mapped onto the supplied rooted species tree using Fitch parsimony. The report lists minimum-change origins/reversions and MRCA support. This is relative chronology. Absolute ages require a dated phylogeny.</p>
    <p><b>Repeats:</b> insertion sequences are passed to RepeatMasker when installed. Without RepeatMasker, the fallback can identify only tandem-repeat-like or low-complexity-like sequence architecture and does not claim a transposable-element family.</p>
    </section>''')
    parts.append('</main></body></html>')
    report.write_text(''.join(parts),encoding='utf-8')
    return report


# -----------------------------------------------------------------------------
# Output writer
# -----------------------------------------------------------------------------

def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True,exist_ok=True)
    if df is None:
        df=pd.DataFrame()
    df2=df.copy()
    for c in df2.columns:
        df2[c]=df2[c].map(quote_tsv)
    df2.to_csv(path,sep='\t',index=False)


def load_existing_results(outdir: Path) -> List[Dict[str,Any]]:
    out=[]
    for p in sorted((outdir/"assemblies").glob("*/analysis.json")):
        try:
            r = json.loads(p.read_text())
            r = sanitize_legacy_alignment_gap_events(r)
            ref_len = len(str(r.get("target_cds_reference_projection", "") or "")) or None
            r["orf_qc"] = assess_orf_integrity(str(r.get("target_cds_raw", "") or ""), ref_len)
            out.append(r)
        except Exception as e:
            logging.warning("Cannot read %s: %s",p,e)
    changed = sanitize_replication_evidence(out)
    if changed:
        logging.info("v3.9 replication sanitizer changed %d stale/non-independent event replication call(s)", changed)
    return out


def aggregate_and_report(outdir: Path, targets: pd.DataFrame, ref_exons: List[RefExon], ref_cds: str,
                         tree_path: Path, repeatmasker_exe: Optional[str], repeat_threads:int,
                         run_meta: Optional[Dict[str, Any]] = None) -> Dict[str,Path]:
    run_meta = run_meta or {}
    results=load_existing_results(outdir)
    locus,exon,events,variants=flatten_results(results)
    write_tsv(locus,outdir/"tables"/"assembly_locus_summary.tsv")
    write_tsv(exon,outdir/"tables"/"assembly_exon_metrics.tsv")
    write_tsv(events,outdir/"tables"/"assembly_events.tsv")
    write_tsv(variants,outdir/"tables"/"assembly_all_variants.tsv")

    sex=species_exon_summary(exon)
    sev=aggregate_species_events(events,exon)
    write_tsv(sex,outdir/"tables"/"species_exon_summary.tsv")
    write_tsv(sev,outdir/"tables"/"species_events.tsv")

    phy=phylogenetic_summary(sev,sex,tree_path)
    write_tsv(phy,outdir/"tables"/"phylogenetic_event_summary.tsv")

    ins=collect_insertions(results)
    rep=run_repeatmasker(ins,outdir,repeat_threads,repeatmasker_exe)
    rep=annotate_repeat_event_keys(rep) if not rep.empty else rep
    write_tsv(rep,outdir/"tables"/"repeat_insertions.tsv")
    sr=aggregate_species_repeats(rep,sex) if not rep.empty else pd.DataFrame()
    write_tsv(sr,outdir/"tables"/"species_repeat_summary.tsv")
    rphy=repeat_phylogeny(sr,sex,tree_path) if not sr.empty else pd.DataFrame()
    write_tsv(rphy,outdir/"tables"/"repeat_phylogenetic_summary.tsv")

    report=write_html_report(outdir,targets,locus,exon,events,sex,sev,phy,rep,rphy,
                             tree_path,ref_exons,ref_cds,run_meta)

    summary={
        "pipeline_version":VERSION,
        "gene":run_meta.get("gene", ""),
        "target_taxon":run_meta.get("taxon_name") or run_meta.get("taxon", ""),
        "target_taxid":run_meta.get("taxon_id"),
        "primary_reference":run_meta.get("primary_reference", {}),
        "reference_count":len(run_meta.get("reference_manifest", []) or []),
        "assembly_targets":len(targets),
        "analysis_json_files":len(results),
        "status_counts":dict(Counter(r.get("status","") for r in results)),
        "species_keys":targets["Species Key"].nunique(),
        "species_event_calls":len(sev),
        "phylogenetic_event_groups":len(phy),
        "repeat_insertions":len(rep),
        "disk_policy":"download package ZIP deleted after extraction; successful genome FASTA deleted unless --keep-genomes",
    }
    (outdir/"summary.json").write_text(json.dumps(summary,indent=2,default=str))
    return {"report":report,"tables":outdir/"tables","summary":outdir/"summary.json"}


# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------

def parse_args(argv: Optional[Sequence[str]] = None):
    p=argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Generalized exon-level gene integrity analysis across all NCBI genome assemblies in a taxonomic group."
    )
    p.add_argument("--gene", required=True, help="Gene symbol, for example GPRC6A or APOL5")
    p.add_argument("--taxon", required=True, help="NCBI taxon name or TaxID at any rank, for example Ruminantia, Felidae, Primates, 9940")
    p.add_argument("--outdir", required=True, type=Path)

    src=p.add_argument_group("automatic input/reference discovery")
    src.add_argument("--reference-species", action="append", default=[],
                     help="Preferred close reference species. Repeat this option to provide several; automatic selection still performs QC.")
    src.add_argument("--num-references", type=int, default=3,
                     help="Number of QC-passed close orthologs retained; one is the primary coordinate reference and the rest are rescue queries")
    src.add_argument("--reference-candidate-species", type=int, default=12,
                     help="Maximum number of high-quality focal species initially inspected for the gene before ortholog expansion")
    src.add_argument("--targets-tsv", type=Path, default=None,
                     help="Optional pre-existing assembly table with Assembly Accession and Organism Name. By default all current assemblies are discovered with NCBI Datasets.")
    src.add_argument("--reference-exons", type=Path, default=None,
                     help="Optional manual coding-exon FASTA in CDS order. Bypasses automatic reference transcript selection.")
    src.add_argument("--tree", type=Path, default=None,
                     help="Optional rooted Newick tree. By default a topology is generated from NCBI Taxonomy; it has no molecular branch lengths.")
    src.add_argument("--include-atypical-assemblies", action="store_true",
                     help="Include assemblies flagged atypical by NCBI. Excluded by default.")
    src.add_argument("--keep-paired-gca-gcf", action="store_true",
                     help="Analyze both paired GCA and GCF representations. By default a paired GCA is skipped when the GCF is present.")

    run=p.add_argument_group("analysis and storage")
    run.add_argument("--genome-map",type=Path,default=None,
                     help="Optional TSV with Assembly Accession and local uncompressed Genome FASTA columns; bypasses downloads for mapped accessions")
    run.add_argument("--workers",type=int,default=1,
                     help="Assemblies processed concurrently. One is safest for disk usage with large eukaryotic genomes.")
    run.add_argument("--blast-threads",type=int,default=4,help="Threads per blastn process")
    run.add_argument("--repeat-threads",type=int,default=4)
    run.add_argument("--max-assemblies",type=int,default=0,help="0 means all; use a small value for validation")
    run.add_argument("--start-at",type=int,default=0,help="0-based row offset after target filtering")
    run.add_argument("--num-shards",type=int,default=1,help="Deterministic sharding for HPC/job arrays")
    run.add_argument("--shard-index",type=int,default=0,help="0-based shard index")
    run.add_argument("--resume",action="store_true",help="Reuse completed per-assembly JSON and BLAST files")
    run.add_argument("--force-blast",action="store_true")
    run.add_argument("--keep-genomes",action="store_true",
                     help="Retain downloaded genome FASTA files after successful analysis. Default is to delete them to control disk use.")
    run.add_argument("--min-free-space-gb",type=float,default=5.0,
                     help="Minimum free-space floor checked before each genome download; an assembly-specific dynamic requirement is also applied")
    run.add_argument("--download-retries",type=int,default=4)
    run.add_argument("--download-backoff",type=float,default=15.0)
    run.add_argument("--no-ftp-fallback",action="store_true",
                     help="Disable fallback to the official NCBI genomes FTP/HTTPS tree after Datasets download retries")
    run.add_argument("--max-locus-gap",type=int,default=2_000_000)
    run.add_argument("--locus-flank",type=int,default=10_000)
    run.add_argument("--exon-n-flank",type=int,default=100)
    run.add_argument("--large-indel-threshold",type=int,default=20)
    run.add_argument("--keep-locus-candidates",type=int,default=5)
    run.add_argument("--rescue-trigger-exon-fraction",type=float,default=0.40,
                     help="Trigger multi-reference rescue when the best ordinary locus recovers fewer than this fraction of primary exons")
    run.add_argument("--rescue-trigger-coverage",type=float,default=0.45,
                     help="Trigger rescue when mean primary-exon coverage at the best locus falls below this fraction")
    run.add_argument("--rescue-locus-flank",type=int,default=500_000,
                     help="Window around a multi-reference rescue locus used to prioritize the sensitive primary-reference result")
    run.add_argument("--report-only",action="store_true",
                     help="Rebuild aggregate tables/report from an existing output directory; gene/taxon are still required for provenance")
    run.add_argument("--skip-report",action="store_true",
                     help="Analyze assemblies but skip aggregation/report, useful for HPC shards")
    run.add_argument("--log-level",choices=["DEBUG","INFO","WARNING","ERROR"],default="INFO")
    return p.parse_args(argv)


def _prepare_manual_reference(args, outdir: Path) -> Dict[str, Any]:
    src = args.reference_exons.resolve()
    if not src.exists():
        raise FileNotFoundError(f"Manual --reference-exons does not exist: {src}")
    dst = outdir / "reference_exons.fa"
    if src != dst:
        shutil.copy2(src, dst)
    exons, cds = load_reference_exons(dst)
    refdir = outdir / "references" / "R01_manual"
    refdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(dst, refdir / "coding_exons.fa")
    (refdir / "cds.fna").write_text(f">{safe_name(args.gene)}|manual_primary_CDS\n{cds}\n")
    rescue = outdir / "references" / "discovery_queries.fa"
    with open(rescue, "w") as f:
        for i, e in enumerate(exons, 1):
            f.write(f">R01|exon_{i:03d}|manual|{safe_name(args.gene)}\n{e.seq}\n")
    meta = {
        "gene_id":None, "symbol":args.gene, "tax_id":None, "taxname":"manual reference",
        "query_species":"manual reference", "transcript_accession":"manual", "score":None,
        "accepted":True, "primary_reference":True, "reference_directory":str(refdir),
        "coding_exon_count":len(exons), "cds_length":len(cds),
    }
    pd.DataFrame([meta]).to_csv(outdir/"references"/"reference_manifest.tsv",sep="\t",index=False)
    return {"manifest":[meta],"primary":meta,"primary_exons":dst,
            "primary_cds":refdir/"cds.fna","discovery_queries":rescue}


def main(argv: Optional[Sequence[str]] = None):
    args=parse_args(argv)
    args.outdir=args.outdir.resolve(); args.outdir.mkdir(parents=True,exist_ok=True)
    logging.basicConfig(
        level=getattr(logging,args.log_level), format="%(asctime)s %(levelname)s %(message)s",
        handlers=[logging.StreamHandler(sys.stderr),logging.FileHandler(args.outdir/"pipeline.log")],
        force=True,
    )
    logging.info("Generalized gene/taxon pipeline v%s | gene=%s | taxon=%s",VERSION,args.gene,args.taxon)

    blastn_exe=require_exe("blastn", required=not args.report_only)
    datasets_exe=require_exe("datasets", required=not args.report_only)
    repeatmasker_exe=require_exe("RepeatMasker", required=False)
    if not repeatmasker_exe:
        logging.warning("RepeatMasker not found. Repeat family/class annotation will use conservative sequence-composition fallback only.")

    run_meta_path=args.outdir/"run_metadata.json"
    if args.report_only:
        targets_path=args.outdir/"targets_used.tsv"
        exons_path=args.outdir/"reference_exons.fa"
        tree_path=args.tree.resolve() if args.tree else args.outdir/"species_tree.newick"
        if not targets_path.exists() or not exons_path.exists() or not tree_path.exists():
            raise RuntimeError("--report-only requires targets_used.tsv, reference_exons.fa, and species_tree.newick in the output directory (or --tree)")
        targets=load_targets(targets_path,False)
        ref_exons,ref_cds=load_reference_exons(exons_path)
        run_meta=json.loads(run_meta_path.read_text()) if run_meta_path.exists() else {"gene":args.gene,"taxon":args.taxon}
        outputs=aggregate_and_report(args.outdir,targets,ref_exons,ref_cds,tree_path,
                                     repeatmasker_exe,args.repeat_threads,run_meta)
        print(outputs["report"])
        return

    # 1. Resolve taxon and discover all current genomes.
    taxon_info=resolve_taxon(args.taxon,datasets_exe)
    logging.info("Resolved taxon: %s (TaxID %s; rank=%s)",taxon_info["name"],taxon_info["tax_id"],taxon_info.get("rank",""))
    if args.targets_tsv:
        targets=load_targets(args.targets_tsv,drop_paired_duplicates=not args.keep_paired_gca_gcf)
        if "Assembly QC Score" not in targets.columns:
            targets["Assembly QC Score"]=[assembly_quality_score(r) for r in targets.to_dict(orient="records")]
        (args.outdir/"inputs").mkdir(parents=True,exist_ok=True)
        targets.to_csv(args.outdir/"inputs"/"targets_discovered.tsv",sep="\t",index=False)
        all_targets=targets.copy()
    else:
        all_targets,targets=discover_target_assemblies(
            taxon_info["tax_id"],datasets_exe,args.outdir,
            include_atypical=args.include_atypical_assemblies,
            drop_paired_duplicates=not args.keep_paired_gca_gcf,
        )
    if targets.empty:
        raise RuntimeError("No target assemblies remain after filtering")

    # 2. Automatically obtain and QC close ortholog references, unless explicitly supplied.
    if args.reference_exons:
        refs=_prepare_manual_reference(args,args.outdir)
    else:
        refs=select_reference_panel(
            args.gene,taxon_info,targets,datasets_exe,args.outdir,
            num_references=max(1,args.num_references),
            candidate_species=max(1,args.reference_candidate_species),
            explicit_species=args.reference_species,
        )
    ref_exons,ref_cds=load_reference_exons(Path(refs["primary_exons"]))
    if len(ref_cds) < 3 or len(ref_cds)%3:
        raise RuntimeError("Primary reference CDS failed final frame validation")
    logging.info("Primary reference: %s | %s | %d coding exons | %d nt CDS",
                 refs["primary"].get("taxname") or refs["primary"].get("query_species"),
                 refs["primary"].get("transcript_accession"),len(ref_exons),len(ref_cds))

    # 3. Build or copy a tree. Auto-tree is a taxonomy topology, not a dated molecular phylogeny.
    tree_path=args.outdir/"species_tree.newick"
    if args.tree:
        shutil.copy2(args.tree.resolve(),tree_path)
        tree_source="user-supplied Newick"
    else:
        taxonomy_tree_from_targets(taxon_info,targets,datasets_exe,tree_path)
        tree_source="NCBI Taxonomy-derived topology (no branch lengths)"

    if args.num_shards<1 or not (0<=args.shard_index<args.num_shards):
        raise ValueError("Invalid --num-shards/--shard-index")
    targets=targets.iloc[max(0,args.start_at):].reset_index(drop=True)
    if args.num_shards>1:
        targets=targets.iloc[[i for i in range(len(targets)) if i%args.num_shards==args.shard_index]].reset_index(drop=True)
    if args.max_assemblies>0:
        targets=targets.head(args.max_assemblies).copy()
    logging.info("Targets in this run: %d accessions, %d species keys",len(targets),targets["Species Key"].nunique())
    targets.to_csv(args.outdir/"targets_used.tsv",sep="\t",index=False)

    run_meta={
        "pipeline_version":VERSION,
        "gene":args.gene,
        "taxon":args.taxon,
        "taxon_name":taxon_info["name"],
        "taxon_id":taxon_info["tax_id"],
        "taxon_rank":taxon_info.get("rank",""),
        "tree_source":tree_source,
        "primary_reference":refs["primary"],
        "reference_manifest":refs["manifest"],
        "reference_candidate_qc":"references/reference_candidate_qc.tsv" if (args.outdir/"references"/"reference_candidate_qc.tsv").exists() else "",
        "all_assemblies_discovered":len(all_targets),
        "assemblies_after_pair_filter":len(targets),
        "storage_policy":{
            "keep_genomes":bool(args.keep_genomes),
            "minimum_free_space_gb":args.min_free_space_gb,
            "gene_package_zips_retained":False,
            "genome_package_zips_retained":False,
            "raw_blast_compression":"gzip",
        },
    }
    run_meta_path.write_text(json.dumps(run_meta,indent=2,default=str))

    gmap={k:str(v) for k,v in load_genome_map(args.genome_map).items()}
    args_dict=vars(args).copy()
    args_dict.update({
        "outdir":str(args.outdir),
        "exons":str(refs["primary_exons"]),
        "discovery_queries":str(refs["discovery_queries"]),
        "blastn_exe":blastn_exe,
        "datasets_exe":datasets_exe,
    })
    refser=[asdict(e) for e in ref_exons]
    rows=targets.to_dict(orient="records")
    if args.workers<=1:
        for i,row in enumerate(rows,1):
            logging.info("[%d/%d] %s | %s",i,len(rows),row["Assembly Accession"],row["Organism Name"])
            analyze_assembly(row,args_dict,refser,ref_cds,gmap)
    else:
        logging.warning("workers=%d can multiply peak disk use because several genome FASTAs may coexist",args.workers)
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            fut={ex.submit(analyze_assembly,row,args_dict,refser,ref_cds,gmap):row for row in rows}
            done=0
            for f in as_completed(fut):
                done+=1; row=fut[f]
                try:
                    r=f.result(); logging.info("[%d/%d] completed %s: %s",done,len(rows),row["Assembly Accession"],r.get("status"))
                except Exception:
                    logging.exception("Unhandled worker failure for %s",row["Assembly Accession"])

    if args.skip_report:
        logging.info("Assembly analysis complete; aggregation/report skipped by --skip-report")
        print(args.outdir)
        return

    outputs=aggregate_and_report(args.outdir,targets,ref_exons,ref_cds,tree_path,
                                 repeatmasker_exe,args.repeat_threads,run_meta)
    logging.info("HTML report: %s",outputs["report"])
    logging.info("Tables: %s",outputs["tables"])
    print(outputs["report"])





# =============================================================================
# Cetacean stem-lineage gene-loss extension (v3)
# =============================================================================
#
# Design goals:
#   * one required input: a gene symbol;
#   * a frozen, phylogenetically distributed cetacean + terrestrial-outgroup panel;
#   * persistent compressed genome cache shared across many genes;
#   * conservative disruption evidence inherited from the v2 engine above;
#   * reference-coordinate codon alignment that neutralizes frame disruptions for codeml;
#   * PAML branch-category omega estimates and Meredith-style loss dating;
#   * ready-to-run SRA short-read verification manifests and query FASTA files.
#
# The absolute ages used for the default cetacean-stem bracket are deliberately
# explicit and auditable rather than hidden in code.  They are the mean ages from
# McGowen et al. (2020, Systematic Biology): Whippomorpha = 53.92 Ma and crown
# Cetacea = 36.72 Ma.  Users can override them on the command line.

CETACEAN_PANEL_VERSION = "2026-08-v3-tiered"
DEFAULT_WHIPPOMORPHA_AGE_MA = 53.92
DEFAULT_CETACEA_AGE_MA = 36.72
DEFAULT_FUNCTIONAL_TO_PSEUDOGENE_DS_RATIO = 0.70

# The PRIMARY/VALIDATION split is intentional. PRIMARY genomes are the only genomes
# allowed to influence ancestral-state inference, PAML branch omega estimates, and
# Meredith-style molecular dating. VALIDATION genomes are still run through the same
# locus/event engine, but they are used only to corroborate or challenge individual
# gene-disrupting lesions and lineage-wide gene-state patterns.
#
# Preferred accessions below are high-quality references explicitly reported by the
# Cetacean Genomes Project/VGP/DToL or other reference-grade projects. They are only a
# preference: if NCBI has superseded an accession, current assemblies are re-ranked by
# measured contiguity/QC rather than failing the slot.
REFERENCE_GRADE_ACCESSIONS = {
    # Cetacean Genomes Project / VGP / DToL reference-grade panel
    "GCA_949987535.1",  # Balaenoptera acutorostrata
    "GCA_009873245.3",  # Balaenoptera musculus
    "GCA_028023285.1",  # Balaenoptera ricei
    "GCA_949987515.1",  # Delphinus delphis
    "GCA_028021215.1",  # Eschrichtius robustus
    "GCA_028564815.1",  # Eubalaena glacialis
    "GCA_963455315.1",  # Globicephala melas
    "GCA_949752795.1",  # Hyperoodon ampullatus
    "GCA_036417435.1",  # Inia geoffrensis
    "GCA_026419985.1",  # Kogia breviceps
    "GCA_949774975.1",  # Lagenorhynchus albirostris
    "GCA_025265405.1",  # Mesoplodon densirostris
    "GCA_026225855.1",  # Neophocaena asiaeorientalis sunameri
    "GCA_937001465.1",  # Orcinus orca
    "GCA_963924675.1",  # Phocoena phocoena
    "GCA_008692025.1",  # Phocoena sinus
    "GCA_951394435.1",  # Stenella coeruleoalba
    "GCA_011762595.1",  # Tursiops truncatus
    # Current chromosome-resolved narwhal and common-hippo references
    "GCA_005190385.4",  # Monodon monoceros
    "GCA_002837175.4",  # Physeter macrocephalus, current improved assembly
    "GCF_030028045.1",  # Hippopotamus amphibius
    # High-quality terrestrial calibration/outgroup assemblies
    "GCA_000003025.7",  # Sus scrofa T2T-Sscrofa
    "GCF_002263795.3",  # Bos taurus ARS-UCD2.0
    "GCF_016772045.2",  # Ovis aries ARS-UI_Ramb_v3.0
    "GCF_910594005.1",  # Cervus elaphus mCerEla1.1
}

# One slot is one desired phylogenetic position. Candidate alternatives are ordered by
# preference, but assembly quality dominates species preference. Slots marked PRIMARY
# are required to meet primary QC (A/B). If only a validation-grade C assembly exists,
# it is retained but automatically downgraded to VALIDATION. Slots explicitly marked
# VALIDATION deliberately fill poorly assembled branches without contaminating PAML or
# stem-lineage inference.
CETACEAN_PANEL_SLOTS = [
    # --------------------------- terrestrial PRIMARY outgroups ---------------------------
    {"slot":"land_tylopoda", "role":"land", "analysis_tier":"PRIMARY", "clade":"Tylopoda",
     "candidates":["Camelus dromedarius", "Camelus bactrianus"]},
    {"slot":"land_suina", "role":"land", "analysis_tier":"PRIMARY", "clade":"Suina",
     "candidates":["Sus scrofa"]},
    {"slot":"land_bovid", "role":"land", "analysis_tier":"PRIMARY", "clade":"Ruminantia",
     "candidates":["Bos taurus"]},
    {"slot":"land_caprine", "role":"land", "analysis_tier":"PRIMARY", "clade":"Ruminantia",
     "candidates":["Ovis aries", "Capra hircus"]},
    {"slot":"land_cervid", "role":"land", "analysis_tier":"PRIMARY", "clade":"Ruminantia",
     "candidates":["Cervus elaphus", "Odocoileus virginianus"]},
    {"slot":"land_hippo_common", "role":"hippo", "analysis_tier":"PRIMARY", "clade":"Hippopotamidae",
     "candidates":["Hippopotamus amphibius", "Hippopotamus amphibius kiboko"]},
    # NCBI currently reports the pygmy-hippo genomes under Hexaprotodon; the alternate
    # genus name is retained so taxonomy/name changes do not drop this important sister.
    {"slot":"land_hippo_pygmy", "role":"hippo", "analysis_tier":"PRIMARY", "clade":"Hippopotamidae",
     "candidates":["Hexaprotodon liberiensis", "Choeropsis liberiensis"]},

    # ------------------------------ Mysticeti PRIMARY -----------------------------------
    {"slot":"mysticeti_balaenid", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Mysticeti", "clade":"Balaenidae",
     "candidates":["Eubalaena glacialis"]},
    {"slot":"mysticeti_gray", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Mysticeti", "clade":"Eschrichtiidae",
     "candidates":["Eschrichtius robustus"]},
    {"slot":"mysticeti_rorqual_1", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Mysticeti", "clade":"Balaenopteridae",
     "candidates":["Balaenoptera musculus", "Balaenoptera ricei"]},
    {"slot":"mysticeti_rorqual_2", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Mysticeti", "clade":"Balaenopteridae",
     "candidates":["Balaenoptera acutorostrata", "Megaptera novaeangliae", "Balaenoptera physalus"]},

    # ------------------------------ Odontoceti PRIMARY ----------------------------------
    # Two physeteroid representatives stabilize the earliest odontocete side of the tree.
    {"slot":"odontoceti_physeter", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Physeteridae",
     "candidates":["Physeter macrocephalus"]},
    {"slot":"odontoceti_kogia", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Kogiidae",
     "candidates":["Kogia breviceps"]},
    {"slot":"odontoceti_ziphiid", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Ziphiidae",
     "candidates":["Mesoplodon densirostris", "Hyperoodon ampullatus"]},
    {"slot":"odontoceti_inia", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Iniidae",
     "candidates":["Inia geoffrensis"]},
    {"slot":"odontoceti_monodontid", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Monodontidae",
     "candidates":["Monodon monoceros", "Delphinapterus leucas"]},
    # Use the published gapless/high-quality finless-porpoise assembly when NCBI exposes
    # the trinomial, otherwise fall back to another VGP-quality phocoenid.
    {"slot":"odontoceti_phocoenid_1", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Phocoenidae",
     "candidates":["Neophocaena asiaeorientalis sunameri", "Phocoena sinus", "Phocoena phocoena"]},
    {"slot":"odontoceti_phocoenid_2", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Phocoenidae",
     "candidates":["Phocoena phocoena", "Phocoena sinus"]},
    {"slot":"odontoceti_delphinid_1", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Delphinidae",
     "candidates":["Orcinus orca"]},
    {"slot":"odontoceti_delphinid_2", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Delphinidae",
     "candidates":["Tursiops truncatus"]},
    {"slot":"odontoceti_delphinid_3", "role":"cetacean", "analysis_tier":"PRIMARY", "suborder":"Odontoceti", "clade":"Delphinidae",
     "candidates":["Delphinus delphis", "Lagenorhynchus albirostris", "Stenella coeruleoalba"]},

    # -------------------------- low-quality VALIDATION branches -------------------------
    # These are deliberately excluded from ancestral-state/PAML calculations unless a
    # future pipeline version explicitly promotes them after reference-grade assemblies
    # become available. Their value is independent corroboration of lesions.
    {"slot":"validation_platanistid", "role":"cetacean", "analysis_tier":"VALIDATION", "suborder":"Odontoceti", "clade":"Platanistidae",
     "candidates":["Platanista gangetica", "Platanista minor"]},
    {"slot":"validation_lipotid", "role":"cetacean", "analysis_tier":"VALIDATION", "suborder":"Odontoceti", "clade":"Lipotidae",
     "candidates":["Lipotes vexillifer"]},
    {"slot":"validation_pontoporiid", "role":"cetacean", "analysis_tier":"VALIDATION", "suborder":"Odontoceti", "clade":"Pontoporiidae",
     "candidates":["Pontoporia blainvillei"]},
]


def _panel_quality_tier(r: Dict[str, Any]) -> Tuple[Optional[str], str]:
    """Return A/B primary-grade, C validation-grade, or reject.

    A/B are conservative enough for ancestral-state inference and codon/PAML analysis.
    C exists specifically for locus/event validation in sparsely represented cetacean
    families. C genomes never enter the primary molecular-dating alignment.
    """
    if bool(r.get("Atypical")):
        return None, "atypical assembly"
    level = str(r.get("Assembly Level", "")).lower()
    contig_n50 = _as_int(r.get("Contig N50"), 0) or 0
    scaffold_n50 = _as_int(r.get("Scaffold N50"), 0) or 0
    size = _as_int(r.get("Total Sequence Length"), 0) or 0
    acc = str(r.get("Assembly Accession", ""))
    if size and not (1_500_000_000 <= size <= 4_500_000_000):
        return None, f"implausible cetartiodactyl genome span ({size})"
    if "contig" in level and "scaffold" not in level:
        return None, "contig-level assembly"

    # Explicitly published reference-grade accessions are trusted as A when current and
    # non-atypical; their projects assess QV/completeness/structural accuracy beyond N50.
    if acc in REFERENCE_GRADE_ACCESSIONS and ("chromosome" in level or "complete" in level or "scaffold" in level):
        return "A", "published/reference-grade accession (CGP/VGP/DToL or curated reference)"

    if level in {"complete genome", "complete"} or "chromosome" in level:
        if contig_n50 >= 1_000_000:
            return "A", "chromosome/complete assembly with contig N50 >=1 Mb"
        if contig_n50 >= 250_000:
            return "B", "chromosome/complete assembly with contig N50 >=250 kb"
        if contig_n50 >= 20_000:
            return "C", "chromosome/complete but fragmented contigs; validation only"
        return None, f"chromosome/complete assembly has very low contig N50 ({contig_n50})"
    if "scaffold" in level:
        if contig_n50 >= 1_000_000 and (scaffold_n50 == 0 or scaffold_n50 >= 20_000_000):
            return "A", "scaffold assembly with contig N50 >=1 Mb and scaffold N50 >=20 Mb"
        if contig_n50 >= 250_000 and scaffold_n50 >= 10_000_000:
            return "B", "scaffold assembly with contig N50 >=250 kb and scaffold N50 >=10 Mb"
        if contig_n50 >= 20_000 and scaffold_n50 >= 1_000_000:
            return "C", "fragmented scaffold assembly retained for validation only"
        return None, f"scaffold contiguity below validation threshold (contig N50={contig_n50}, scaffold N50={scaffold_n50})"
    return None, f"unsupported assembly level: {r.get('Assembly Level','')}"


def _discover_species_assemblies(species: str, datasets_exe: str) -> List[Dict[str, Any]]:
    rows = datasets_json(
        datasets_exe,
        ["summary", "genome", "taxon", species, "--limit", "all", "--assembly-version", "current", "--exclude-atypical"],
        retries=3, backoff=3.0, allow_failure=True,
    )
    parsed = [parse_genome_report(x) for x in rows]
    requested_taxid = None
    try:
        requested_taxid = _as_int(resolve_taxon(species, datasets_exe).get("tax_id"))
    except Exception:
        # Name matching below remains a safe fallback.
        pass
    exact = []
    for r in parsed:
        if not r.get("Assembly Accession"):
            continue
        org_taxid = _as_int(r.get("Organism TaxID"))
        same_taxid = bool(requested_taxid and org_taxid and requested_taxid == org_taxid)
        same_binomial = species_key(r.get("Organism Name", "")).lower() == species_key(species).lower()
        # TaxID matching handles NCBI synonym changes such as Choeropsis/Hexaprotodon
        # and Lagenorhynchus/Aethalodelphis without accepting a merely related species.
        if not (same_taxid or same_binomial):
            continue
        tier, reason = _panel_quality_tier(r)
        r["Panel QC Tier"] = tier or "REJECT"
        r["Panel QC Rationale"] = reason
        r["Assembly QC Score"] = assembly_quality_score(r)
        r["Requested TaxID"] = requested_taxid or ""
        exact.append(r)

    if not exact and parsed:
        examples = ", ".join(
            f"{r.get('Assembly Accession','?')}:{r.get('Organism Name','?')}:{r.get('Organism TaxID','?')}"
            for r in parsed[:3]
        )
        logging.warning(
            "Genome summaries were returned for %s but none matched its TaxID/binomial; examples: %s",
            species, examples or "n/a",
        )
    elif exact and not any(r.get("Panel QC Tier") in {"A", "B", "C"} for r in exact):
        reasons = Counter(str(r.get("Panel QC Rationale", "unknown")) for r in exact)
        levels = Counter(str(r.get("Assembly Level", "<empty>")) or "<empty>" for r in exact)
        logging.warning(
            "Assemblies found for %s but all failed even validation QC. Levels=%s; top reasons=%s",
            species, dict(levels), reasons.most_common(3),
        )
    return exact


def _assembly_sort_key(r: Dict[str, Any]):
    # Published reference-grade and contiguity outrank the GCF/GCA prefix. A newer,
    # genuinely more contiguous GenBank assembly should not lose to an old GCF merely
    # because it has not yet been mirrored into RefSeq.
    published_rank = 0 if str(r.get("Assembly Accession", "")) in REFERENCE_GRADE_ACCESSIONS else 1
    tier_rank = {"A": 0, "B": 1, "C": 2}.get(r.get("Panel QC Tier"), 9)
    level = str(r.get("Assembly Level", "")).lower()
    level_rank = 0 if ("complete" in level or "chromosome" in level) else 1 if "scaffold" in level else 9
    contig = _as_float(r.get("Contig N50"), 0.0)
    scaffold = _as_float(r.get("Scaffold N50"), 0.0)
    refcat = str(r.get("RefSeq Category", "")).lower()
    cat_rank = 0 if "reference" in refcat else 1 if "representative" in refcat else 2
    gcf_rank = 0 if str(r.get("Assembly Accession", "")).startswith("GCF_") else 1
    return (published_rank, tier_rank, level_rank, -contig, -scaffold, cat_rank, gcf_rank,
            -float(r.get("Assembly QC Score", 0.0)), str(r.get("Assembly Accession", "")))


def _coerce_panel_numeric(df: pd.DataFrame) -> pd.DataFrame:
    for c in ["Organism TaxID", "Requested TaxID", "Total Sequence Length", "Contig N50", "Scaffold N50"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    if "Assembly QC Score" in df.columns:
        df["Assembly QC Score"] = pd.to_numeric(df["Assembly QC Score"], errors="coerce")
    return df


def _split_panel_tiers(panel: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    if "Panel Analysis Tier" not in panel.columns:
        p = panel.copy()
        p["Panel Analysis Tier"] = "PRIMARY"
        return p, p.iloc[0:0].copy()
    primary = panel[panel["Panel Analysis Tier"].astype(str).str.upper() == "PRIMARY"].copy()
    validation = panel[panel["Panel Analysis Tier"].astype(str).str.upper() == "VALIDATION"].copy()
    return primary, validation


def select_or_load_cetacean_panel(cache_root: Path, datasets_exe: str, refresh: bool = False) -> pd.DataFrame:
    panel_dir = cache_root / "panel" / CETACEAN_PANEL_VERSION
    panel_dir.mkdir(parents=True, exist_ok=True)
    manifest = panel_dir / "selected_assemblies.tsv"
    audit = panel_dir / "assembly_selection_audit.tsv"
    if manifest.exists() and not refresh:
        df = pd.read_csv(manifest, sep="\t", dtype=str).fillna("")
        df = _coerce_panel_numeric(df)
        logging.info("Using frozen shared tiered species panel: %s", manifest)
        return df

    selected = []
    audit_rows = []
    for slot in CETACEAN_PANEL_SLOTS:
        slot_candidates = []
        for pref_i, sp in enumerate(slot["candidates"]):
            found = _discover_species_assemblies(sp, datasets_exe)
            for r in found:
                rr = dict(r)
                rr.update({
                    "Panel Slot": slot["slot"], "Panel Role": slot["role"],
                    "Panel Suborder": slot.get("suborder", ""), "Panel Clade": slot.get("clade", ""),
                    "Requested Analysis Tier": slot.get("analysis_tier", "PRIMARY"),
                    "Candidate Preference": pref_i + 1, "Requested Candidate": sp,
                    "Panel Version": CETACEAN_PANEL_VERSION,
                })
                audit_rows.append(rr)
                if rr.get("Panel QC Tier") in {"A", "B", "C"}:
                    slot_candidates.append(rr)
        if not slot_candidates:
            logging.warning("No assembly passed even validation QC for panel slot %s (%s)",
                            slot["slot"], ", ".join(slot["candidates"]))
            continue

        slot_candidates.sort(key=lambda r: (_assembly_sort_key(r), int(r.get("Candidate Preference", 99))))
        desired = str(slot.get("analysis_tier", "PRIMARY")).upper()
        if desired == "PRIMARY":
            primary_candidates = [x for x in slot_candidates if x.get("Panel QC Tier") in {"A", "B"}]
            if primary_candidates:
                primary_candidates.sort(key=lambda r: (_assembly_sort_key(r), int(r.get("Candidate Preference", 99))))
                best = primary_candidates[0]
                best["Panel Analysis Tier"] = "PRIMARY"
                best["Tier Assignment Reason"] = "slot requested PRIMARY and assembly passed A/B primary QC"
            else:
                # Keep the phylogenetic position, but never let a C assembly influence
                # ancestral-state/PAML calculations.
                best = sorted(slot_candidates, key=lambda r: (_assembly_sort_key(r), int(r.get("Candidate Preference", 99))))[0]
                best["Panel Analysis Tier"] = "VALIDATION"
                best["Tier Assignment Reason"] = "PRIMARY slot had no A/B assembly; best C assembly downgraded to validation-only"
                logging.warning("Panel slot %s lacks primary-grade assembly; retaining %s (%s) for VALIDATION only",
                                slot["slot"], best.get("Species Key", best.get("Organism Name", "?")), best.get("Assembly Accession", "?"))
        else:
            best = sorted(slot_candidates, key=lambda r: (_assembly_sort_key(r), int(r.get("Candidate Preference", 99))))[0]
            best["Panel Analysis Tier"] = "VALIDATION"
            best["Tier Assignment Reason"] = "slot intentionally validation-only to fill a phylogenetic genome-quality gap"
        selected.append(best)

    pd.DataFrame(audit_rows).to_csv(audit, sep="\t", index=False)
    if not selected:
        raise RuntimeError(f"No cetacean/outgroup assemblies passed panel QC. Inspect {audit}.")

    # If the same species wins two nearby slots, retain PRIMARY over VALIDATION, then the
    # better assembly. This prevents unnecessary duplicate genome storage.
    sdf = pd.DataFrame(selected)
    sdf["_tier_rank"] = sdf["Panel Analysis Tier"].map({"PRIMARY": 0, "VALIDATION": 1}).fillna(9)
    sdf = sdf.sort_values(["_tier_rank", "Assembly QC Score"], ascending=[True, False])
    df = sdf.drop_duplicates(subset=["Species Key"], keep="first").drop(columns=["_tier_rank"]).reset_index(drop=True)
    df = _coerce_panel_numeric(df)
    primary, validation = _split_panel_tiers(df)

    # Defensible minimum PRIMARY coverage. Validation genomes cannot rescue these counts.
    n_cet = int((primary["Panel Role"] == "cetacean").sum())
    n_land = int(primary["Panel Role"].isin(["land", "hippo"]).sum())
    n_mys = int((primary.get("Panel Suborder", "") == "Mysticeti").sum())
    n_odo = int((primary.get("Panel Suborder", "") == "Odontoceti").sum())
    n_hip = int((primary["Panel Role"] == "hippo").sum())
    if n_cet < 11 or n_land < 5 or n_mys < 4 or n_odo < 7 or n_hip < 1:
        raise RuntimeError(
            f"PRIMARY panel is phylogenetically underpowered after QC: cetaceans={n_cet}, land/hippo={n_land}, "
            f"Mysticeti={n_mys}, Odontoceti={n_odo}, hippos={n_hip}. Validation genomes are not counted. Inspect {audit}."
        )

    df.to_csv(manifest, sep="\t", index=False)
    primary.to_csv(panel_dir / "primary_assemblies.tsv", sep="\t", index=False)
    validation.to_csv(panel_dir / "validation_assemblies.tsv", sep="\t", index=False)
    (panel_dir / "criteria.txt").write_text(
        "Tiered frozen panel criteria\n"
        "PRIMARY genomes alone drive stem-loss inference, codon alignment, PAML, and Meredith timing.\n"
        "VALIDATION genomes are analyzed for event/gene-state corroboration but never enter the primary estimates.\n"
        "A: published reference-grade accession, or chromosome/complete with contig N50 >=1 Mb, or scaffold with contig N50 >=1 Mb and scaffold N50 >=20 Mb.\n"
        "B: chromosome/complete with contig N50 >=250 kb, or scaffold with contig N50 >=250 kb and scaffold N50 >=10 Mb.\n"
        "C: validation-only; chromosome/scaffold with contig N50 >=20 kb and scaffold N50 >=1 Mb where applicable.\n"
        "Contig-only, atypical, implausible-size, and assemblies below C are rejected.\n"
        "The manifest is frozen across genes unless --refresh-panel is requested.\n"
    )
    return df

class CorruptGenomeCacheError(RuntimeError):
    """Raised when a cached compressed genome fails gzip integrity validation."""


def _atomic_write_json(path: Path, obj: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=True))
    tmp.replace(path)


def _gzip_file(src: Path, dst: Path) -> None:
    """Compress *src* atomically so an interrupted write never replaces a good cache file."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(dst.name + f".{os.getpid()}.tmp")
    tmp.unlink(missing_ok=True)
    try:
        with open(src, "rb") as inp, gzip.open(tmp, "wb", compresslevel=5) as out:
            shutil.copyfileobj(inp, out, length=8 * 1024 * 1024)
        tmp.replace(dst)
    finally:
        tmp.unlink(missing_ok=True)


def _validate_gzip_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> Tuple[bool, str]:
    """Read a gzip stream to EOF so Python verifies its CRC and uncompressed-size trailer."""
    if not path.exists():
        return False, "missing file"
    if path.stat().st_size <= 0:
        return False, "empty file"
    try:
        with gzip.open(path, "rb") as inp:
            while inp.read(chunk_size):
                pass
        return True, "OK"
    except (gzip.BadGzipFile, EOFError, OSError) as e:
        return False, f"{type(e).__name__}: {e}"


def _cache_validation_fingerprint(gz: Path) -> Dict[str, Any]:
    st = gz.stat()
    return {
        "gzip_crc_validated": True,
        "validated_compressed_bytes": int(st.st_size),
        "validated_mtime_ns": int(st.st_mtime_ns),
        "validated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }


def _cached_gzip_is_trusted(gz: Path, done: Path, accession: str) -> bool:
    """Fast-path a previously CRC-validated cache file; validate legacy files once."""
    if not (gz.exists() and gz.stat().st_size > 1_000_000 and done.exists()):
        return False
    try:
        meta = json.loads(done.read_text())
    except Exception as e:
        logging.warning("Cache metadata unreadable for %s; revalidating gzip: %s", accession, e)
        meta = {}

    st = gz.stat()
    fingerprint_matches = (
        bool(meta.get("gzip_crc_validated"))
        and _as_int(meta.get("validated_compressed_bytes"), -1) == int(st.st_size)
        and _as_int(meta.get("validated_mtime_ns"), -1) == int(st.st_mtime_ns)
    )
    if fingerprint_matches:
        return True

    logging.info("Validating cached genome gzip for %s (one-time CRC check)", accession)
    ok, why = _validate_gzip_file(gz)
    if not ok:
        logging.warning("CORRUPT genome cache for %s: %s | %s", accession, gz, why)
        gz.unlink(missing_ok=True)
        done.unlink(missing_ok=True)
        return False

    meta.update({
        "accession": accession,
        "compressed_bytes": int(gz.stat().st_size),
        **_cache_validation_fingerprint(gz),
    })
    _atomic_write_json(done, meta)
    return True


def ensure_shared_compressed_genome(row: Dict[str, Any], cache_root: Path, datasets_exe: str,
                                    retries: int = 4, backoff: float = 5.0,
                                    ftp_fallback: bool = True, force_refresh: bool = False) -> Path:
    accession = str(row["Assembly Accession"])
    gdir = cache_root / "genomes" / safe_name(accession)
    gdir.mkdir(parents=True, exist_ok=True)
    gz = gdir / f"{safe_name(accession)}.genomic.fna.gz"
    done = gdir / ".complete.json"

    if force_refresh:
        logging.warning("Forcing cache refresh for assembly %s", accession)
        gz.unlink(missing_ok=True)
        done.unlink(missing_ok=True)

    if _cached_gzip_is_trusted(gz, done, accession):
        return gz

    # Reuse the mature v2 downloader, but retain only a CRC-validated compressed FASTA globally.
    # Two cache-build attempts protect against an interrupted/corrupted download or write.
    last_error = ""
    for cache_attempt in range(1, 3):
        tmp_root = cache_root / "_download_tmp" / f"{safe_name(accession)}_{os.getpid()}_{cache_attempt}"
        shutil.rmtree(tmp_root, ignore_errors=True)
        tmp_root.mkdir(parents=True, exist_ok=True)
        try:
            logging.info("Downloading genome %s to repair/build shared cache (attempt %d/2)",
                         accession, cache_attempt)
            fna = download_genome(accession, tmp_root, datasets_exe, retries=retries,
                                  backoff=backoff, ftp_fallback=ftp_fallback)
            _gzip_file(fna, gz)
            ok, why = _validate_gzip_file(gz)
            if not ok:
                last_error = why
                logging.warning("Newly written gzip failed CRC validation for %s: %s", accession, why)
                gz.unlink(missing_ok=True)
                done.unlink(missing_ok=True)
                continue

            meta = {
                "accession": accession,
                "organism": row.get("Organism Name", ""),
                "compressed_bytes": int(gz.stat().st_size),
                "panel_version": CETACEAN_PANEL_VERSION,
                "created": time.strftime("%Y-%m-%dT%H:%M:%S"),
                **_cache_validation_fingerprint(gz),
            }
            _atomic_write_json(done, meta)
            return gz
        except Exception as e:
            last_error = f"{type(e).__name__}: {e}"
            logging.warning("Genome cache build failed for %s attempt %d/2: %s",
                            accession, cache_attempt, last_error)
            gz.unlink(missing_ok=True)
            done.unlink(missing_ok=True)
            if cache_attempt >= 2:
                raise
        finally:
            shutil.rmtree(tmp_root, ignore_errors=True)

    raise RuntimeError(f"Could not build a valid shared genome cache for {accession}: {last_error}")


def materialize_genome(gz: Path, scratch_root: Path, accession: str) -> Path:
    """Atomically decompress a validated genome; never leave a partial FASTA as usable output."""
    scratch_root.mkdir(parents=True, exist_ok=True)
    out = scratch_root / f"{safe_name(accession)}.{os.getpid()}.fna"
    tmp = out.with_name(out.name + ".part")
    out.unlink(missing_ok=True)
    tmp.unlink(missing_ok=True)
    try:
        with gzip.open(gz, "rb") as inp, open(tmp, "wb") as dst:
            shutil.copyfileobj(inp, dst, length=8 * 1024 * 1024)
        tmp.replace(out)
        return out
    except (gzip.BadGzipFile, EOFError, OSError) as e:
        tmp.unlink(missing_ok=True)
        out.unlink(missing_ok=True)
        raise CorruptGenomeCacheError(
            f"Cached genome {accession} failed decompression/CRC validation: {gz} | "
            f"{type(e).__name__}: {e}"
        ) from e


def _tip_for_slot(df: pd.DataFrame, slot: str) -> Optional[str]:
    g = df[df["Panel Slot"] == slot]
    if g.empty:
        return None
    return str(g.iloc[0]["Species Key"])


def _qnewick(s: str) -> str:
    return "'" + str(s).replace("'", "''") + "'"


def _clade_newick(children: Sequence[Optional[str]], label: str) -> Optional[str]:
    kids = [x for x in children if x]
    if not kids:
        return None
    if len(kids) == 1:
        # Retain a named unary clade. Bio.Phylo accepts it and it preserves branch semantics.
        return f"({kids[0]}){safe_name(label)}"
    return "(" + ",".join(kids) + ")" + safe_name(label)


def build_cetacean_analysis_tree(panel: pd.DataFrame, outpath: Path) -> Path:
    """Build a conservative high-level topology for the selected panel.

    The PRIMARY tree is produced simply by passing the PRIMARY subset. Passing the full
    panel additionally places validation-only Platanistidae/Lipotidae/Pontoporiidae tips.
    Fine relationships among the non-platanistoid river-dolphin lineages are represented
    conservatively so they cannot create a false cetacean-stem event.
    """
    tip = lambda slot: (_qnewick(_tip_for_slot(panel, slot)) if _tip_for_slot(panel, slot) else None)

    bovidae = _clade_newick([tip("land_bovid"), tip("land_caprine")], "Bovidae")
    ruminants = _clade_newick([tip("land_cervid"), bovidae], "Ruminantia")
    hippos = _clade_newick([tip("land_hippo_common"), tip("land_hippo_pygmy")], "Hippopotamidae")

    rorquals = _clade_newick([tip("mysticeti_rorqual_1"), tip("mysticeti_rorqual_2")], "Balaenopteridae")
    balaenopteroidea = _clade_newick([tip("mysticeti_gray"), rorquals], "Balaenopteroidea")
    mysticeti = _clade_newick([tip("mysticeti_balaenid"), balaenopteroidea], "Mysticeti")

    physeteroidea = _clade_newick([tip("odontoceti_physeter"), tip("odontoceti_kogia")], "Physeteroidea")
    ziphiid = tip("odontoceti_ziphiid")
    platanistid = tip("validation_platanistid")

    # Inioidea and Lipotidae are validation-enhanced when those older assemblies exist.
    # A small polytomy inside Delphinida is deliberate: exact fine-scale placement is not
    # needed for the cetacean-stem question and should not overstate confidence.
    inioidea = _clade_newick([tip("odontoceti_inia"), tip("validation_pontoporiid")], "Inioidea")
    monophoc = _clade_newick([
        tip("odontoceti_monodontid"),
        tip("odontoceti_phocoenid_1"),
        tip("odontoceti_phocoenid_2"),
    ], "Monodontoidea")
    delphinids = _clade_newick([
        tip("odontoceti_delphinid_1"),
        tip("odontoceti_delphinid_2"),
        tip("odontoceti_delphinid_3"),
    ], "Delphinidae")
    delphinoidea = _clade_newick([monophoc, delphinids], "Delphinoidea")
    delphinida = _clade_newick([tip("validation_lipotid"), inioidea, delphinoidea], "Delphinida")
    ziph_delph = _clade_newick([ziphiid, delphinida], "Ziphiidae_plus_Delphinida")
    non_physeteroid = _clade_newick([platanistid, ziph_delph], "NonPhyseteroidOdontoceti")
    odontoceti = _clade_newick([physeteroidea, non_physeteroid], "Odontoceti")

    cetacea = _clade_newick([mysticeti, odontoceti], "Cetacea")
    whippomorpha = _clade_newick([hippos, cetacea], "Whippomorpha")
    crown_arti = _clade_newick([ruminants, whippomorpha], "Cetruminantia")
    suina_plus = _clade_newick([tip("land_suina"), crown_arti], "Artiofabula")
    root = _clade_newick([tip("land_tylopoda"), suina_plus], "Cetartiodactyla")
    if not root:
        raise RuntimeError("Could not build cetacean panel tree")
    outpath.parent.mkdir(parents=True, exist_ok=True)
    outpath.write_text(root + ";\n")
    return outpath

def _slot_members(panel: pd.DataFrame, *, role: Optional[str] = None,
                  suborder: Optional[str] = None, clade: Optional[str] = None) -> set:
    d = panel
    if role is not None:
        d = d[d["Panel Role"] == role]
    if suborder is not None:
        d = d[d["Panel Suborder"] == suborder]
    if clade is not None:
        d = d[d["Panel Clade"] == clade]
    return set(d["Species Key"].astype(str))


def reset_pre_msa_event_evidence(results: List[Dict[str, Any]]) -> int:
    """Reconstruct event tiers from primary gene-centered evidence before MSA refinement.

    v3.10 persisted MSA-driven downgrades into result JSONs. A resumed v3.12 run must therefore
    restore the pre-MSA tier from local geometry/realignment, miniprot, exact codon validation and
    truly independent assembly replication before applying the corrected corroborative MSA logic.
    """
    changed=0
    for r in results or []:
        mp=r.get("miniprot",{}) or {}
        for e in r.get("events",[]) or []:
            old=str(e.get("event_evidence_level","") or "E1_CANDIDATE")
            et=str(e.get("event_type","") or "")
            true_e4=(old=="E4_REPLICATED" and truthy(e.get("independent_assembly_replication")) and truthy(e.get("replication_independence_verified")))
            if true_e4:
                base="E4_REPLICATED"
            else:
                base=_baseline_event_level_without_replication(e)
                if et=="probable_exon_deletion":
                    mp_cov=_as_float(mp.get("protein_coverage"),float("nan")); mp_fc=_as_int(mp.get("frameshift_count"),0) or 0; mp_sc=_as_int(mp.get("stop_codon_count"),0) or 0
                    mp_ok=str(mp.get("status",""))=="OK" and truthy(mp.get("selected_locus_supported",False))
                    if mp_ok and math.isfinite(mp_cov) and mp_cov>=0.95 and mp_fc==0 and mp_sc==0:
                        base="E2_SUPPORTED"
            e["event_evidence_level"]=base
            e["loss_support_event"]=bool(_event_evidence_rank(base)>=3 and _event_can_support_loss_after_replication(e))
            # All post-local comparative fields are recalculated below.  A resume/report-only
            # run must not let stale MSA, ancestral-locus, or close-relative vetoes influence the
            # first polarization pass before those layers have been recomputed.
            for k in list(e.keys()):
                ks = str(k)
                if ks.startswith("msa_") or ks.startswith("ancestral_alignment_") or ks.startswith("cross_species_"):
                    e.pop(k,None)
            if old!=base: changed+=1
    return changed


def apply_cross_species_event_polarization(results: List[Dict[str, Any]], annotation_df: pd.DataFrame,
                                           panel: pd.DataFrame) -> pd.DataFrame:
    """Use high-confidence intact outgroups to polarize normalized event alleles.

    This catches reference-private insertions/deletions that otherwise look like a shared event in
    every non-reference species. The function never turns an in-frame variant into loss evidence.
    It can, however, strengthen a locally supported frameshift when the exact normalized allele is
    independently reproduced in a coherent clade and is absent from multiple callable intact
    outgroups.
    """
    panel_map = {str(x.get("Species Key", "")): x for x in panel.to_dict(orient="records")}
    result_map = {str(r.get("species_key", "")): r for r in results if r.get("species_key")}
    anchors = set()
    if annotation_df is not None and not annotation_df.empty:
        for a in annotation_df.to_dict(orient="records"):
            sp = str(a.get("species_key", ""))
            intact = truthy(a.get("annotation_can_veto_loss", False))
            conc = str(a.get("selected_locus_annotation_concordance", ""))
            ident = _as_float(a.get("selected_locus_annotation_identity"), float("nan"))
            pr = panel_map.get(sp, {}) or {}
            # Ancestral polarization must use non-cetacean anchors. A predicted intact
            # cetacean transcript may be useful as a within-species conflict signal, but
            # it cannot define the ancestral allele for a hypothesized cetacean loss.
            if intact and conc == "CONCORDANT" and (not math.isfinite(ident) or ident >= 0.90) and str(pr.get("Panel Role", "")) != "cetacean":
                anchors.add(sp)
    groups = defaultdict(list)
    for r in results:
        sp = str(r.get("species_key", ""))
        for e in r.get("events", []) or []:
            key = str(e.get("normalized_event_key", "") or "")
            if not key:
                try: key = event_signature(pd.Series(e))
                except Exception: continue
            if _event_evidence_rank(e.get("event_evidence_level")) >= 1:
                groups[key].append((sp, e))

    rows=[]
    for key, members in groups.items():
        carriers=sorted(set(sp for sp,_ in members))
        sample_event=members[0][1]
        exi=_as_int(sample_event.get("exon_index"))
        callable_anchors=[]
        for sp in sorted(anchors):
            r=result_map.get(sp,{})
            ex=next((x for x in (r.get("exons",[]) or []) if _as_int(x.get("exon_index"))==exi), None) if exi else None
            if exi is None or (ex and str(ex.get("confidence")) in {"HIGH","MEDIUM"} and _as_float(ex.get("coverage"),0.0)>=0.70):
                callable_anchors.append(sp)
        anchor_carriers=sorted(set(carriers)&set(callable_anchors))
        noncarrier_anchors=sorted(set(callable_anchors)-set(carriers))
        roles={str((panel_map.get(sp,{}) or {}).get("Panel Role","")) for sp in carriers}
        suborders={str((panel_map.get(sp,{}) or {}).get("Panel Suborder","")) for sp in carriers if (panel_map.get(sp,{}) or {}).get("Panel Suborder")}
        clades={str((panel_map.get(sp,{}) or {}).get("Panel Clade","")) for sp in carriers if (panel_map.get(sp,{}) or {}).get("Panel Clade")}
        coherent = ((len(clades)==1 and len(carriers)>=2) or (len(suborders)==1 and len(carriers)>=2) or (roles=={"cetacean"} and len(carriers)>=3))
        disruptive=truthy(sample_event.get("gene_disrupting"))
        inframe=("inframe" in str(sample_event.get("event_type",""))) or not disruptive
        if inframe:
            pol="REAL_VARIANT_NONDISRUPTIVE" if any(_event_evidence_rank(e.get("event_evidence_level"))>=3 for _,e in members) else "NONDISRUPTIVE_CANDIDATE"
        elif len(anchor_carriers)>=1:
            # A frameshift/stop allele that is observed in a species with an independently
            # intact, concordant coding annotation is internally contradictory. Treat it as
            # alignment/transcript-placement noise until read-level or truly independent
            # assembly evidence resolves the conflict. One confirmed intact carrier is enough.
            pol="PRESENT_IN_CONFIRMED_INTACT_CARRIER"
        elif len(noncarrier_anchors)>=2 and coherent:
            pol="DERIVED_CLADE_SUPPORTED"
        elif len(noncarrier_anchors)>=2:
            pol="DERIVED_SINGLE_OR_SCATTERED"
        else:
            pol="ANCESTRAL_POLARIZATION_UNRESOLVED"

        for sp,e in members:
            e["ancestral_polarization"] = pol
            e["callable_intact_outgroup_count"] = len(callable_anchors)
            e["intact_outgroup_carrier_count"] = len(anchor_carriers)
            e["intact_outgroup_noncarrier_count"] = len(noncarrier_anchors)
            e["phylogenetic_exact_event_carrier_count"] = len(carriers)
            e["phylogenetic_exact_event_carriers"] = ";".join(carriers)
            e["phylogenetic_event_coherent"] = coherent
            if inframe:
                e["loss_support_event"] = False
            elif pol == "PRESENT_IN_CONFIRMED_INTACT_CARRIER":
                truly_replicated = (
                    str(e.get("event_evidence_level","")) == "E4_REPLICATED"
                    and truthy(e.get("independent_assembly_replication"))
                    and truthy(e.get("replication_independence_verified"))
                )
                if not truly_replicated:
                    e["loss_support_event"] = False
                    if _event_evidence_rank(e.get("event_evidence_level")) >= 3:
                        e["event_evidence_level"] = "E2_SUPPORTED"
                msg = ("exact allele occurs in a high-confidence non-cetacean intact, locus-concordant species; "
                       + ("genuine independent replication is retained as an annotation conflict, not automatic loss"
                          if truly_replicated else
                          "without genuine independent replication it is capped as supporting/noise evidence rather than a disabling lesion"))
                prev = str(e.get("event_adjudication_reason", "") or "")
                if msg not in prev:
                    e["event_adjudication_reason"] = (prev + ("; " if prev else "") + msg)
            elif pol == "DERIVED_CLADE_SUPPORTED" and _event_evidence_rank(e.get("event_evidence_level")) == 2:
                # Promotion requires independent local DNA support in this species. Sharing alone
                # never upgrades a raw BLAST gap.
                if truthy(e.get("local_realign_validated")) or truthy(e.get("direct_local_validated")):
                    e["event_evidence_level"] = "E3_VALIDATED"
                    e["loss_support_event"] = bool(truthy(e.get("gene_disrupting")) and truthy(e.get("central_cds_event", True)))
                    e["event_adjudication_reason"] = str(e.get("event_adjudication_reason", "")) + "; exact normalized allele independently recurs in a coherent clade and is absent from >=2 callable intact outgroups"
            # v3.14 post-local vetoes are causal, not existence claims.  The allele may remain
            # E3/E4 as a real genomic variant while being forbidden from acting as standalone
            # gene-loss evidence when either the multi-reference event alignment is poor/conflicted
            # or a close relative demonstrates that the allele is non-causal.
            if truthy(e.get("ancestral_alignment_loss_veto", False)):
                e["loss_support_event"] = False
                _append_reason_once(e, "event_adjudication_reason",
                                    "multi-reference ancestral event-window alignment vetoes this allele as standalone gene-loss evidence")
            if truthy(e.get("cross_species_loss_veto", False)):
                e["loss_support_event"] = False
                _append_reason_once(e, "event_adjudication_reason",
                                    "close-relative flank/lesion reconciliation vetoes this allele as standalone gene-loss evidence")
            rows.append({
                "species_key":sp,"normalized_event_key":key,"event_type":e.get("event_type"),
                "event_evidence_level":e.get("event_evidence_level"),"loss_support_event":e.get("loss_support_event"),
                "ancestral_polarization":pol,"callable_intact_outgroups":len(callable_anchors),
                "intact_outgroup_carriers":len(anchor_carriers),"exact_carrier_count":len(carriers),
                "exact_carriers":";".join(carriers),"phylogenetic_coherent":coherent,
            })
    return pd.DataFrame(rows)



MSA_EVENT_SCHEMA = "v3.14-multispecies-event-consensus-v4"


def _msa_clean_aligned_nt(seq: str) -> str:
    """Keep MACSE alignment columns while making residual FS symbols explicit unknowns."""
    return str(seq or "").upper().replace("U", "T").replace("?", "N")


def _msa_ref_position_map(aligned_ref: str) -> Dict[int, int]:
    """Map 1-based ungapped primary-reference CDS coordinates to alignment columns."""
    out = {}; p = 0
    for col, ch in enumerate(str(aligned_ref)):
        if ch in DNA:
            p += 1; out[p] = col
    return out


def _msa_column_bounds(posmap: Dict[int,int], start_pos: int, end_pos: int) -> Optional[Tuple[int,int]]:
    if not posmap or start_pos not in posmap:
        return None
    end_pos=max(start_pos,end_pos)
    have=[p for p in range(start_pos,end_pos+1) if p in posmap]
    if not have: return None
    return min(posmap[p] for p in have), max(posmap[p] for p in have)+1


def _msa_ungap(seq: str) -> str:
    return ''.join(c for c in str(seq).upper() if c in DNA_N)


def _msa_pairwise_expected_indel(anchor_seq: str, target_seq: str, expected_type: str,
                                  expected_len: int, center_anchor_nt: int, tolerance: int = 12) -> Tuple[bool,float]:
    """Ask whether one intact ortholog independently implies the same local target indel."""
    if not anchor_seq or not target_seq or expected_len <= 0:
        return False, float("nan")
    settings=[(2,-3,-5,-1),(2,-4,-6,-1),(1,-2,-4,-1)]
    hit=0; ids=[]
    for match,mismatch,opn,ext in settings:
        al=PairwiseAligner(); al.mode="global"; al.match_score=match; al.mismatch_score=mismatch
        al.open_gap_score=opn; al.extend_gap_score=ext
        try: aln=al.align(anchor_seq,target_seq)[0]
        except Exception: continue
        inds=_alignment_indels(aln,anchor_seq,target_seq)
        ids.append(_alignment_identity_from_coords(aln,anchor_seq,target_seq))
        near=[x for x in inds if str(x.get("type"))==expected_type and _as_int(x.get("length"),0)==expected_len and abs(_as_int(x.get("ref_pos0"),-9999)-center_anchor_nt)<=tolerance]
        if near: hit+=1
    ident=min([x for x in ids if math.isfinite(x)], default=float("nan"))
    return hit>=2, ident


def _msa_high_confidence_outgroups(annotation_df: pd.DataFrame, panel: pd.DataFrame,
                                    results: List[Dict[str,Any]], available: set) -> List[str]:
    """Pick robust non-cetacean ancestral anchors for event polarization.

    Prefer terrestrial high-confidence intact annotations, but also admit annotation-poor species
    with near-complete recovery plus a clean locus-supported miniprot model. Hippopotamids are
    retained as near-outgroup context but are deliberately excluded from the core ancestral anchor
    set because they are the sister lineage to Cetacea and may share lineage-specific changes.
    """
    pmap={str(r.get("Species Key","")):r for r in panel.to_dict(orient="records")}
    rmap={str(r.get("species_key","")):r for r in results}
    amap=annotation_df.set_index("species_key",drop=False).to_dict(orient="index") if annotation_df is not None and not annotation_df.empty else {}
    anchors=[]
    for sp in sorted(available):
        pr=pmap.get(sp,{})
        if str(pr.get("Panel Role",""))=="cetacean": continue
        if sp in {"Hippopotamus amphibius","Hexaprotodon liberiensis"}: continue
        rr=rmap.get(sp,{})
        if rr.get("status")!="ok": continue
        # Never use a species carrying a validated loss-support lesion as an ancestral anchor.
        if any(truthy(e.get("loss_support_event")) and _event_evidence_rank(e.get("event_evidence_level"))>=3 for e in rr.get("events",[]) or []):
            continue
        a=amap.get(sp,{})
        intact=truthy(a.get("annotation_can_veto_loss",False))
        conc=str(a.get("selected_locus_annotation_concordance","")); ident=_as_float(a.get("selected_locus_annotation_identity"),float("nan"))
        ann_ok=bool(intact and conc=="CONCORDANT" and (not math.isfinite(ident) or ident>=0.85))
        ex=rr.get("exons",[]) or []; callable_n=sum(1 for x in ex if str(x.get("confidence")) in {"HIGH","MEDIUM"} and _as_float(x.get("coverage"),0.0)>=0.70)
        callable_frac=callable_n/max(1,len(ex))
        mp=rr.get("miniprot",{}) or {}; mp_ok=(str(mp.get("status",""))=="OK" and truthy(mp.get("selected_locus_supported",False)) and not truthy(mp.get("orthology_ambiguous",False)) and not truthy(mp.get("orthology_conflict",False)) and (_as_int(mp.get("frameshift_count"),0) or 0)==0 and (_as_int(mp.get("stop_codon_count"),0) or 0)==0)
        mp_cov=_as_float(mp.get("protein_coverage"),float("nan")); mp_ident=_as_float(mp.get("protein_identity"),float("nan"))
        model_ok=bool(callable_frac>=0.90 and mp_ok and (not math.isfinite(mp_cov) or mp_cov>=0.90) and (not math.isfinite(mp_ident) or mp_ident>=0.70))
        if ann_ok or model_ok:
            anchors.append(sp)
    return anchors


def build_event_consensus_msa(outdir: Path, ref_cds: str, results: List[Dict[str,Any]],
                              annotation_df: pd.DataFrame, panel: pd.DataFrame, macse_exe: str,
                              *, max_refine_iter: int = 3) -> Dict[str,Any]:
    """Build a dedicated ortholog MSA for event adjudication.

    This alignment is deliberately separate from the HyPhy alignment. It includes the primary
    reference CDS as an explicit coordinate anchor and retains all usable orthologs. Its purpose
    is ancestral-state/event polarization and leave-one-reference-out consistency, not dN/dS.
    """
    mdir=outdir/"selection_and_timing"/"macse_event_consensus"; mdir.mkdir(parents=True,exist_ok=True)
    ann_map=annotation_df.set_index("species_key",drop=False).to_dict(orient="index") if annotation_df is not None and not annotation_df.empty else {}
    used={"PRIMARY_REFERENCE"}; name_map={}; records=[("PRIMARY_REFERENCE",_clean_raw_cds_for_macse(ref_cds))]
    src_rows=[]
    for r in results:
        if r.get("status")!="ok": continue
        sp=str(r.get("species_key","")); ann=ann_map.get(sp,{})
        seq=_clean_raw_cds_for_macse(str(r.get("target_cds_raw","") or "")); source="reconstructed_raw_CDS"
        intact=truthy(ann.get("annotation_can_veto_loss",False))
        conc=str(ann.get("selected_locus_annotation_concordance",""))
        if intact and conc=="CONCORDANT":
            ap=Path(str(ann.get("annotation_cds_fasta",""))) if ann.get("annotation_cds_fasta") else None
            aseq=_clean_raw_cds_for_macse(_load_single_fasta_sequence(ap)) if ap and ap.exists() else ""
            if len(aseq)>=90: seq=aseq; source="NCBI_concordant_annotation_CDS"
        if len(seq)<90: continue
        base=re.sub(r"[^A-Za-z0-9_]","_",sp.replace(" ","_"))[:30] or "taxon"; nm=base; k=2
        while nm in used: nm=(base[:25]+f"_{k}")[:30]; k+=1
        used.add(nm); name_map[sp]=nm; records.append((nm,seq))
        src_rows.append({"species_key":sp,"msa_name":nm,"sequence_source":source,"input_nt":len(seq)})
    if len(records)<8: raise RuntimeError("Too few ortholog CDS sequences for multi-species event MSA")
    inp=mdir/"orthologs_plus_primary_reference.fasta"; _write_fasta_records(inp,records)
    raw_nt=mdir/"ortholog_event_MSA_NT.fasta"; raw_aa=mdir/"ortholog_event_MSA_AA.fasta"
    cmd=_macse_prefix(macse_exe)+["-prog","alignSequences","-seq",str(inp),"-out_NT",str(raw_nt),"-out_AA",str(raw_aa),"-max_refine_iter",str(max(0,int(max_refine_iter)))]
    cp=_macse_run(cmd,mdir/"macse_event_alignment.log")
    if cp.returncode!=0 or not raw_nt.exists(): raise RuntimeError(f"MACSE event-consensus alignment failed ({cp.returncode})")
    amap={k:_msa_clean_aligned_nt(v) for k,v in _read_fasta_map(raw_nt).items()}
    if "PRIMARY_REFERENCE" not in amap: raise RuntimeError("Primary reference missing from event MSA")
    Ls={len(v) for v in amap.values()}
    if len(Ls)!=1: raise RuntimeError("Unequal sequence lengths in event MSA")
    available=set(name_map)
    anchors=_msa_high_confidence_outgroups(annotation_df,panel,results,available)
    status={"status":"COMPLETED","schema":MSA_EVENT_SCHEMA,"species_count":len(name_map),"alignment_columns":len(amap["PRIMARY_REFERENCE"]),"intact_outgroup_count":len(anchors),"intact_outgroups":";".join(anchors),"command":" ".join(map(str,cmd))}
    pd.DataFrame(src_rows).to_csv(mdir/"sequence_sources.tsv",sep="\t",index=False)
    pd.DataFrame([{"species_key":sp,"msa_name":nm,"is_intact_outgroup":sp in anchors} for sp,nm in name_map.items()]).to_csv(mdir/"species_name_map.tsv",sep="\t",index=False)
    pd.DataFrame([status]).to_csv(mdir/"status.tsv",sep="\t",index=False)
    return {"alignment":amap,"name_map":name_map,"intact_outgroups":anchors,"status":status,"raw_nt":str(raw_nt)}


def _event_mrca_purity(tree_path: Path, carriers: Sequence[str], eligible: set) -> Tuple[float,int,int,str]:
    carr=set(map(str,carriers)) & set(eligible)
    if not carr or not tree_path.exists(): return float("nan"),0,0,""
    try: tree=Phylo.read(str(tree_path),"newick")
    except Exception: return float("nan"),0,0,""
    tips={str(t.name):t for t in tree.get_terminals()}
    objs=[tips[x] for x in carr if x in tips]
    if not objs: return float("nan"),0,0,""
    cl=objs[0] if len(objs)==1 else tree.common_ancestor(objs)
    desc={str(t.name) for t in cl.get_terminals()} & set(eligible)
    purity=len(carr & desc)/max(1,len(desc))
    return purity,len(carr & desc),len(desc),_v32_node_label(cl)


def refine_events_with_multispecies_msa(outdir: Path, results: List[Dict[str,Any]], ref_cds: str,
                                        msa: Dict[str,Any], primary_tree_path: Path,
                                        *, min_intact_outgroups: int = 3,
                                        min_multiref_agreement: float = 0.75,
                                        min_flank_identity: float = 0.80,
                                        min_clade_purity: float = 0.67,
                                        window_nt: int = 75) -> pd.DataFrame:
    """Corroborate exact events with a multi-species ortholog MSA.

    v3.12 retains the v3.11 correction: absence of MSA support is *not* equivalent to contradiction. The MSA may
    promote an E2 event only when independent genomic evidence already exists, but it never
    downgrades an E3/E4 event merely because cross-species alignment placement is ambiguous.
    Explicit conflicts are recorded for audit and can suppress loss support only when a clean,
    independently intact gene model/annotation also contradicts the lesion.
    """
    amap=msa.get("alignment",{}) or {}; nmap=msa.get("name_map",{}) or {}; anchors=[x for x in msa.get("intact_outgroups",[]) if x in nmap]
    refaln=amap.get("PRIMARY_REFERENCE",""); posmap=_msa_ref_position_map(refaln); eligible=set(nmap)
    rmap={str(r.get("species_key","")):r for r in results}
    groups=defaultdict(set)
    for r in results:
        sp=str(r.get("species_key",""))
        for e in r.get("events",[]) or []:
            key=str(e.get("normalized_event_key","") or "")
            if key and _event_evidence_rank(e.get("event_evidence_level"))>=1: groups[key].add(sp)
    rows=[]
    for r in results:
        sp=str(r.get("species_key","")); tname=nmap.get(sp); tseq=amap.get(tname,"") if tname else ""
        ann=r.get("annotation_audit",{}) or {}; mp=r.get("miniprot",{}) or {}
        clean_intact_conflict=bool((truthy(ann.get("annotation_can_veto_loss",False)) and str(ann.get("selected_locus_annotation_concordance",""))=="CONCORDANT") or
                                  (str(mp.get("status",""))=="OK" and truthy(mp.get("selected_locus_supported",False)) and (_as_int(mp.get("frameshift_count"),0) or 0)==0 and (_as_int(mp.get("stop_codon_count"),0) or 0)==0 and (_as_float(mp.get("protein_coverage"),0.0)>=0.90)))
        for e in r.get("events",[]) or []:
            et=str(e.get("event_type","")); old=str(e.get("event_evidence_level","") or "E1_CANDIDATE"); oldrank=_event_evidence_rank(old)
            key=str(e.get("normalized_event_key","") or event_signature(pd.Series(e)))
            cp=_as_int(e.get("cds_pos")); ln=abs(_as_int(e.get("length"),0) or 0)
            e["msa_event_schema"]=MSA_EVENT_SCHEMA; e["msa_event_tested"]=False; e["msa_explicit_conflict"]=False
            if not tname or not tseq or not cp or cp not in posmap or len(anchors)<int(min_intact_outgroups):
                e["msa_event_reason"]="MSA event test unavailable: target/reference coordinate or sufficient high-confidence intact orthologs missing"
                rows.append({"species_key":sp,"event_key":key,"event_type":et,"pre_msa_level":old,"post_msa_level":old,"msa_tested":False,"reason":e["msa_event_reason"]}); continue
            start=max(1,cp-int(window_nt)); end=min(len(ref_cds),cp+max(ln,3)+int(window_nt)); bounds=_msa_column_bounds(posmap,start,end)
            if not bounds:
                e["msa_event_reason"]="MSA reference window could not be mapped"; continue
            c0,c1=bounds; tw=_msa_ungap(tseq[c0:c1]); evcol=posmap[cp]
            carriers=sorted(groups.get(key,set())); purity,ncar,ndesc,mrca=_event_mrca_purity(primary_tree_path,carriers,eligible)
            phylo_ok=(len(carriers)>=2 and math.isfinite(purity) and purity>=float(min_clade_purity))
            # Local flank conservation to intact-outgroup majority.
            matches=tot=0
            for col in range(c0,c1):
                if abs(col-evcol)<=6: continue
                bs=[amap[nmap[a]][col] for a in anchors if nmap.get(a) in amap and amap[nmap[a]][col] in DNA]
                tb=tseq[col] if col<len(tseq) else 'N'
                if len(bs)<int(min_intact_outgroups) or tb not in DNA: continue
                maj=Counter(bs).most_common(1)[0][0]; tot+=1; matches+=int(tb==maj)
            flank_ident=matches/tot if tot else float("nan")
            # Intact anchors supporting primary-reference bases at the event interval.
            ev_end=cp+max(1,ln)-1 if "deletion" in et else cp+2 if et in {"premature_stop","start_lost","stop_lost"} else cp
            eb=_msa_column_bounds(posmap,cp,min(len(ref_cds),ev_end)); ancestral=[]
            if eb:
                for col in range(eb[0],eb[1]):
                    rb=refaln[col]
                    if rb not in DNA: continue
                    bs=[amap[nmap[a]][col] for a in anchors if nmap.get(a) in amap and amap[nmap[a]][col] in DNA]
                    if len(bs)>=int(min_intact_outgroups): ancestral.append(sum(x==rb for x in bs)/len(bs))
            ancestral_support=statistics.mean(ancestral) if ancestral else float("nan")
            agree=float("nan"); informative_n=0; explicit_noevent_n=0; support_n=0
            expected_type="insertion" if "insertion" in et else "deletion" if ("deletion" in et and et!="probable_exon_deletion") else ""
            if expected_type and ln:
                vals=[]
                for asp in anchors:
                    aseq=amap.get(nmap.get(asp,""),"")
                    if not aseq: continue
                    aw=_msa_ungap(aseq[c0:c1]); center=sum(1 for ch in aseq[c0:evcol] if ch in DNA_N)
                    ok,ident=_msa_pairwise_expected_indel(aw,tw,expected_type,ln,center)
                    if math.isfinite(ident) and ident>=0.80:
                        informative_n+=1; support_n+=int(ok); explicit_noevent_n+=int(not ok); vals.append(bool(ok))
                agree=(support_n/informative_n) if informative_n else float("nan")
            e.update({"msa_event_tested":True,"msa_intact_outgroup_count":len(anchors),"msa_intact_outgroups":";".join(anchors),
                      "msa_multireference_support_count":support_n,"msa_multireference_test_count":informative_n,
                      "msa_multireference_agreement":agree,"msa_ancestral_reference_support":ancestral_support,
                      "msa_flank_consensus_identity":flank_ident,"msa_phylogenetic_clade_purity":purity,"msa_phylogenetic_mrca":mrca,
                      "msa_phylogenetic_coherent":phylo_ok})
            reason=[]
            # Exon absence and splice motifs are outside the reliable scope of CDS-MSA veto logic.
            if et=="probable_exon_deletion":
                reason.append("whole-exon deletion tier preserved; CDS MSA is contextual only and cannot veto assembled-interval/flanking-exon evidence")
            elif et.startswith("potential_splice_"):
                reason.append("coding-sequence MSA cannot independently validate an intronic splice motif; event tier preserved")
            elif et in {"premature_stop","start_lost","stop_lost"} and eb:
                cols=[posmap[p] for p in range(cp,min(cp+3,len(ref_cds)+1)) if p in posmap]
                tc=''.join(tseq[x] for x in cols) if len(cols)==3 else ''
                acods=[]
                for a in anchors:
                    ss=amap.get(nmap.get(a,''),''); c=''.join(ss[x] for x in cols) if ss and len(cols)==3 else ''
                    if len(c)==3 and set(c)<=DNA: acods.append(c)
                maj=Counter(acods).most_common(1)[0][0] if acods else ''; refcod=ref_cds[cp-1:cp+2] if cp+1<=len(ref_cds) else ''
                derived=str(e.get("direct_target_codon","") or e.get("alt_codon_seq","") or e.get("normalized_derived_allele","") or '')
                informative=bool(len(tc)==3 and set(tc)<=DNA and len(maj)==3 and set(maj)<=DNA and len(refcod)==3 and set(refcod)<=DNA)
                codon_ok=bool(informative and derived and tc==derived and maj==refcod)
                e["msa_target_codon"]=tc; e["msa_intact_outgroup_consensus_codon"]=maj; e["msa_exact_codon_support"]=codon_ok
                if codon_ok: reason.append("exact disruptive codon is corroborated by the ortholog MSA while intact anchors retain the ancestral/reference codon")
                elif informative and derived and tc!=derived:
                    e["msa_explicit_conflict"]=True; reason.append("MSA target codon explicitly disagrees with the projected disruptive codon; genomic tier preserved but conflict flagged")
                    if clean_intact_conflict: e["loss_support_event"]=False
                else: reason.append("codon MSA is uninformative; genomic event tier preserved")
            elif expected_type and ln:
                multiref_ok=math.isfinite(agree) and agree>=float(min_multiref_agreement)
                anc_ok=(not math.isfinite(ancestral_support)) or ancestral_support>=0.60
                flank_ok=math.isfinite(flank_ident) and flank_ident>=float(min_flank_identity)
                carrier_ok=(len(carriers)<2) or phylo_ok
                independent_genomic=truthy(e.get("local_realign_validated")) or truthy(e.get("local_indel_validated")) or truthy(e.get("direct_local_validated"))
                if multiref_ok and anc_ok and flank_ok:
                    reason.append(f"{support_n}/{informative_n} informative intact anchors recover the same target-relative {expected_type}; ancestral context and flanks are compatible")
                    if oldrank==2 and independent_genomic and carrier_ok and truthy(e.get("gene_disrupting")) and truthy(e.get("central_cds_event",True)):
                        e["event_evidence_level"]="E3_VALIDATED"; e["loss_support_event"]=True
                        reason.append("E2 promoted to E3 because independent genomic evidence is corroborated by multi-reference MSA")
                else:
                    # Lack of agreement or low flank identity is ambiguity, not contradiction.
                    explicit_conflict=bool(informative_n>=int(min_intact_outgroups) and explicit_noevent_n/informative_n>=0.75 and math.isfinite(flank_ident) and flank_ident>=0.85)
                    if explicit_conflict:
                        e["msa_explicit_conflict"]=True; reason.append("most informative intact-anchor comparisons support no target indel; conflict flagged without erasing the genomic evidence tier")
                        if clean_intact_conflict: e["loss_support_event"]=False
                    else:
                        reason.append("multi-reference MSA is ambiguous/insufficient; genomic event tier preserved")
            else:
                reason.append("MSA retained for phylogenetic context; event type is not eligible for MSA-driven tier changes")
            if "inframe" in et or not truthy(e.get("gene_disrupting",False)):
                e["loss_support_event"]=False
            e["msa_event_reason"]='; '.join(reason)
            vals=[agree,ancestral_support,flank_ident,purity]; e["msa_event_consensus_score"]=statistics.mean([x for x in vals if math.isfinite(x)]) if any(math.isfinite(x) for x in vals) else float("nan")
            rows.append({"species_key":sp,"event_key":key,"event_type":et,"pre_msa_level":old,"post_msa_level":e.get("event_evidence_level",old),"loss_support_event":e.get("loss_support_event"),"msa_tested":True,"multiref_agreement":agree,"ancestral_reference_support":ancestral_support,"flank_identity":flank_ident,"clade_purity":purity,"mrca":mrca,"msa_explicit_conflict":e.get("msa_explicit_conflict",False),"reason":e["msa_event_reason"]})
    df=pd.DataFrame(rows); t=outdir/"tables"; t.mkdir(parents=True,exist_ok=True); df.to_csv(t/"msa_event_refinement.tsv",sep="\t",index=False)
    return df


def write_msa_event_consensus_report(outdir: Path, refinement: pd.DataFrame, msa: Dict[str,Any]) -> Path:
    p=outdir/"msa_event_consensus_report.html"; st=msa.get("status",{}) or {}
    parts=['<!doctype html><html><head><meta charset="utf-8"><title>Ortholog MSA event consensus</title><style>body{font-family:system-ui;margin:24px;color:#18202a}table{border-collapse:collapse;width:100%;font-size:12px}th,td{border:1px solid #ddd;padding:6px;vertical-align:top}th{background:#f2f4f7;position:sticky;top:0}.note{background:#eef6ff;padding:12px;border-left:4px solid #175cd3}</style></head><body>']
    parts.append('<h1>v3.12 multi-species ortholog MSA event consensus</h1>')
    parts.append('<div class="note">This layer uses the primary reference plus usable ortholog CDS sequences. It can veto MSA-discordant lesions and can promote E2→E3 only when independent genomic evidence already exists. It never turns an in-frame variant into loss evidence.</div>')
    parts.append(f'<p><b>High-confidence intact outgroups:</b> {html.escape(str(st.get("intact_outgroups","")))} &nbsp; <b>n=</b>{html.escape(str(st.get("intact_outgroup_count",0)))}</p>')
    if refinement is not None and not refinement.empty:
        cols=[c for c in ["species_key","event_key","event_type","pre_msa_level","post_msa_level","loss_support_event","msa_explicit_conflict","multiref_agreement","ancestral_reference_support","flank_identity","clade_purity","mrca","reason"] if c in refinement.columns]
        parts.append(refinement[cols].to_html(index=False,escape=True,border=0))
    parts.append('</body></html>'); p.write_text(''.join(parts),encoding='utf-8'); return p

ANCESTRAL_LOCUS_SCHEMA = "v3.14-multireference-ancestral-coding-locus-v1"
EVENT_ALIGNMENT_SCHEMA = "v3.14-event-window-alignment-v1"


def _ancestral_alignment_column_consensus(chars: Sequence[str], *, min_anchor_bases: int,
                                           min_consensus_fraction: float) -> Tuple[str, int, float, float]:
    """Return consensus state, informative anchor count, agreement, and gap fraction.

    A/C/G/T and alignment gap are treated as states; N/other symbols are missing.  A gap can be
    the consensus at an insertion/deletion column, which is important for detecting primary-
    reference-private indels.  Low-support columns become N rather than an invented ancestor.
    """
    informative = [str(x).upper() for x in chars if str(x).upper() in DNA or str(x) == "-"]
    if not informative:
        return "N", 0, float("nan"), float("nan")
    counts = Counter(informative)
    state, n = counts.most_common(1)[0]
    agreement = n / len(informative)
    gap_fraction = counts.get("-", 0) / len(informative)
    if len(informative) < int(min_anchor_bases) or agreement < float(min_consensus_fraction):
        state = "N"
    return state, len(informative), agreement, gap_fraction


def build_multireference_ancestral_locus(outdir: Path, ref_cds: str, msa: Dict[str, Any],
                                          *, min_anchor_bases: int = 3,
                                          min_consensus_fraction: float = 0.67) -> Dict[str, Any]:
    """Reconstruct a conservative pre-loss coding-locus proxy from multiple intact references.

    This is an event-adjudication reconstruction, not a claim of a statistically inferred whole-
    genome ancestral chromosome.  It uses only high-confidence intact non-cetacean anchors already
    selected for the ortholog MSA, preserves MACSE alignment columns, and emits N wherever the
    references do not agree strongly enough.  The aligned proxy therefore captures both ancestral
    bases and reference-relative indel columns around disruptive events.
    """
    mdir = outdir / "selection_and_timing" / "ancestral_locus"
    mdir.mkdir(parents=True, exist_ok=True)
    amap = msa.get("alignment", {}) or {}
    nmap = msa.get("name_map", {}) or {}
    anchors = [sp for sp in (msa.get("intact_outgroups", []) or []) if nmap.get(sp) in amap]
    refaln = str(amap.get("PRIMARY_REFERENCE", "") or "")
    if not refaln or len(anchors) < int(min_anchor_bases):
        status = {
            "status": "INSUFFICIENT_ANCHORS" if refaln else "UNAVAILABLE", "schema": ANCESTRAL_LOCUS_SCHEMA,
            "reason": (f"need at least {int(min_anchor_bases)} independently intact reference anchors; observed {len(anchors)}" if refaln else "event MSA unavailable"),
            "anchor_species": ";".join(anchors), "anchor_count": len(anchors),
            "min_anchor_bases": int(min_anchor_bases),
            "reference_coordinate_callable_fraction": 0.0,
            "reference_coordinate_high_confidence_fraction": 0.0,
            "informative_for_event_polarization": False,
        }
        pd.DataFrame([status]).to_csv(mdir / "status.tsv", sep="	", index=False)
        return {"status": status, "aligned_ancestral": "", "reference_coordinate_ancestral": "",
                "columns": pd.DataFrame(), "anchors": anchors}

    L = len(refaln)
    anchor_aln = {sp: str(amap[nmap[sp]]) for sp in anchors}
    if any(len(seq) != L for seq in anchor_aln.values()):
        raise RuntimeError("Unequal anchor sequence lengths in multi-reference ancestral reconstruction")

    aligned_ancestor = []
    rows = []
    ref_pos = 0
    refcoord = []
    for col in range(L):
        rb = refaln[col]
        if rb in DNA:
            ref_pos += 1
        state, ninf, agree, gapfrac = _ancestral_alignment_column_consensus(
            [anchor_aln[sp][col] for sp in anchors],
            min_anchor_bases=min_anchor_bases,
            min_consensus_fraction=min_consensus_fraction,
        )
        aligned_ancestor.append(state)
        if rb in DNA:
            refcoord.append(state if state in DNA else "N")
        rows.append({
            "alignment_column_1based": col + 1,
            "reference_position": ref_pos if rb in DNA else "",
            "reference_base": rb,
            "ancestral_aligned_state": state,
            "informative_anchor_count": ninf,
            "consensus_agreement": agree,
            "anchor_gap_fraction": gapfrac,
            "anchor_bases": ";".join(f"{sp}:{anchor_aln[sp][col]}" for sp in anchors),
        })
    coldf = pd.DataFrame(rows)
    anc_aln = "".join(aligned_ancestor)
    anc_ref = "".join(refcoord)
    ref_rows = coldf[coldf["reference_position"].astype(str) != ""].copy()
    callable_mask = ref_rows["ancestral_aligned_state"].astype(str).isin(list(DNA)) if not ref_rows.empty else pd.Series(dtype=bool)
    high_mask = (
        callable_mask
        & (pd.to_numeric(ref_rows["informative_anchor_count"], errors="coerce").fillna(0) >= int(min_anchor_bases))
        & (pd.to_numeric(ref_rows["consensus_agreement"], errors="coerce").fillna(0) >= 0.80)
    ) if not ref_rows.empty else pd.Series(dtype=bool)
    callable_frac = float(callable_mask.mean()) if len(callable_mask) else 0.0
    high_frac = float(high_mask.mean()) if len(high_mask) else 0.0
    mean_agree = float(pd.to_numeric(ref_rows.loc[callable_mask, "consensus_agreement"], errors="coerce").mean()) if callable_mask.any() else float("nan")

    _write_fasta_records(mdir / "multi_reference_ancestral_locus_alignment.fasta",
                         [("ANCESTRAL_MULTIREF_PROXY", anc_aln), ("PRIMARY_REFERENCE", refaln)]
                         + [(safe_name(sp), anchor_aln[sp]) for sp in anchors])
    _write_fasta_records(mdir / "multi_reference_ancestral_locus_reference_coords.fasta",
                         [("ANCESTRAL_MULTIREF_REFERENCE_COORDS", anc_ref),
                          ("PRIMARY_REFERENCE_CDS", ref_cds)])
    coldf.to_csv(mdir / "ancestral_locus_alignment_columns.tsv", sep="\t", index=False)
    informative = bool(len(anchors) >= int(min_anchor_bases) and callable_frac >= 0.70 and high_frac >= 0.60)
    status = {
        "status": "COMPLETED" if informative else "LOW_INFORMATION", "schema": ANCESTRAL_LOCUS_SCHEMA,
        "anchor_species": ";".join(anchors), "anchor_count": len(anchors),
        "alignment_columns": L, "reference_cds_nt": len(ref_cds),
        "reference_coordinate_callable_fraction": callable_frac,
        "reference_coordinate_high_confidence_fraction": high_frac,
        "mean_callable_consensus_agreement": mean_agree,
        "min_anchor_bases": int(min_anchor_bases),
        "min_consensus_fraction": float(min_consensus_fraction),
        "informative_for_event_polarization": informative,
        "interpretation": (
            "conservative multi-reference ancestral coding-locus proxy; N marks unresolved columns; "
            "aligned gaps are retained to diagnose reference-private or target-specific indels"
        ),
    }
    pd.DataFrame([status]).to_csv(mdir / "status.tsv", sep="\t", index=False)
    return {
        "status": status, "aligned_ancestral": anc_aln if informative else "",
        "reference_coordinate_ancestral": anc_ref if informative else "", "columns": coldf,
        "anchors": anchors, "anchor_alignment": anchor_aln,
        "reference_alignment": refaln if informative else "", "name_map": nmap,
    }


def _event_alignment_stats(target: str, ancestor: str, columns: Sequence[int],
                           support_by_col: Dict[int, float]) -> Dict[str, float]:
    anc_info = [c for c in columns if 0 <= c < len(ancestor) and ancestor[c] in DNA]
    callable_cols = [c for c in anc_info if c < len(target) and target[c] in DNA]
    matches = sum(1 for c in callable_cols if target[c] == ancestor[c])
    supports = [support_by_col.get(c, float("nan")) for c in anc_info]
    supports = [x for x in supports if math.isfinite(x)]
    return {
        "ancestral_informative_bases": len(anc_info),
        "target_callable_bases": len(callable_cols),
        "callable_fraction": len(callable_cols) / len(anc_info) if anc_info else float("nan"),
        "identity": matches / len(callable_cols) if callable_cols else float("nan"),
        "ancestral_support_mean": statistics.mean(supports) if supports else float("nan"),
    }


def _event_center_columns(posmap: Dict[int, int], event: Dict[str, Any], ref_len: int) -> List[int]:
    cp = _as_int(event.get("cds_pos"), None)
    if not cp:
        return []
    et = str(event.get("event_type", ""))
    ln = max(1, abs(_as_int(event.get("length"), 1) or 1))
    if et in {"premature_stop", "start_lost", "stop_lost"}:
        end = min(ref_len, cp + 2)
    elif "deletion" in et and et != "probable_exon_deletion":
        end = min(ref_len, cp + ln - 1)
    else:
        end = cp
    cols = [posmap[p] for p in range(cp, end + 1) if p in posmap]
    if not cols and cp in posmap:
        cols = [posmap[cp]]
    return sorted(set(cols))


def _event_alignment_quality_class(left: Dict[str, float], right: Dict[str, float], center_callable: float,
                                   *, min_flank_bases: int = 25,
                                   high_identity: float = 0.90,
                                   medium_identity: float = 0.80,
                                   min_callable_fraction: float = 0.75) -> str:
    def ok_side(x: Dict[str, float], ident: float, info: int, callable_min: float, support_min: float) -> bool:
        return bool(
            x.get("ancestral_informative_bases", 0) >= info
            and math.isfinite(x.get("identity", float("nan"))) and x["identity"] >= ident
            and math.isfinite(x.get("callable_fraction", float("nan"))) and x["callable_fraction"] >= callable_min
            and math.isfinite(x.get("ancestral_support_mean", float("nan"))) and x["ancestral_support_mean"] >= support_min
        )
    if not left.get("ancestral_informative_bases") and not right.get("ancestral_informative_bases"):
        return "UNRESOLVED"
    if ok_side(left, high_identity, int(min_flank_bases), 0.90, 0.75) and ok_side(right, high_identity, int(min_flank_bases), 0.90, 0.75) and center_callable >= 0.80:
        return "HIGH"
    med_info = max(10, int(math.ceil(min_flank_bases / 2)))
    if ok_side(left, medium_identity, med_info, min_callable_fraction, 0.60) and ok_side(right, medium_identity, med_info, min_callable_fraction, 0.60) and center_callable >= 0.50:
        return "MEDIUM"
    return "LOW"


def _alignment_window_ascii(species: str, event: Dict[str, Any], c0: int, c1: int,
                            ancestor: str, refaln: str, target: str,
                            anchors: Sequence[str], anchor_aln: Dict[str, str],
                            center_cols: Sequence[int], width: int = 100) -> str:
    """Human-readable aligned event window for embedding directly in the master report."""
    labels = [("ANCESTRAL_PROXY", ancestor), ("PRIMARY_REFERENCE", refaln)]
    labels += [(f"REF:{sp}", anchor_aln.get(sp, "")) for sp in anchors]
    labels.append((f"TARGET:{species}", target))
    labelw = min(34, max(18, max((len(x[0]) for x in labels), default=18)))
    pieces = []
    center_set = set(center_cols)
    for b0 in range(c0, c1, int(width)):
        b1 = min(c1, b0 + int(width))
        marker = ''.join('^' if col in center_set else ' ' for col in range(b0, b1))
        pieces.append(f"{'EVENT':<{labelw}}  {marker}")
        ancseg = ancestor[b0:b1]
        for label, seq in labels:
            seg = (seq[b0:b1] if seq else "")
            pieces.append(f"{label:<{labelw}}  {seg}")
            if label.startswith("TARGET:"):
                match = ''.join(
                    '|' if i < len(ancseg) and i < len(seg) and ancseg[i] in DNA and seg[i] in DNA and ancseg[i] == seg[i]
                    else 'x' if i < len(ancseg) and i < len(seg) and ancseg[i] in DNA and seg[i] in DNA and ancseg[i] != seg[i]
                    else ' '
                    for i in range(max(len(ancseg), len(seg)))
                )
                pieces.append(f"{'TARGET_vs_ANCESTOR':<{labelw}}  {match}")
        pieces.append("")
    return "\n".join(pieces).rstrip()


def build_event_window_alignment_quality(outdir: Path, results: List[Dict[str, Any]], ref_cds: str,
                                         msa: Dict[str, Any], ancestral: Dict[str, Any],
                                         *, window_nt: int = 90, min_flank_bases: int = 25,
                                         high_identity: float = 0.90,
                                         medium_identity: float = 0.80,
                                         min_callable_fraction: float = 0.75,
                                         min_multiref_agreement: float = 0.75) -> pd.DataFrame:
    """Audit every gene-disrupting event in an ancestral/multi-reference aligned window.

    For alignment-derived frameshift candidates, poor two-sided event alignment prevents the event
    from acting as standalone loss evidence unless it is genuinely E4 replicated.  Direct genomic
    stop/start/stop-loss calls and exon deletions are never erased merely because a coding MSA is
    weak; they receive a quality warning instead.  This keeps existence evidence separate from
    ancestral-polarization/alignment confidence.
    """
    tdir = outdir / "tables"; tdir.mkdir(parents=True, exist_ok=True)
    adir = outdir / "selection_and_timing" / "ancestral_locus" / "event_windows"
    adir.mkdir(parents=True, exist_ok=True)
    amap = msa.get("alignment", {}) or {}
    nmap = msa.get("name_map", {}) or {}
    anchors = list(ancestral.get("anchors", []) or [])
    anchor_aln = ancestral.get("anchor_alignment", {}) or {}
    anc = str(ancestral.get("aligned_ancestral", "") or "")
    refaln = str(ancestral.get("reference_alignment", "") or msa.get("alignment", {}).get("PRIMARY_REFERENCE", "") or "")
    if not anc or not refaln:
        df = pd.DataFrame()
        df.to_csv(tdir / "event_alignment_quality.tsv", sep="\t", index=False)
        return df
    posmap = _msa_ref_position_map(refaln)
    cdf = ancestral.get("columns")
    support_by_col = {}
    if isinstance(cdf, pd.DataFrame) and not cdf.empty:
        for _, rr in cdf.iterrows():
            support_by_col[int(rr["alignment_column_1based"]) - 1] = _as_float(rr.get("consensus_agreement"), float("nan"))

    rows = []
    for r in results:
        sp = str(r.get("species_key", ""))
        nm = nmap.get(sp)
        target = str(amap.get(nm, "") or "") if nm else ""
        for e in (r.get("events", []) or []):
            if not truthy(e.get("gene_disrupting", False)):
                continue
            key = str(e.get("normalized_event_key", "") or event_signature(pd.Series(e)))
            et = str(e.get("event_type", ""))
            cp = _as_int(e.get("cds_pos"), None)
            pre_level = str(e.get("event_evidence_level", "") or "E1_CANDIDATE")
            e["ancestral_alignment_schema"] = EVENT_ALIGNMENT_SCHEMA
            e["ancestral_alignment_loss_veto"] = False
            if not target or not cp or cp not in posmap:
                e["ancestral_alignment_quality"] = "UNRESOLVED"
                e["ancestral_alignment_reason"] = "target sequence or event/reference coordinate unavailable in the multi-reference alignment"
                rows.append({
                    "species_key": sp, "normalized_event_key": key, "event_type": et,
                    "event_evidence_level": pre_level, "loss_support_event": e.get("loss_support_event"),
                    "alignment_quality": "UNRESOLVED", "alignment_refinement": "NO_CHANGE",
                    "reason": e["ancestral_alignment_reason"], "alignment_text": "",
                })
                continue
            start = max(1, cp - int(window_nt))
            ln = max(1, abs(_as_int(e.get("length"), 1) or 1))
            end = min(len(ref_cds), cp + max(3, ln) + int(window_nt))
            bounds = _msa_column_bounds(posmap, start, end)
            center_cols = _event_center_columns(posmap, e, len(ref_cds))
            if not bounds or not center_cols:
                e["ancestral_alignment_quality"] = "UNRESOLVED"
                e["ancestral_alignment_reason"] = "event-centered alignment window could not be mapped"
                rows.append({
                    "species_key": sp, "normalized_event_key": key, "event_type": et,
                    "event_evidence_level": pre_level, "loss_support_event": e.get("loss_support_event"),
                    "alignment_quality": "UNRESOLVED", "alignment_refinement": "NO_CHANGE",
                    "reason": e["ancestral_alignment_reason"], "alignment_text": "",
                })
                continue
            c0, c1 = bounds
            center_lo, center_hi = min(center_cols), max(center_cols)
            left_cols = list(range(c0, center_lo))
            right_cols = list(range(center_hi + 1, c1))
            left = _event_alignment_stats(target, anc, left_cols, support_by_col)
            right = _event_alignment_stats(target, anc, right_cols, support_by_col)
            center_anc = [c for c in center_cols if c < len(anc) and anc[c] in DNA]
            center_callable = (sum(1 for c in center_anc if c < len(target) and target[c] in DNA) / len(center_anc)) if center_anc else 1.0
            center_supports = [support_by_col.get(c, float("nan")) for c in center_cols]
            center_supports = [x for x in center_supports if math.isfinite(x)]
            center_support = statistics.mean(center_supports) if center_supports else float("nan")
            quality = _event_alignment_quality_class(
                left, right, center_callable,
                min_flank_bases=min_flank_bases,
                high_identity=high_identity,
                medium_identity=medium_identity,
                min_callable_fraction=min_callable_fraction,
            )
            agree = _as_float(e.get("msa_multireference_agreement"), float("nan"))
            explicit_conflict = truthy(e.get("msa_explicit_conflict", False))
            true_e4 = (
                pre_level == "E4_REPLICATED"
                and truthy(e.get("independent_assembly_replication"))
                and truthy(e.get("replication_independence_verified"))
            )
            alignment_derived_frameshift = bool(
                "frameshift" in et and et != "frameshift_induced_stop"
                and et.startswith(("candidate_", "candidate_large_"))
            )
            refinement = "NO_CHANGE"
            reasons = [
                f"two-sided ancestral/multi-reference event alignment quality={quality}",
                f"left identity={left.get('identity',float('nan')):.3f} callable={left.get('callable_fraction',float('nan')):.3f}",
                f"right identity={right.get('identity',float('nan')):.3f} callable={right.get('callable_fraction',float('nan')):.3f}",
            ]
            # Poorly aligned candidate frameshifts cannot by themselves establish gene loss.
            if alignment_derived_frameshift and quality == "LOW" and not true_e4:
                e["loss_support_event"] = False
                e["ancestral_alignment_loss_veto"] = True
                refinement = "LOSS_SUPPORT_VETO_LOW_ALIGNMENT_QUALITY"
                reasons.append("alignment-derived frameshift is not allowed to drive loss because both the event context and ancestral flanks are not sufficiently reliable")
            elif alignment_derived_frameshift and quality in {"HIGH", "MEDIUM"}:
                if math.isfinite(agree) and agree >= float(min_multiref_agreement) and (not math.isfinite(center_support) or center_support >= 0.60):
                    refinement = "CORROBORATED_BY_ANCESTRAL_MULTIREFERENCE_ALIGNMENT"
                    reasons.append("multiple intact references independently support the target-relative lesion in a well-aligned ancestral context")
                elif explicit_conflict and quality == "HIGH" and not true_e4:
                    e["loss_support_event"] = False
                    e["ancestral_alignment_loss_veto"] = True
                    refinement = "LOSS_SUPPORT_VETO_EXPLICIT_MULTIREFERENCE_CONFLICT"
                    reasons.append("high-quality ancestral window explicitly disagrees with the candidate lesion")
            elif et in {"premature_stop", "start_lost", "stop_lost"}:
                refinement = "DIRECT_CODON_EVENT_ALIGNMENT_CONTEXT_" + quality
                reasons.append("direct contiguous genomic codon evidence is retained; alignment quality is reported as orthology/ancestral-context support")
            elif et == "probable_exon_deletion":
                refinement = "EXON_DELETION_ALIGNMENT_CONTEXT_" + quality
                reasons.append("whole-exon deletion remains governed by assembled interval plus flanking-exon evidence; CDS alignment is contextual")
            elif et.startswith("potential_splice_"):
                refinement = "SPLICE_EVENT_CDS_ALIGNMENT_CONTEXT_ONLY"
                reasons.append("intronic splice motif cannot be resolved by a coding-locus MSA alone")

            e.update({
                "ancestral_alignment_quality": quality,
                "ancestral_alignment_refinement": refinement,
                "ancestral_alignment_left_identity": left.get("identity"),
                "ancestral_alignment_right_identity": right.get("identity"),
                "ancestral_alignment_left_callable_fraction": left.get("callable_fraction"),
                "ancestral_alignment_right_callable_fraction": right.get("callable_fraction"),
                "ancestral_alignment_left_informative_bases": left.get("ancestral_informative_bases"),
                "ancestral_alignment_right_informative_bases": right.get("ancestral_informative_bases"),
                "ancestral_alignment_left_support": left.get("ancestral_support_mean"),
                "ancestral_alignment_right_support": right.get("ancestral_support_mean"),
                "ancestral_alignment_center_callable_fraction": center_callable,
                "ancestral_alignment_center_support": center_support,
                "ancestral_alignment_reason": "; ".join(reasons),
            })
            if truthy(e.get("ancestral_alignment_loss_veto", False)):
                _append_reason_once(e, "event_adjudication_reason", e["ancestral_alignment_reason"])
            aln_text = _alignment_window_ascii(sp, e, c0, c1, anc, refaln, target, anchors, anchor_aln, center_cols)
            fn = adir / f"{safe_name(sp)}__{md5_text(key)[:12]}.txt"
            fn.write_text(aln_text + "\n", encoding="utf-8")
            rows.append({
                "species_key": sp, "normalized_event_key": key, "event_type": et,
                "event_evidence_level": e.get("event_evidence_level"),
                "loss_support_event": e.get("loss_support_event"),
                "alignment_quality": quality, "alignment_refinement": refinement,
                "left_identity": left.get("identity"), "right_identity": right.get("identity"),
                "left_callable_fraction": left.get("callable_fraction"), "right_callable_fraction": right.get("callable_fraction"),
                "left_informative_bases": left.get("ancestral_informative_bases"), "right_informative_bases": right.get("ancestral_informative_bases"),
                "left_ancestral_support": left.get("ancestral_support_mean"), "right_ancestral_support": right.get("ancestral_support_mean"),
                "center_callable_fraction": center_callable, "center_ancestral_support": center_support,
                "multireference_event_agreement": agree, "msa_explicit_conflict": explicit_conflict,
                "ancestral_alignment_loss_veto": e.get("ancestral_alignment_loss_veto", False),
                "window_start_ref_nt": start, "window_end_ref_nt": end,
                "alignment_window_file": str(fn.relative_to(outdir)),
                "reason": e["ancestral_alignment_reason"], "alignment_text": aln_text,
            })
    df = pd.DataFrame(rows)
    df.to_csv(tdir / "event_alignment_quality.tsv", sep="\t", index=False)
    return df


def synchronize_event_alignment_table(event_df: pd.DataFrame, results: List[Dict[str, Any]], outdir: Path) -> pd.DataFrame:
    """Refresh final event tier/support/reconciliation fields after all later causal vetoes."""
    if event_df is None or event_df.empty:
        return event_df
    emap = {}
    for r in results or []:
        sp = str(r.get("species_key", ""))
        for e in (r.get("events", []) or []):
            key = str(e.get("normalized_event_key", "") or "")
            if key:
                emap[(sp, key)] = e
    out = event_df.copy()
    for i, rr in out.iterrows():
        e = emap.get((str(rr.get("species_key", "")), str(rr.get("normalized_event_key", ""))))
        if not e:
            continue
        out.at[i, "event_evidence_level"] = e.get("event_evidence_level", rr.get("event_evidence_level", ""))
        out.at[i, "loss_support_event"] = truthy(e.get("loss_support_event", False))
        out.at[i, "ancestral_alignment_loss_veto"] = truthy(e.get("ancestral_alignment_loss_veto", False))
        out.at[i, "cross_species_loss_veto"] = truthy(e.get("cross_species_loss_veto", False))
        out.at[i, "cross_species_status"] = e.get("cross_species_reconciliation_status", "")
        out.at[i, "gene_level_loss_veto"] = truthy(e.get("gene_level_loss_veto", False))
        out.at[i, "compensating_indel_cluster"] = truthy(e.get("compensating_indel_cluster", False))
        out.at[i, "compensating_indel_cluster_id"] = e.get("compensating_indel_cluster_id", "")
        out.at[i, "gene_level_safeguard_reason"] = e.get("gene_level_safeguard_reason", "")
        out.at[i, "final_event_adjudication_reason"] = e.get("event_adjudication_reason", "")
    out.to_csv(outdir / "tables" / "event_alignment_quality.tsv", sep="\t", index=False)
    return out


def _ancestral_locus_master_html(ancestral: Dict[str, Any]) -> str:
    st = (ancestral or {}).get("status", {}) or {}
    if not st:
        return '<section id="ancestral-locus" class="card"><h2>Multi-reference ancestral locus reconstruction</h2><p>Not available.</p></section>'
    if str(st.get("status")) != "COMPLETED":
        return '<section id="ancestral-locus" class="card"><h2>Multi-reference ancestral locus reconstruction</h2><div class="warn">' + html.escape(str(st.get("reason", "unavailable"))) + '</div></section>'
    return (
        '<section id="ancestral-locus" class="card"><h2>Multi-reference ancestral coding-locus reconstruction</h2>'
        '<p>The ancestral proxy is reconstructed column-by-column from independently intact non-cetacean orthologs in the MACSE alignment. Low-agreement positions are written as <code>N</code>; alignment gaps are retained so reference-private and target-specific indels remain visible. This is a conservative coding-locus/event-flank reconstruction, not a whole-chromosome ancestral assembly.</p>'
        f'<div class="grid"><div class="metric"><b>{html.escape(str(st.get("anchor_count",0)))}</b>intact reference species<small>{html.escape(str(st.get("anchor_species","")))}</small></div>'
        f'<div class="metric"><b>{_v32_num(st.get("reference_coordinate_callable_fraction"),3)}</b>ancestral callable fraction<small>reference-coordinate CDS</small></div>'
        f'<div class="metric"><b>{_v32_num(st.get("reference_coordinate_high_confidence_fraction"),3)}</b>high-confidence fraction<small>≥0.80 reference agreement</small></div>'
        f'<div class="metric"><b>{_v32_num(st.get("mean_callable_consensus_agreement"),3)}</b>mean reference agreement<small>callable ancestral positions</small></div></div>'
        '<p><a href="selection_and_timing/ancestral_locus/multi_reference_ancestral_locus_alignment.fasta">aligned ancestral/reference FASTA</a> · '
        '<a href="selection_and_timing/ancestral_locus/multi_reference_ancestral_locus_reference_coords.fasta">reference-coordinate ancestral FASTA</a> · '
        '<a href="selection_and_timing/ancestral_locus/ancestral_locus_alignment_columns.tsv">per-column support TSV</a></p></section>'
    )


def _species_dom_id(species_key: str) -> str:
    return "species-" + safe_name(str(species_key))


def _event_dom_id(species_key: str, event_key: str) -> str:
    return "evt-" + safe_name(str(species_key)) + "-" + md5_text(str(event_key))[:12]


def _parse_model_event_position(event_key: str, ref_exons: Sequence[RefExon], default_total_nt: int) -> Tuple[Optional[int], Optional[int], Optional[int]]:
    s = str(event_key or "")
    mex = re.search(r'\|ex(\d+)', s)
    mpos = re.search(r'\|pos(\d+)', s)
    exon_index = int(mex.group(1)) if mex else None
    exon_pos = int(mpos.group(1)) if mpos else None
    if exon_index and exon_pos and 1 <= exon_index <= len(ref_exons):
        ex = ref_exons[exon_index - 1]
        cds_pos = ex.cds_start + max(0, min(ex.length - 1, exon_pos - 1))
        return exon_index, exon_pos, cds_pos
    if exon_pos:
        cds_pos = max(1, min(default_total_nt, exon_pos))
        return exon_index, exon_pos, cds_pos
    return exon_index, exon_pos, None


def _gene_model_overview_html(outdir: Path, event_df: pd.DataFrame, species_order: Sequence[str], state_table: pd.DataFrame) -> str:
    ref_path = outdir / "reference_exons.fa"
    if event_df is None or event_df.empty or not ref_path.exists():
        return '<section id="gene-model" class="card"><h2>Interactive gene model overview</h2><p>No gene-disrupting events or reference exon model were available.</p></section>'
    try:
        ref_exons, ref_cds = load_reference_exons(ref_path)
    except Exception as e:
        return '<section id="gene-model" class="card"><h2>Interactive gene model overview</h2><div class="warn">Could not load reference exon model: ' + html.escape(str(e)) + '</div></section>'
    total_nt = max(1, len(ref_cds))
    usable_order = list(species_order) or sorted(event_df.get("species_key", pd.Series(dtype=str)).astype(str).unique())
    state_map = {}
    if state_table is not None and not state_table.empty and "species_key" in state_table.columns:
        tmp = state_table[[c for c in ["species_key","phylogeny_refined_state","hard_inference_state"] if c in state_table.columns]].copy()
        for _, rr in tmp.iterrows():
            state_map[str(rr.get("species_key",""))] = str(rr.get("phylogeny_refined_state", rr.get("hard_inference_state", "UNKNOWN")) or "UNKNOWN")
    grouped = {sp: g.copy() for sp, g in event_df.groupby("species_key", sort=False)}
    parts = ['<section id="gene-model" class="card"><h2>Interactive gene model overview</h2>',
             '<p>Each row is a species and each marker is a gene-disrupting event placed on the reference CDS model. Click a marker to jump to the event-centered alignment with flanks. Exons are shown as blue blocks on a shared CDS coordinate axis.</p>',
             '<div class="gm-legend"><span><i class="gm-dot gm-event-loss"></i>loss-supporting event</span><span><i class="gm-dot gm-event-veto"></i>vetoed/compensated event</span><span><i class="gm-dot gm-event-uncertain"></i>other disruptive event</span></div>',
             '<div class="gm-scale">']
    for ex in ref_exons:
        left = 100.0 * (ex.cds_start - 1) / total_nt
        width = max(0.8, 100.0 * ex.length / total_nt)
        parts.append(f'<div class="gm-scale-exon" style="left:{left:.3f}%;width:{width:.3f}%">{html.escape(str(ex.exon))}</div>')
    parts.append('</div><div class="gm-table">')
    for sp in usable_order:
        g = grouped.get(str(sp))
        st = state_map.get(str(sp), 'UNKNOWN')
        state_cls = 'gm-state-unknown'
        if st == 'LOST':
            state_cls = 'gm-state-lost'
        elif st == 'INTACT':
            state_cls = 'gm-state-intact'
        parts.append(f'<div class="gm-row"><div class="gm-label {state_cls}">{html.escape(str(sp))}<span>{html.escape(st)}</span></div><div class="gm-track">')
        parts.append('<div class="gm-line"></div>')
        for ex in ref_exons:
            left = 100.0 * (ex.cds_start - 1) / total_nt
            width = max(0.8, 100.0 * ex.length / total_nt)
            parts.append(f'<div class="gm-exon" title="{html.escape(str(ex.exon))}: nt {ex.cds_start}-{ex.cds_end}" style="left:{left:.3f}%;width:{width:.3f}%"></div>')
        if g is not None and not g.empty:
            gg = g.copy()
            def _sort_pos(rr):
                _, _, cp = _parse_model_event_position(str(rr.get("normalized_event_key","")), ref_exons, total_nt)
                return cp if cp is not None else 10**9
            gg = gg.sort_values(by=list(gg.columns[:1]), key=lambda s: s.map(lambda _: 0)) if False else gg
            gg = gg.iloc[sorted(range(len(gg)), key=lambda i: _sort_pos(gg.iloc[i]))]
            for _, rr in gg.iterrows():
                evkey = str(rr.get("normalized_event_key",""))
                exn, _, cds_pos = _parse_model_event_position(evkey, ref_exons, total_nt)
                if cds_pos is None:
                    continue
                left = 100.0 * (cds_pos - 1) / total_nt
                cls = 'gm-event-uncertain'
                if truthy(rr.get("loss_support_event", False)):
                    cls = 'gm-event-loss'
                elif truthy(rr.get("gene_level_loss_veto", False)) or truthy(rr.get("cross_species_loss_veto", False)) or truthy(rr.get("ancestral_alignment_loss_veto", False)) or truthy(rr.get("compensating_indel_cluster", False)):
                    cls = 'gm-event-veto'
                eid = _event_dom_id(str(sp), evkey)
                sid = _species_dom_id(str(sp))
                title = f"{evkey} | {rr.get('event_type','')} | {rr.get('event_evidence_level','')}"
                exon_label = f"ex{exn}" if exn else '?'
                parts.append(f'<a class="gm-event {cls}" style="left:{left:.3f}%" title="{html.escape(title)}" href="#{html.escape(eid)}" onclick="openGeneEvent(\'{html.escape(sid)}\', \'{html.escape(eid)}\'); return true;"><span>{html.escape(exon_label)}</span></a>')
        parts.append('</div></div>')
    parts.append('</div><p><a href="tables/event_alignment_quality.tsv">event alignment quality TSV</a></p></section>')
    return ''.join(parts)


def _event_alignment_master_html(event_df: pd.DataFrame, species_order: Sequence[str]) -> str:
    parts = ['<section id="event-alignments" class="card"><h2>Event-centered multi-reference alignments</h2>',
             '<p>Every gene-disrupting event is shown against the multi-reference ancestral proxy, primary coordinate reference, each intact ancestral anchor, and the target species. <code>^</code> marks the event center; <code>|</code> means target = ancestral proxy and <code>x</code> is a target/ancestral mismatch. Loss calls from alignment-derived frameshifts are suppressed when the two-sided ancestral window is low quality.</p>']
    if event_df is None or event_df.empty:
        parts.append('<p>No event-centered alignment records were available.</p></section>')
        return ''.join(parts)
    grouped = {sp: g.copy() for sp, g in event_df.groupby("species_key", sort=False)}
    for sp in species_order:
        g = grouped.get(str(sp))
        sid = _species_dom_id(str(sp))
        parts.append(f'<details class="species-aln" id="{html.escape(sid)}"><summary><i>{html.escape(str(sp))}</i>')
        if g is None or g.empty:
            parts.append(' · no gene-disrupting event detected</summary><p class="muted">No event-centered alignment is required for this species.</p></details>')
            continue
        parts.append(f' · {len(g)} disruptive event alignment(s)</summary>')
        for _, rr in g.iterrows():
            q = str(rr.get("alignment_quality", "UNRESOLVED"))
            eid = _event_dom_id(str(sp), str(rr.get("normalized_event_key", "")))
            parts.append(f'<div class="eventaln" id="{html.escape(eid)}">')
            parts.append(f'<h4>{html.escape(str(rr.get("normalized_event_key","")))}</h4>')
            parts.append(
                f'<span class="pill">{html.escape(str(rr.get("event_type","")))}</span>'
                f'<span class="pill">{html.escape(str(rr.get("event_evidence_level","")))}</span>'
                f'<span class="pill aln-{html.escape(q.lower())}">alignment {html.escape(q)}</span>'
                f'<span class="pill">loss support={html.escape(str(rr.get("loss_support_event","")))}</span>'
                + (f'<span class="pill">close-relative={html.escape(str(rr.get("cross_species_status","")))}</span>' if str(rr.get("cross_species_status", "")) else '')
                + (f'<span class="pill">compensating cluster={html.escape(str(rr.get("compensating_indel_cluster_id","")))}</span>' if truthy(rr.get("compensating_indel_cluster", False)) else '')
                + (f'<span class="pill">gene-level causal veto</span>' if truthy(rr.get("gene_level_loss_veto", False)) else '')
            )
            parts.append(
                '<p class="small"><b>Flanks:</b> left identity '
                + _v32_num(rr.get("left_identity"),3) + ' (' + html.escape(str(rr.get("left_informative_bases",""))) + ' informative bases), right identity '
                + _v32_num(rr.get("right_identity"),3) + ' (' + html.escape(str(rr.get("right_informative_bases",""))) + ' informative bases); '
                + '<b>ancestral support:</b> left ' + _v32_num(rr.get("left_ancestral_support"),3) + ', right ' + _v32_num(rr.get("right_ancestral_support"),3)
                + '; <b>event-center callable:</b> ' + _v32_num(rr.get("center_callable_fraction"),3)
                + '; <b>multi-reference event agreement:</b> ' + _v32_num(rr.get("multireference_event_agreement"),3) + '</p>'
            )
            parts.append('<p>' + html.escape(str(rr.get("reason", ""))) + '</p>')
            if str(rr.get("final_event_adjudication_reason", "")):
                parts.append('<p class="small"><b>Final event adjudication:</b> ' + html.escape(str(rr.get("final_event_adjudication_reason", ""))) + '</p>')
            parts.append('<pre class="alnblock">' + html.escape(str(rr.get("alignment_text", ""))) + '</pre>')
            if rr.get("alignment_window_file"):
                parts.append('<p><a href="' + html.escape(str(rr.get("alignment_window_file"))) + '">plain-text alignment</a></p>')
            parts.append('</div>')
        parts.append('</details>')
    parts.append('<p><a href="tables/event_alignment_quality.tsv">event alignment quality TSV</a></p></section>')
    return ''.join(parts)

def persist_result_updates(outdir: Path, results: List[Dict[str, Any]]) -> None:
    for r in results:
        acc=str(r.get("assembly_accession", ""))
        if not acc: continue
        p=outdir/"assemblies"/safe_name(acc)/"analysis.json"
        if p.parent.exists():
            p.write_text(json.dumps(r, indent=2, default=str))



def build_reason_specific_rescue_plan(refined_states: pd.DataFrame, integrity_df: pd.DataFrame,
                                      results: List[Dict[str, Any]], outdir: Path) -> pd.DataFrame:
    """Choose the next evidence source from the *reason* a species is unresolved."""
    (outdir / "tables").mkdir(parents=True, exist_ok=True)
    imap=integrity_df.set_index("species_key",drop=False).to_dict(orient="index") if integrity_df is not None and not integrity_df.empty else {}
    rmap={str(r.get("species_key","")):r for r in results}
    rows=[]
    if refined_states is None or refined_states.empty:
        df=pd.DataFrame(); df.to_csv(outdir/"tables"/"unknown_rescue_plan.tsv",sep="\t",index=False); return df
    for _,rr in refined_states.iterrows():
        st=str(rr.get("phylogeny_refined_state", rr.get("gene_state","UNKNOWN"))).upper()
        if st in {"LOST","INTACT"}: continue
        sp=str(rr.get("species_key","")); ir=imap.get(sp,{}); r0=rmap.get(sp,{})
        cls=str(ir.get("toga_like_class","N")); supp=str(ir.get("integrity_supplementary_state","UNKNOWN"))
        orth=bool(cls=="PG" or truthy(ir.get("orthology_conflict",False)))
        single_conf=truthy(ir.get("outgroup_single_replicated_lesion_conflict",False)) or truthy(r0.get("gene_level_outgroup_single_lesion_conflict",False))
        wide_status=str(ir.get("wide_synteny_status", (r0.get("wide_locus_synteny",{}) or {}).get("status","NOT_TESTED")))
        action="REVIEW_EXISTING_EVIDENCE"; resample=False; raw=False
        if orth:
            action="DEEP_ORTHOLOGY_GENE_FAMILY_AND_SYNTENY"
            # A second assembly is useful mainly when the current assembly lacks annotation or is fragmented.
            resample=wide_status in {"GFF_UNAVAILABLE","ERROR","NOT_TESTED"} or cls in {"M","PM"}
        elif single_conf:
            action="REPLICATE_LESION_AND_VALIDATE_RAW_READS"; resample=True; raw=True
        elif cls in {"M","PM"}:
            action="ALTERNATE_ASSEMBLY_FOR_MISSING_SEQUENCE"; resample=True
        elif cls=="UL":
            action="REPLICATE_VALIDATED_LESION_OR_RESOLVE_CESAR_ALIGNMENT"; resample=True
        elif cls=="PI":
            action="ISOFORM_OR_TRANSCRIPT_CONFIRMATION"; resample=False
        rows.append({"species_key":sp,"final_state":st,"toga_like_class":cls,"supplementary_state":supp,
                     "rescue_action":action,"assembly_resampling_recommended":resample,
                     "raw_read_validation_recommended":raw,"wide_synteny_status":wide_status,
                     "orthology_confidence_score":ir.get("orthology_confidence_score"),
                     "schema":UNKNOWN_RESCUE_SCHEMA_VERSION})
    df=pd.DataFrame(rows); df.to_csv(outdir/"tables"/"unknown_rescue_plan.tsv",sep="\t",index=False); return df


def run_alternate_assembly_replication(outdir: Path, target_species: Sequence[str], primary_panel: pd.DataFrame,
                                       results: List[Dict[str, Any]], args, cache_root: Path,
                                       datasets_exe: Optional[str], analysis_namespace: Dict[str, Any],
                                       ref_serialized: List[Dict[str, Any]], ref_cds: str,
                                       annotation_query_map: Dict[str, str], max_per_species: int = 1,
                                       exclude_accessions: Optional[Set[str]] = None,
                                       round_label: str = "ambiguous_primary") -> pd.DataFrame:
    """Target ambiguous calls with an independent same-species assembly when available.

    Exact normalized lesions reproduced in a distinct assembly are upgraded to E4_REPLICATED.
    This is deliberately targeted to ambiguous species so the routine does not double the cost of
    the complete panel. Alternative genomes are stored in the shared compressed cache and reused
    across genes; uncompressed scratch is deleted immediately.
    """
    if not datasets_exe or max_per_species <= 0:
        return pd.DataFrame()
    exclude_accessions = {str(x) for x in (exclude_accessions or set()) if str(x)}
    pmap={str(x.get("Species Key","")):x for x in primary_panel.to_dict(orient="records")}
    rmap={str(r.get("species_key","")):r for r in results if r.get("species_key")}
    rows=[]; scratch=cache_root/"scratch_alt_validation"
    alt_root=outdir/"alternate_assembly_validation"; alt_root.mkdir(parents=True, exist_ok=True)
    for sp in sorted(set(map(str,target_species))):
        pr=pmap.get(sp); rr=rmap.get(sp)
        if not pr or not rr: continue
        primary_acc=str(pr.get("Assembly Accession",""))
        try:
            found=sorted(_discover_species_assemblies(sp, datasets_exe), key=_assembly_sort_key)
        except Exception as e:
            rows.append({"species_key":sp,"status":"DISCOVERY_ERROR","reason":f"{type(e).__name__}: {e}"}); continue
        primary_meta = next((x for x in found if str(x.get("Assembly Accession","")) == primary_acc), pr)
        primary_biosample = str(primary_meta.get("Assembly BioSample Accession", "") or "")
        primary_bioproject = str(primary_meta.get("Assembly BioProject Accession", "") or "")
        alts=[]
        rejected_nonindependent=[]
        accepted_families=set(); accepted_biosamples=set()
        for x in found:
            acc0=str(x.get("Assembly Accession","") or "")
            if (not acc0) or acc0 == primary_acc or acc0 in exclude_accessions or x.get("Panel QC Tier") not in {"A","B","C"}:
                continue
            independent, indep_reason = _assembly_independence(primary_meta, x)
            famid=_assembly_family_id(acc0); bs=str(x.get("Assembly BioSample Accession","") or "")
            if independent and famid in accepted_families:
                independent=False; indep_reason="duplicate alternate assembly family already selected"
            if independent and bs and bs in accepted_biosamples:
                independent=False; indep_reason=f"duplicate alternate BioSample already selected ({bs})"
            if independent:
                xx=dict(x); xx["_v39_independence_reason"]=indep_reason; alts.append(xx)
                accepted_families.add(famid)
                if bs: accepted_biosamples.add(bs)
            else:
                rejected_nonindependent.append((acc0, indep_reason))
        if not alts:
            rows.append({
                "species_key":sp,"primary_accession":primary_acc,"status":"NO_TRULY_INDEPENDENT_ALTERNATE_ASSEMBLY",
                "validation_round": round_label,
                "reason":"; ".join(f"{a}: {r}" for a,r in rejected_nonindependent[:5]) or "no second QC-passing assembly",
            }); continue
        for alt in alts[:max_per_species]:
            alt=dict(alt)
            # Preserve panel metadata for downstream biological interpretation.
            for k in ["Panel Role","Panel Suborder","Panel Clade","Panel Analysis Tier","Panel Slot"]:
                alt[k]=pr.get(k, "")
            alt["Species Key"]=sp
            acc=str(alt["Assembly Accession"])
            try:
                gz=ensure_shared_compressed_genome(alt, cache_root, datasets_exe)
                fna=materialize_genome(gz, scratch, acc)
                try:
                    ns=dict(analysis_namespace); ns["outdir"]=str(alt_root); ns["resume"]=True
                    ns["species_annotation_query"]=annotation_query_map.get(sp, "")
                    ar=analyze_assembly(alt, ns, ref_serialized, ref_cds, {acc:str(fna)})
                finally:
                    fna.unlink(missing_ok=True)
                    for suffix in [".fai",".nhr",".nin",".nsq"]: Path(str(fna)+suffix).unlink(missing_ok=True)
            except Exception as e:
                rows.append({"species_key":sp,"primary_accession":primary_acc,"alternate_accession":acc,"validation_round": round_label, "status":"ANALYSIS_ERROR","reason":f"{type(e).__name__}: {e}"}); continue
            if ar.get("status") != "ok":
                rows.append({"species_key":sp,"primary_accession":primary_acc,"alternate_accession":acc,"validation_round": round_label, "status":"ALT_NOT_CALLABLE","reason":ar.get("error",ar.get("status"))}); continue
            alt_events={str(e.get("normalized_event_key","") or event_signature(pd.Series(e))):e for e in (ar.get("events",[]) or []) if e.get("event_type")}
            replicated=[]; discordant=[]
            for e in rr.get("events",[]) or []:
                if not truthy(e.get("gene_disrupting")) or _event_evidence_rank(e.get("event_evidence_level")) < 2:
                    continue
                key=str(e.get("normalized_event_key","") or event_signature(pd.Series(e)))
                ae=alt_events.get(key)
                if ae and _event_evidence_rank(ae.get("event_evidence_level")) >= 2:
                    pre_level=str(e.get("event_evidence_level","") or _baseline_event_level_without_replication(e))
                    e["pre_replication_evidence_level"]=pre_level
                    e["event_evidence_level"]="E4_REPLICATED"
                    e["independent_assembly_replication"]=True
                    e["replication_independence_verified"]=True
                    e["replication_independence_reason"]=str(alt.get("_v39_independence_reason","distinct assembly family"))
                    alt_biosample = str(alt.get("Assembly BioSample Accession", "") or "")
                    e["replication_primary_biosample"] = primary_biosample
                    e["replication_alternate_biosample"] = alt_biosample
                    e["replication_independent_individual_verified"] = bool(primary_biosample and alt_biosample and primary_biosample != alt_biosample)
                    e["replicated_in_assembly"]=acc
                    e["loss_support_event"]=bool(_event_can_support_loss_after_replication(e))
                    e["event_adjudication_reason"]=str(e.get("event_adjudication_reason",""))+f"; exact normalized lesion replicated in truly independent assembly {acc}"
                    ae["pre_replication_evidence_level"]=str(ae.get("event_evidence_level","") or _baseline_event_level_without_replication(ae))
                    ae["event_evidence_level"]="E4_REPLICATED"; ae["independent_assembly_replication"]=True
                    ae["replication_independence_verified"]=True
                    ae["replication_independence_reason"]="reciprocal confirmation against primary assembly"
                    ae["replicated_in_assembly"]=primary_acc
                    ae["loss_support_event"]=bool(_event_can_support_loss_after_replication(ae))
                    replicated.append(key)
                else:
                    discordant.append(key)
                    e["alternate_assembly_checked"]=acc
                    e["alternate_assembly_replication_absent"]=True
            rows.append({
                "species_key":sp,"primary_accession":primary_acc,"alternate_accession":acc,"status":"OK",
                "replicated_event_count":len(replicated),"replicated_events":";".join(replicated),
                "unreplicated_primary_event_count":len(discordant),"unreplicated_primary_events":";".join(discordant),
                "alternate_miniprot_status":(ar.get("miniprot",{}) or {}).get("status",""),
                "alternate_miniprot_selected_locus":(ar.get("miniprot",{}) or {}).get("selected_locus_supported",False),
                "replication_independence_verified":True,
                "replication_independence_reason":str(alt.get("_v39_independence_reason","distinct assembly family")),
                "primary_biosample":primary_biosample,
                "alternate_biosample":str(alt.get("Assembly BioSample Accession", "") or ""),
                "primary_bioproject":primary_bioproject,
                "alternate_bioproject":str(alt.get("Assembly BioProject Accession", "") or ""),
                "independent_individual_verified":bool(primary_biosample and str(alt.get("Assembly BioSample Accession", "") or "") and primary_biosample != str(alt.get("Assembly BioSample Accession", "") or "")),
            })
    return pd.DataFrame(rows)


def write_event_evidence_report(outdir: Path, results: List[Dict[str, Any]], adjudication_df: pd.DataFrame) -> Path:
    """Write an auditable per-event dossier independent of the main report."""
    p=outdir/"event_evidence_report.html"
    rows=[]
    for r in results:
        sp=str(r.get("species_key", "")); acc=str(r.get("assembly_accession", ""))
        mp=r.get("miniprot",{}) or {}
        for e in r.get("events",[]) or []:
            rows.append({
                "species":sp,"assembly":acc,"event":e.get("normalized_event_key") or e.get("event_type"),
                "type":e.get("event_type"),"level":e.get("event_evidence_level",""),
                "loss_support":truthy(e.get("loss_support_event")),"polarization":e.get("ancestral_polarization",""),
                "exon":e.get("exon_index"),"cds_pos":e.get("cds_pos"),"central":e.get("central_cds_event"),
                "local_geometry":e.get("local_indel_validated"),"local_realign":e.get("local_realign_validated"),
                "realign_identity":e.get("local_realign_identity_min"),"miniprot_fs":e.get("miniprot_frameshift_support"),
                "miniprot_locus":e.get("miniprot_selected_locus_supported"),
                "outgroup_carriers":e.get("intact_outgroup_carrier_count"),
                "exact_carriers":e.get("phylogenetic_exact_event_carrier_count"),
                "reason":e.get("event_adjudication_reason",""),
                "normalized_reference_allele":e.get("normalized_reference_allele",e.get("direct_reference_codon","")),
                "normalized_derived_allele":e.get("normalized_derived_allele",e.get("direct_target_codon","")),
                "direct_genomic_coords":e.get("direct_genomic_coords",""),
                "validation_status":e.get("validation_status",""),
                "independent_replication":e.get("independent_assembly_replication",False),
                "replication_independence_verified":e.get("replication_independence_verified",False),
                "replication_independence_reason":e.get("replication_independence_reason",""),
                "replicated_in_assembly":e.get("replicated_in_assembly",""),
                "gene_chain_synteny_score":e.get("gene_chain_synteny_score",""),
                "gene_chain_synteny_supported":e.get("gene_chain_synteny_supported",""),
                "msa_multireference_agreement":e.get("msa_multireference_agreement",float("nan")),
                "msa_ancestral_reference_support":e.get("msa_ancestral_reference_support",float("nan")),
                "msa_flank_consensus_identity":e.get("msa_flank_consensus_identity",float("nan")),
                "msa_clade_purity":e.get("msa_phylogenetic_clade_purity",float("nan")),
                "msa_mrca":e.get("msa_phylogenetic_mrca",""),
                "msa_consensus_score":e.get("msa_event_consensus_score",float("nan")),
                "msa_event_reason":e.get("msa_event_reason",""),
                "cross_species_status":e.get("cross_species_reconciliation_status",""),
                "cross_species_loss_veto":e.get("cross_species_loss_veto",False),
                "cross_species_shared_relatives":e.get("cross_species_shared_relatives",""),
                "cross_species_intact_like_carriers":e.get("cross_species_intact_like_carriers",""),
                "cross_species_callable_absent_relatives":e.get("cross_species_callable_absent_relatives",""),
                "cross_species_left_flank_identity_min":e.get("cross_species_left_flank_identity_min",float("nan")),
                "cross_species_right_flank_identity_min":e.get("cross_species_right_flank_identity_min",float("nan")),
                "cesar2_tested":e.get("cesar2_tested",False),
                "cesar2_frameshift_support":e.get("cesar2_frameshift_support",False),
                "cesar2_clean_exon_veto":e.get("cesar2_clean_exon_veto",False),
                "cesar2_loss_veto":e.get("cesar2_loss_veto",False),
                "gene_level_loss_veto":e.get("gene_level_loss_veto",False),
                "compensating_indel_cluster":e.get("compensating_indel_cluster",False),
                "compensating_indel_cluster_id":e.get("compensating_indel_cluster_id",""),
                "gene_level_safeguard_reason":e.get("gene_level_safeguard_reason",""),
                "ref_context":e.get("local_realign_ref_context",""),"target_context":e.get("local_realign_target_context",""),
            })
    d=pd.DataFrame(rows)
    if not d.empty:
        d.to_csv(outdir/"tables"/"event_evidence_dossier.tsv", sep="\t", index=False)
    def esc(x): return html.escape(str(x if x is not None else ""))
    trs=[]
    display_cols=["species","event","type","level","loss_support","polarization","normalized_reference_allele","normalized_derived_allele",
                  "direct_genomic_coords","local_geometry","local_realign","realign_identity","miniprot_fs","miniprot_locus",
                  "gene_chain_synteny_supported","gene_chain_synteny_score","outgroup_carriers","exact_carriers",
                  "independent_replication","replication_independence_verified","replication_independence_reason","replicated_in_assembly",
                  "msa_multireference_agreement","msa_ancestral_reference_support","msa_flank_consensus_identity","msa_clade_purity","msa_mrca","msa_consensus_score","msa_event_reason",
                  "cross_species_status","cross_species_loss_veto","cross_species_shared_relatives","cross_species_intact_like_carriers","cross_species_callable_absent_relatives",
                  "cross_species_left_flank_identity_min","cross_species_right_flank_identity_min",
                  "cesar2_tested","cesar2_frameshift_support","cesar2_clean_exon_veto","cesar2_loss_veto",
                  "gene_level_loss_veto","compensating_indel_cluster","compensating_indel_cluster_id","gene_level_safeguard_reason","reason"]
    for rr in rows:
        trs.append("<tr>"+"".join(f"<td>{esc(rr.get(k,''))}</td>" for k in display_cols)+"</tr>")
    body=f'''<!doctype html><html><head><meta charset="utf-8"><title>Event evidence dossier</title><style>
body{{font-family:system-ui;margin:24px;color:#18202a}}table{{border-collapse:collapse;width:100%;font-size:12px}}th,td{{border:1px solid #ddd;padding:6px;vertical-align:top}}th{{background:#f2f4f7;position:sticky;top:0}}.note{{background:#eef6ff;padding:12px;border-left:4px solid #175cd3}}</style></head><body>
<h1>v3.17 event evidence dossier</h1><div class="note">Evidence tiers: E0 noise; E1 candidate; E2 supported; E3 exact genomic validation; E4 independent same-species assembly/read replication. In-frame events can be E3 real variants but never standalone loss evidence. v3.17 additionally integrates CESAR2 realignment, broad neighboring-gene synteny, and TOGA-style central-CDS reading-frame damage while retaining v3.16 compensating-indel and conflict safeguards.</div>
<table><thead><tr><th>Species</th><th>Normalized event</th><th>Type</th><th>Level</th><th>Loss support</th><th>Polarization</th><th>Reference/ancestral allele</th><th>Derived allele</th><th>Direct genomic coords</th><th>Geometry</th><th>Local realign</th><th>Realign identity</th><th>miniprot FS</th><th>miniprot locus</th><th>Gene-chain synteny</th><th>Synteny score</th><th>Intact-outgroup carriers</th><th>Exact carriers</th><th>Independent replication</th><th>Independence verified</th><th>Independence reason</th><th>Replicated assembly</th><th>MSA multi-ref agreement</th><th>MSA ancestral support</th><th>MSA flank identity</th><th>MSA clade purity</th><th>MSA MRCA</th><th>MSA score</th><th>MSA reason</th><th>Close-relative status</th><th>Close-relative veto</th><th>Shared relatives</th><th>Intact-like carriers</th><th>Callable absent relatives</th><th>Left flank identity</th><th>Right flank identity</th><th>CESAR2 tested</th><th>CESAR2 FS support</th><th>CESAR2 clean-exon veto</th><th>CESAR2 loss veto</th><th>Gene-level veto</th><th>Compensating cluster</th><th>Cluster ID</th><th>Gene-level safeguard reason</th><th>Reason</th></tr></thead><tbody>{''.join(trs)}</tbody></table></body></html>'''
    p.write_text(body)
    return p


def species_gene_states(results: List[Dict[str, Any]], panel: pd.DataFrame) -> pd.DataFrame:
    """Assign conservative gene states with annotation/orthology and candidate-indel safeguards."""
    rows = []
    result_by_sp = {str(r.get("species_key")): r for r in results if r.get("species_key")}
    panel_by_sp = {str(r.get("Species Key", "")): r for r in panel.to_dict(orient="records")}

    # Strict promotion of *shared* candidate frameshifts.  A gap seen only because BLAST chose
    # one local alignment is never sufficient.  Promotion requires exact sharing, severe ORF
    # consequence in every carrier, no intact NCBI annotation among carriers, and phylogenetic
    # coherence (same suborder/clade or broad support across Cetacea).
    cand_groups: Dict[str, List[Tuple[str, Dict[str, Any]]]] = defaultdict(list)
    for sp, r in result_by_sp.items():
        for e in r.get("events", []) or []:
            et = str(e.get("event_type", ""))
            if not et.startswith("candidate_frameshift_") and not et.startswith("candidate_large_frameshift_"):
                continue
            try:
                key = event_signature(pd.Series(e))
            except Exception:
                continue
            cand_groups[key].append((sp, e))

    promoted_keys = set()
    for key, members in cand_groups.items():
        carriers = sorted(set(sp for sp, _ in members if sp in panel_by_sp))
        if len(carriers) < 2:
            continue
        ann_intact = []
        audit_usable = []
        severe = []
        local_supported = []
        boundary_safe = []
        clades = set(); suborders = set(); roles = set()
        for sp in carriers:
            r = result_by_sp.get(sp, {})
            a = r.get("annotation_audit", {}) or {}
            ann_intact.append(truthy(a.get("annotation_can_veto_loss", False)))
            audit_usable.append(str(a.get("annotation_status", "NOT_CHECKED")) not in {"NOT_CHECKED", "AUDIT_ERROR", "DISABLED"})
            oq = r.get("orf_qc", {}) or {}
            evs = [e for s2, e in members if s2 == sp]
            local_supported.append(bool(evs) and all(truthy(e.get("local_indel_validated", False)) for e in evs))
            # Candidate frameshifts can be biologically compensated by another validated indel.
            # Use only locally validated candidate frameshifts to determine whether the final
            # coding frame remains disrupted; raw BLAST-gap candidates are deliberately ignored.
            all_local_frames = [e for e in (r.get("events", []) or []) if
                                str(e.get("event_type", "")).startswith(("candidate_frameshift_", "candidate_large_frameshift_")) and
                                truthy(e.get("local_indel_validated", False))]
            validated_frame_mod3 = sum(int(e.get("frame_delta", 0) or 0) for e in all_local_frames) % 3
            severe.append(validated_frame_mod3 != 0)
            pr = panel_by_sp.get(sp, {})
            clades.add(str(pr.get("Panel Clade", "")))
            suborders.add(str(pr.get("Panel Suborder", "")))
            roles.add(str(pr.get("Panel Role", "")))
            # Avoid promoting alignment gaps at/near exon edges where transcript structure can differ.
            ok = True
            for e in evs:
                ei = _as_int(e.get("exon_index"))
                ep = _as_int(e.get("exon_pos"))
                exrec = next((x for x in (r.get("exons", []) or []) if _as_int(x.get("exon_index")) == ei), None)
                exlen = _as_int((exrec or {}).get("exon_length"))
                if ep is None or exlen is None or ep <= 6 or ep >= exlen - 5:
                    ok = False
            boundary_safe.append(ok)
        ncl = len({x for x in clades if x}); nso = len({x for x in suborders if x})
        coherent = (
            (ncl == 1 and len(carriers) >= 2) or
            (nso == 1 and len(carriers) >= 3) or
            (roles == {"cetacean"} and len(carriers) >= 4)
        )
        if coherent and all(audit_usable) and not any(ann_intact) and all(severe) and all(local_supported) and all(boundary_safe):
            promoted_keys.add(key)

    for _, p in panel.iterrows():
        sp = str(p["Species Key"])
        r = result_by_sp.get(sp)
        annotation = (r or {}).get("annotation_audit", {}) or {}
        annotation_intact = truthy(annotation.get("intact_annotation", False))
        annotation_can_veto_loss = truthy(annotation.get("annotation_can_veto_loss", False))
        annotation_exception_class = str(annotation.get("annotation_exception_class", "NO_ANNOTATION"))
        annotation_exception_details = str(annotation.get("annotation_exception_details", "") or "")
        ann_status = str(annotation.get("annotation_status", "NOT_CHECKED"))
        audit_usable_current = ann_status not in {"NOT_CHECKED", "AUDIT_ERROR", "DISABLED"}
        ann_tx = str(annotation.get("annotation_transcript", ""))
        ann_symbol = str(annotation.get("annotation_symbol", ""))
        ann_identity = _as_float(annotation.get("selected_locus_annotation_identity"), float("nan"))
        ann_conc = str(annotation.get("selected_locus_annotation_concordance", "NOT_TESTABLE"))
        orf = (r or {}).get("orf_qc", {}) or {}
        orthology_warning = str((r or {}).get("orthology_warning", ""))
        locus_ann = ((r or {}).get("locus", {}) or {}).get("annotation_locus_concordant", None)
        orthology_conflict = bool(
            orthology_warning or ann_conc.startswith("DISCORDANT") or locus_ann is False
        )

        rf = (r or {}).get("toga_reading_frame", {}) or {}
        cesar2 = (r or {}).get("cesar2", {}) or {}
        wide_syn = (r or {}).get("wide_locus_synteny", {}) or {}

        if not r or r.get("status") != "ok":
            state, reason, callable_fraction = "UNKNOWN", "assembly analysis not callable", float("nan")
            disruptive = []; strong = []; provisional = []; derived = []; promoted = []; locally_validated = []
            validated_frame_delta_sum = 0; validated_frame_offset_mod3 = 0
        else:
            ex = r.get("exons", []) or []
            n = len(ex)
            callable_n = sum(1 for x in ex if x.get("confidence") in {"HIGH", "MEDIUM"} and float(x.get("coverage", 0) or 0) >= 0.70)
            callable_fraction = callable_n / n if n else 0.0
            disruptive = [e for e in r.get("events", []) if e.get("gene_disrupting") and e.get("confidence") in {"HIGH", "MEDIUM"}]
            provisional = [e for e in disruptive if (
                str(e.get("event_type", "")).startswith("potential_splice_") or
                str(e.get("event_type", "")).startswith("candidate_") or
                str(e.get("evidence_class", "")) == "alignment_gap_candidate"
            )]
            derived = [e for e in disruptive if str(e.get("event_type", "")) == "frameshift_induced_stop"]
            direct_raw = [e for e in disruptive if e not in provisional and e not in derived]
            # Substitution-based disabling codons must map as a contiguous genomic codon.
            # Whole-exon deletions already require recovered flanking exons and an assembled
            # intervening interval, so they remain direct evidence. Other unvalidated direct
            # projections are downgraded to provisional instead of causing an immediate LOST call.
            strong = []
            unvalidated_direct = []
            for e in direct_raw:
                et = str(e.get("event_type", ""))
                if et in {"premature_stop", "start_lost", "stop_lost"}:
                    (strong if truthy(e.get("direct_local_validated", False)) else unvalidated_direct).append(e)
                elif et == "probable_exon_deletion":
                    strong.append(e)
                else:
                    unvalidated_direct.append(e)
            provisional.extend(unvalidated_direct)
            promoted = []
            locally_validated = []
            for e in provisional:
                et = str(e.get("event_type", ""))
                if "frameshift" not in et:
                    continue
                if truthy(e.get("local_indel_validated", False)):
                    locally_validated.append(e)
                try:
                    if event_signature(pd.Series(e)) in promoted_keys:
                        promoted.append(e)
                except Exception:
                    pass

            # v3.8 event-adjudication tiers supersede BLAST-gap promotion heuristics whenever
            # present. Only E3/E4 gene-disrupting lesions explicitly marked loss_support_event
            # are allowed to become strong structural evidence.
            v38_adjudicated = [e for e in (r.get("events", []) or []) if e.get("event_evidence_level")]
            if v38_adjudicated:
                disruptive = [e for e in (r.get("events", []) or []) if truthy(e.get("gene_disrupting")) and str(e.get("confidence", "MEDIUM")) in {"HIGH","MEDIUM"}]
                derived = [e for e in disruptive if str(e.get("event_type", "")) == "frameshift_induced_stop"]
                strong = [e for e in disruptive if truthy(e.get("loss_support_event")) and _event_evidence_rank(e.get("event_evidence_level")) >= 3]
                provisional = [e for e in disruptive if e not in strong and e not in derived]
                promoted = []
                locally_validated = [e for e in strong if "frameshift" in str(e.get("event_type", "")) and str(e.get("event_type", "")) != "frameshift_induced_stop"]

            validated_frame_delta_sum = sum(int(e.get("frame_delta", 0) or 0) for e in locally_validated)
            validated_frame_offset_mod3 = validated_frame_delta_sum % 3
            validated_uncompensated_frameshift = bool(locally_validated and validated_frame_offset_mod3 != 0)
            severe_orf = bool(orf.get("severe_orf_disruption", False) or (orf.get("internal_stop_count", 0) or 0) > 0)
            is_outgroup = str(p.get("Panel Role", "")) in {"land", "hippo"}
            high_conf_intact_annotation = bool(
                annotation_can_veto_loss and ann_conc == "CONCORDANT" and
                (not math.isfinite(ann_identity) or ann_identity >= 0.90) and callable_fraction >= 0.90
            )
            replicated_strong = [
                e for e in strong
                if str(e.get("event_evidence_level", "")) == "E4_REPLICATED"
                and truthy(e.get("independent_assembly_replication"))
                and truthy(e.get("replication_independence_verified"))
                and _event_can_support_loss_after_replication(e)
            ]
            replicated_direct = [
                e for e in replicated_strong
                if str(e.get("event_type","")) in {"premature_stop","start_lost","stop_lost","probable_exon_deletion"}
                or "frameshift" in str(e.get("event_type",""))
            ]
            if orthology_conflict:
                state = "UNKNOWN"
                reason = "ORTHOLOGY_CONFLICT: selected de-novo locus disagrees with the species-specific annotated locus/CDS"
            elif high_conf_intact_annotation:
                # A full, locus-concordant intact transcript from this species is stronger than one
                # alignment-derived lesion. Do not call loss unless multiple truly independent
                # replicated lesions make the annotation itself suspect; even then remain UNKNOWN
                # until read/transcript evidence resolves the conflict.
                if len(replicated_direct) >= 1:
                    state = "UNKNOWN"
                    reason = (
                        f"HIGH_CONFIDENCE_ANNOTATION_CONFLICT: intact locus-concordant transcript ({ann_tx or ann_symbol}) "
                        f"conflicts with {len(replicated_direct)} disabling lesion(s) replicated in genuinely independent assemblies; "
                        "read/transcript validation required before overriding the intact annotation"
                    )
                else:
                    state = "INTACT"
                    reason = (
                        f"HIGH_CONFIDENCE_ANNOTATION_RESCUE: intact protein-coding transcript ({ann_tx or ann_symbol}) is "
                        f"locus-concordant (identity={ann_identity:.3f}) with >=90% callable CDS; single/alignment-derived "
                        "conflicting lesions are treated as noise unless independently replicated by distinct assembly families"
                    )
            elif strong and annotation_can_veto_loss:
                state = "UNKNOWN"
                reason = (
                    f"ANNOTATION_CONFLICT: {len(strong)} validated disruptive event(s) conflict with an intact "
                    f"NCBI protein-coding transcript ({ann_tx or ann_symbol or 'annotated model'}); stronger independent sequence evidence is required"
                )
            elif replicated_strong and is_outgroup and len(replicated_strong) < 2:
                state = "UNKNOWN"
                reason = (
                    "OUTGROUP_SINGLE_REPLICATED_LESION: one disabling allele is replicated in a genuinely independent assembly, "
                    "but a terrestrial/hippo loss requires a second independent lesion or read/transcript confirmation"
                )
            elif replicated_strong:
                state = "LOST"
                reason = f"{len(replicated_strong)} exact central disabling lesion(s) replicated in genuinely independent same-species assemblies (E4)"
            elif strong and is_outgroup and len(strong) < 2:
                state = "UNKNOWN"
                reason = (
                    "OUTGROUP_SINGLE_LESION_UNCONFIRMED: one direct disabling projection is present but no intact annotation "
                    "was recovered; require a second independent lesion, ortholog annotation, or read-level validation before "
                    "calling a terrestrial/hippo outgroup LOST"
                )
            elif strong:
                state = "LOST"
                reason = f"{len(strong)} locally validated direct medium/high-confidence disruptive event(s) not contradicted by a clean veto-capable intact annotation"
            elif validated_uncompensated_frameshift and annotation_can_veto_loss:
                state = "UNKNOWN"
                reason = (
                    f"ANNOTATION_CONFLICT: {len(locally_validated)} locally geometry-validated frameshift candidate(s) leave "
                    f"a net frame offset of {validated_frame_offset_mod3}, but conflict with an intact NCBI protein-coding "
                    "annotation; independent read/assembly validation required"
                )
            elif validated_uncompensated_frameshift and audit_usable_current and not annotation_intact:
                state = "LOST"
                reason = (
                    f"{len(locally_validated)} candidate frameshift(s) independently validated by two-sided genomic span geometry "
                    f"leave an uncompensated coding-frame offset of {validated_frame_offset_mod3}, with no intact NCBI annotation"
                )
            elif locally_validated and validated_frame_offset_mod3 == 0:
                state = "UNKNOWN"
                reason = (
                    f"{len(locally_validated)} locally validated frameshift candidate(s) are present but their validated frame "
                    "deltas compensate to modulo 0; no independent direct disabling lesion proves loss"
                )
            elif promoted and not annotation_can_veto_loss:
                state = "LOST"
                reason = f"{len(promoted)} shared candidate frameshift event(s) promoted by strict phylogenetic + local-geometry + ORF validation"
            elif annotation_can_veto_loss and ann_conc.startswith("CONCORDANT"):
                state = "INTACT"
                if provisional:
                    reason = (
                        f"intact NCBI protein-coding annotation is concordant with selected locus; "
                        f"{len(provisional)} BLAST-gap/splice candidate(s) retained as provisional only"
                    )
                else:
                    reason = "intact NCBI protein-coding annotation is concordant with selected locus and no direct disruption is present"
            elif provisional and bool(orf.get("orf_structurally_intact", False)) and callable_fraction >= 0.75:
                state = "UNKNOWN"
                reason = (
                    f"NO_VALIDATED_LOSS_LESION: {len(provisional)} provisional alignment/splice candidate(s) are present and "
                    "the reconstructed CDS retains an in-frame ORF without internal stops. This is absence of direct loss evidence, "
                    "not a high-confidence functional-gene call."
                )
            elif provisional:
                state = "UNKNOWN"
                reason = f"only provisional alignment-gap/splice evidence ({len(provisional)} event(s)); not promoted to gene loss"
            elif annotation_can_veto_loss and ann_conc == "NOT_TESTABLE" and callable_fraction >= 0.75:
                state = "INTACT"
                reason = "intact NCBI protein-coding annotation plus >=75% callable CDS; locus concordance could not be quantified"
            elif callable_fraction >= 0.80:
                state = "UNKNOWN"
                reason = "NO_VALIDATED_LOSS_LESION: >=80% of coding exons are callable, but recovery alone is not a hard INTACT call without concordant annotation or independent clean gene-model evidence"
            else:
                state = "UNKNOWN"
                reason = "insufficient callable coding sequence for confident absence"

        rows.append({
            "species_key": sp, "panel_slot": p.get("Panel Slot", ""), "panel_role": p.get("Panel Role", ""),
            "panel_suborder": p.get("Panel Suborder", ""), "panel_clade": p.get("Panel Clade", ""),
            "panel_analysis_tier": p.get("Panel Analysis Tier", "PRIMARY"),
            "panel_qc_tier": p.get("Panel QC Tier", ""), "gene_state": state,
            "callable_exon_fraction": callable_fraction, "state_reason": reason,
            "annotation_status": ann_status, "annotation_intact": annotation_intact,
            "annotation_can_veto_loss": annotation_can_veto_loss,
            "annotation_clean_intact": truthy(annotation.get("annotation_clean_intact", False)),
            "annotation_exception_class": annotation_exception_class,
            "annotation_exception_details": annotation_exception_details,
            "annotation_exception_present": truthy(annotation.get("annotation_exception_present", False)),
            "annotation_transl_except_present": truthy(annotation.get("annotation_transl_except_present", False)),
            "annotation_microintron_overlap_count": _as_int(annotation.get("annotation_microintron_overlap_count"), 0) or 0,
            "annotation_symbol": ann_symbol, "annotation_transcript": ann_tx,
            "annotation_locus_identity": ann_identity,
            "annotation_locus_concordance": ann_conc,
            "orthology_conflict": orthology_conflict,
            "reconstructed_orf_intact": bool(orf.get("orf_structurally_intact", False)),
            "reconstructed_internal_stop_count": int(orf.get("internal_stop_count", 0) or 0),
            "reconstructed_length_mod3": int(orf.get("length_mod3", 0) or 0),
            "disruptive_event_count": len(disruptive),
            "strong_disruptive_event_count": len(strong) if r and r.get("status") == "ok" else 0,
            "promoted_shared_frameshift_count": len(promoted) if r and r.get("status") == "ok" else 0,
            "locally_validated_frameshift_count": len(locally_validated) if r and r.get("status") == "ok" else 0,
            "validated_frame_delta_sum": validated_frame_delta_sum if r and r.get("status") == "ok" else 0,
            "validated_frame_offset_mod3": validated_frame_offset_mod3 if r and r.get("status") == "ok" else 0,
            "provisional_disruptive_event_count": len(provisional) if r and r.get("status") == "ok" else 0,
            "derived_consequence_event_count": len(derived) if r and r.get("status") == "ok" else 0,
            "disruptive_events": ";".join(sorted({str(x.get("event_type", "")) for x in disruptive})),
            "e3_validated_loss_event_count": sum(1 for x in (r.get("events", []) if r else []) if truthy(x.get("loss_support_event")) and _event_evidence_rank(x.get("event_evidence_level")) >= 3),
            "e3_shared_loss_event_count": sum(1 for x in (r.get("events", []) if r else []) if truthy(x.get("loss_support_event")) and _event_evidence_rank(x.get("event_evidence_level")) >= 3 and (truthy(x.get("msa_phylogenetic_coherent")) or (_as_int(x.get("phylogenetic_exact_event_carrier_count"),0) or 0) >= 2)),
            "e2_supported_event_count": sum(1 for x in (r.get("events", []) if r else []) if str(x.get("event_evidence_level", "")) == "E2_SUPPORTED"),
            "e2_supported_disruptive_event_count": sum(1 for x in (r.get("events", []) if r else []) if str(x.get("event_evidence_level", "")) == "E2_SUPPORTED" and truthy(x.get("gene_disrupting")) and not _event_has_causal_veto(x)),
            "e0_noise_event_count": sum(1 for x in (r.get("events", []) if r else []) if str(x.get("event_evidence_level", "")) == "E0_NOISE"),
            "miniprot_status": str(((r or {}).get("miniprot", {}) or {}).get("status", "NOT_RUN")),
            "miniprot_selected_locus_supported": truthy(((r or {}).get("miniprot", {}) or {}).get("selected_locus_supported", False)),
            "ancestral_alignment_loss_veto_event_count": sum(1 for x in (r.get("events", []) if r else []) if truthy(x.get("ancestral_alignment_loss_veto"))),
            "ancestral_alignment_high_quality_event_count": sum(1 for x in (r.get("events", []) if r else []) if str(x.get("ancestral_alignment_quality", "")) == "HIGH" and truthy(x.get("gene_disrupting"))),
            "ancestral_alignment_low_quality_event_count": sum(1 for x in (r.get("events", []) if r else []) if str(x.get("ancestral_alignment_quality", "")) == "LOW" and truthy(x.get("gene_disrupting"))),
            "cross_species_loss_veto_event_count": sum(1 for x in (r.get("events", []) if r else []) if truthy(x.get("cross_species_loss_veto"))),
            "cross_species_lineage_specific_event_count": sum(1 for x in (r.get("events", []) if r else []) if str(x.get("cross_species_reconciliation_status", "")) == "LINEAGE_SPECIFIC_WITH_CONSERVED_FLANKS"),
            "cross_species_shared_intact_like_event_count": sum(1 for x in (r.get("events", []) if r else []) if str(x.get("cross_species_reconciliation_status", "")) == "SHARED_WITH_INTACT_LIKE_RELATIVE"),
            "gene_level_loss_veto_event_count": sum(1 for x in (r.get("events", []) if r else []) if truthy(x.get("gene_level_loss_veto"))),
            "gene_level_compensating_indel_event_count": sum(1 for x in (r.get("events", []) if r else []) if truthy(x.get("compensating_indel_cluster"))),
            "gene_level_outgroup_single_lesion_conflict": truthy((r or {}).get("gene_level_outgroup_single_lesion_conflict", False)),
            "gene_level_conflict_reason": str((r or {}).get("gene_level_conflict_reason", "") or ""),
            "cesar2_status": str(cesar2.get("status", "NOT_RUN")),
            "cesar2_parsed_exon_count": _as_int(cesar2.get("parsed_exon_count"), 0) or 0,
            "cesar2_frameshift_exon_count": _as_int(cesar2.get("frameshift_exon_count"), 0) or 0,
            "cesar2_internal_stop_exon_count": _as_int(cesar2.get("internal_stop_exon_count"), 0) or 0,
            "cesar2_all_parsed_exons_intact": truthy(cesar2.get("all_parsed_exons_intact", False)),
            "wide_synteny_status": str(wide_syn.get("status", "NOT_TESTED")),
            "wide_synteny_score": _as_float(wide_syn.get("wide_synteny_score"), float("nan")),
            "wide_synteny_supported": truthy(wide_syn.get("wide_synteny_supported", False)),
            "wide_synteny_strong": truthy(wide_syn.get("wide_synteny_strong", False)),
            "toga_central_gim_count": _as_int(rf.get("central_gim_count"), 0) or 0,
            "toga_combined_gim_signal_count": _as_int(rf.get("combined_gim_signal_count"), 0) or 0,
            "toga_central_gim_exon_count": _as_int(rf.get("central_gim_exon_count"), 0) or 0,
            "toga_intact_reading_frame_fraction": _as_float(rf.get("intact_reading_frame_fraction"), float("nan")),
            "toga_sense_codon_fraction": _as_float(rf.get("sense_codon_fraction"), float("nan")),
            "toga_reading_frame_class_hint": str(rf.get("class_hint", "NOT_TESTED")),
        })
    return pd.DataFrame(rows)


def gene_level_sanity_check(states_df: pd.DataFrame, results: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Detect systematic alignment/orthology patterns that should block molecular dating."""
    if states_df is None or states_df.empty:
        return {"status": "NO_DATA", "block_paml": True, "reason": "no species states"}
    ann_intact = int(states_df.get("annotation_intact", pd.Series(dtype=bool)).fillna(False).astype(bool).sum()) if "annotation_intact" in states_df else 0
    ann_conflicts = int(states_df.get("state_reason", pd.Series(dtype=str)).astype(str).str.contains("ANNOTATION_CONFLICT|ORTHOLOGY_CONFLICT", regex=True).sum())
    unknown = int((states_df.gene_state == "UNKNOWN").sum())
    lost = int((states_df.gene_state == "LOST").sum())
    state_species = set(states_df.species_key.astype(str)) if "species_key" in states_df else set()
    candidate_carrier_species = set(); candidate_gap_events=[]
    for r in results:
        sp = str(r.get("species_key", ""))
        if sp not in state_species:
            continue
        cev=[e for e in (r.get("events", []) or []) if str(e.get("event_type", "")).startswith(("candidate_frameshift_", "candidate_large_frameshift_"))]
        if cev:
            candidate_carrier_species.add(sp); candidate_gap_events.extend(cev)
    candidate_carriers = len(candidate_carrier_species)
    candidate_noise = sum(_event_evidence_rank(e.get("event_evidence_level")) <= 1 for e in candidate_gap_events if e.get("event_evidence_level"))
    candidate_validated = sum(_event_evidence_rank(e.get("event_evidence_level")) >= 3 for e in candidate_gap_events if e.get("event_evidence_level"))
    adjudicated_n = sum(bool(e.get("event_evidence_level")) for e in candidate_gap_events)
    noise_fraction = candidate_noise/adjudicated_n if adjudicated_n else float("nan")
    systematic_gap = candidate_carriers >= max(5, int(math.ceil(0.50 * len(states_df)))) and ann_intact >= 2
    if systematic_gap and math.isfinite(noise_fraction) and noise_fraction >= 0.70:
        status = "SYSTEMATIC_ALIGNMENT_GAP_NOISE_RESOLVED"
        reason = (
            f"raw BLAST-gap frameshifts occur in {candidate_carriers}/{len(states_df)} species, but v3.8 independent adjudication "
            f"classifies {candidate_noise}/{adjudicated_n} ({noise_fraction:.1%}) as E0/E1 noise/candidates; only {candidate_validated} reach E3/E4"
        )
    elif systematic_gap:
        status = "SYSTEMATIC_ALIGNMENT_GAP_PATTERN"
        reason = (
            f"candidate BLAST-gap frameshifts occur in {candidate_carriers}/{len(states_df)} species while "
            f"{ann_intact} species have intact protein-coding annotations; v3.8 could not independently dismiss most gaps as noise"
        )
    elif ann_conflicts >= 3:
        status = "MULTIPLE_ANNOTATION_OR_ORTHOLOGY_CONFLICTS"
        reason = f"{ann_conflicts} species show annotation/orthology conflicts requiring validation"
    else:
        status = "PASS"
        reason = "no gene-wide systematic alignment/annotation failure pattern detected"
    # Formal molecular dating requires a stable state reconstruction. Systematic alignment noise
    # is tolerated only when enough terrestrial/hippo outgroups are confidently intact and the
    # unknown fraction is modest; otherwise the apparent ancestral branch can shift simply by
    # assigning UNKNOWN tips to LOST under parsimony.
    outgroups = states_df[states_df.panel_role.isin(["land", "hippo"])] if "panel_role" in states_df else pd.DataFrame()
    out_intact = int((outgroups.gene_state == "INTACT").sum()) if not outgroups.empty else 0
    out_unknown = int((outgroups.gene_state == "UNKNOWN").sum()) if not outgroups.empty else 0
    block = bool(
        (status == "SYSTEMATIC_ALIGNMENT_GAP_PATTERN" and (out_intact < 3 or out_unknown >= 2)) or
        (status == "MULTIPLE_ANNOTATION_OR_ORTHOLOGY_CONFLICTS" and unknown >= 3)
    )
    return {
        "status": status, "block_paml": block, "reason": reason,
        "species": len(states_df), "lost": lost, "unknown": unknown,
        "intact_annotations": ann_intact, "annotation_or_orthology_conflicts": ann_conflicts,
        "species_with_candidate_frameshift_gaps": candidate_carriers,
        "candidate_gap_event_count": len(candidate_gap_events), "candidate_gap_noise_or_candidate_count": candidate_noise,
        "candidate_gap_e3_e4_count": candidate_validated, "candidate_gap_noise_fraction": noise_fraction,
        "outgroup_intact": out_intact, "outgroup_unknown": out_unknown,
    }

def infer_cetacean_stem_gene_loss(states_df: pd.DataFrame, tree_path: Path) -> Dict[str, Any]:
    tree = Phylo.read(str(tree_path), "newick")
    state_map = {}
    for _, r in states_df.iterrows():
        state_map[str(r.species_key)] = 1 if r.gene_state == "LOST" else 0 if r.gene_state == "INTACT" else None
    inf = fitch_event(tree, state_map)
    origins = [x["node"] for x in inf["origins"]]
    mys = states_df[states_df.panel_suborder == "Mysticeti"]
    odo = states_df[states_df.panel_suborder == "Odontoceti"]
    land = states_df[states_df.panel_role.isin(["land", "hippo"])]
    hip = states_df[states_df.panel_role == "hippo"]
    metrics = {
        "mysticeti_lost": int((mys.gene_state == "LOST").sum()),
        "mysticeti_callable": int(mys.gene_state.isin(["LOST", "INTACT"]).sum()),
        "odontoceti_lost": int((odo.gene_state == "LOST").sum()),
        "odontoceti_callable": int(odo.gene_state.isin(["LOST", "INTACT"]).sum()),
        "land_intact": int((land.gene_state == "INTACT").sum()),
        "land_callable": int(land.gene_state.isin(["LOST", "INTACT"]).sum()),
        "hippo_intact": int((hip.gene_state == "INTACT").sum()),
        "hippo_callable": int(hip.gene_state.isin(["LOST", "INTACT"]).sum()),
        "parsimony_score": inf["parsimony_score"],
        "inferred_origins": " | ".join(origins),
        "inferred_reversions": " | ".join(x["node"] for x in inf["reversions"]),
    }
    # Stringent by design. We require both major cetacean suborders and intact
    # terrestrial evidence, including hippo when callable.
    stem = (
        "Cetacea" in origins and
        metrics["mysticeti_lost"] >= 2 and metrics["odontoceti_lost"] >= 4 and
        metrics["land_intact"] >= 3 and
        (metrics["hippo_callable"] == 0 or metrics["hippo_intact"] >= 1) and
        not inf["reversions"]
    )
    metrics["cetacean_stem_loss_supported"] = bool(stem)
    metrics["decision"] = (
        "SUPPORTED: loss maps to the stem branch leading to crown Cetacea"
        if stem else
        "NOT SUPPORTED at stringent stem-lineage criteria; inspect species states and event mapping"
    )
    return metrics


def cetacean_stem_shared_events(phy_df: pd.DataFrame, species_events: pd.DataFrame,
                                 panel: pd.DataFrame) -> pd.DataFrame:
    if phy_df.empty or species_events.empty:
        return pd.DataFrame()
    cet = _slot_members(panel, role="cetacean")
    land = _slot_members(panel, role="land") | _slot_members(panel, role="hippo")
    mys = _slot_members(panel, suborder="Mysticeti")
    odo = _slot_members(panel, suborder="Odontoceti")
    rows = []
    for _, pr in phy_df.iterrows():
        key = pr["event_key"]
        et = str(pr.get("event_type", ""))
        # v3.8 formal stem-event tables use adjudicated biological evidence rather than event
        # names. A BLAST-discovered frameshift may enter only after E3/E4 independent genomic
        # validation; an in-frame deletion is excluded even when it is a real clade marker.
        gene_disrupting_mask = species_events.get("gene_disrupting", pd.Series(False, index=species_events.index)).astype(str).str.lower().isin(["true", "1"])
        loss_support_mask = species_events.get("loss_support_event", pd.Series(False, index=species_events.index)).astype(str).str.lower().isin(["true", "1"])
        evrank = species_events.get("event_evidence_level", pd.Series("", index=species_events.index)).map(EVENT_EVIDENCE_ORDER).fillna(-1)
        sg = species_events[(species_events.event_key == key) & species_events.species_event_confidence.isin(["HIGH", "MEDIUM"]) & gene_disrupting_mask & loss_support_mask & (evrank >= 3)]
        pos = set(sg.species_key.astype(str))
        if not pos:
            continue
        land_pos = pos & land
        cet_pos = pos & cet
        support_frac = _as_float(pr.get("mrca_callable_support_fraction"), float("nan"))
        no_reversal = not str(pr.get("inferred_reversions", "")).strip() or str(pr.get("inferred_reversions", "")).strip().lower() == "nan"
        if (len(cet_pos & mys) >= 2 and len(cet_pos & odo) >= 2 and not land_pos and
                "Cetacea" in str(pr.get("inferred_origins", "")) and no_reversal and
                (pd.isna(support_frac) or support_frac >= 0.60)):
            rr = dict(pr)
            rr.update({
                "cetacean_positive_species": len(cet_pos),
                "mysticeti_positive_species": len(cet_pos & mys),
                "odontoceti_positive_species": len(cet_pos & odo),
                "terrestrial_positive_species": 0,
                "event_evidence_class": ("PROVISIONAL" if str(pr.get("event_type", "")).startswith(("potential_splice_", "candidate_")) else "DIRECT_DISRUPTION"),
                "stem_branch_older_bound_ma": DEFAULT_WHIPPOMORPHA_AGE_MA,
                "stem_branch_younger_bound_ma": DEFAULT_CETACEA_AGE_MA,
            })
            rows.append(rr)
    return pd.DataFrame(rows)



def summarize_validation_gene_states(validation_states: pd.DataFrame) -> pd.DataFrame:
    """Summarize validation-only genomes without allowing them to change the primary call."""
    if validation_states is None or validation_states.empty:
        return pd.DataFrame([{
            "validation_species": 0,
            "validation_cetaceans_lost": 0,
            "validation_cetaceans_intact": 0,
            "validation_cetaceans_unknown": 0,
            "validation_outgroups_intact": 0,
            "validation_outgroups_lost": 0,
            "interpretation": "No validation-only genomes were selected.",
        }])
    cet = validation_states[validation_states.panel_role == "cetacean"]
    out = validation_states[validation_states.panel_role.isin(["land", "hippo"])]
    n_cet_lost = int((cet.gene_state == "LOST").sum())
    n_cet_intact = int((cet.gene_state == "INTACT").sum())
    n_cet_unknown = int((cet.gene_state == "UNKNOWN").sum())
    n_out_intact = int((out.gene_state == "INTACT").sum())
    n_out_lost = int((out.gene_state == "LOST").sum())
    if n_cet_intact or n_out_lost:
        interpretation = "VALIDATION CONFLICT: at least one validation cetacean is confidently intact or a validation outgroup is lost; inspect locus/event evidence."
    elif n_cet_lost:
        interpretation = "VALIDATION SUPPORT: one or more validation-only cetaceans independently show gene-disrupting evidence and no validation conflict was observed."
    else:
        interpretation = "VALIDATION INCONCLUSIVE: validation genomes were mostly unresolved or lacked strong disruption calls."
    return pd.DataFrame([{
        "validation_species": len(validation_states),
        "validation_cetaceans_lost": n_cet_lost,
        "validation_cetaceans_intact": n_cet_intact,
        "validation_cetaceans_unknown": n_cet_unknown,
        "validation_outgroups_intact": n_out_intact,
        "validation_outgroups_lost": n_out_lost,
        "interpretation": interpretation,
    }])


def validation_support_for_primary_stem_events(stem_events: pd.DataFrame,
                                               species_events: pd.DataFrame,
                                               species_exons: pd.DataFrame,
                                               validation_panel: pd.DataFrame) -> pd.DataFrame:
    """Check exact PRIMARY stem-event signatures in validation-only genomes.

    A validation genome never creates a stem event. It can only add corroboration,
    demonstrate callable absence of that exact lesion, or expose an outgroup conflict.
    """
    if stem_events is None or stem_events.empty or validation_panel is None or validation_panel.empty:
        return pd.DataFrame()
    val_species = set(validation_panel["Species Key"].astype(str))
    role_map = dict(zip(validation_panel["Species Key"].astype(str), validation_panel["Panel Role"].astype(str)))
    sub_map = dict(zip(validation_panel["Species Key"].astype(str), validation_panel.get("Panel Suborder", pd.Series("", index=validation_panel.index)).astype(str)))
    rows = []
    for _, ev in stem_events.iterrows():
        key = str(ev.get("event_key", ""))
        sg = species_events[(species_events.event_key.astype(str) == key) &
                            species_events.species_key.astype(str).isin(val_species) &
                            species_events.species_event_confidence.isin(["HIGH", "MEDIUM"])] if not species_events.empty else pd.DataFrame()
        positive = set(sg.species_key.astype(str)) if not sg.empty else set()
        callable_absent = set()
        exi = ev.get("exon_index")
        if exi is not None and not pd.isna(exi) and species_exons is not None and not species_exons.empty:
            try:
                exi_int = int(float(exi))
                ex = species_exons[pd.to_numeric(species_exons["exon_index"], errors="coerce") == exi_int]
                for _, r in ex.iterrows():
                    sp = str(r.get("species_key", ""))
                    if sp not in val_species or sp in positive:
                        continue
                    if (_as_int(r.get("medium_or_high_assemblies"), 0) or 0) >= 1 and _as_float(r.get("coverage_max"), 0.0) >= 0.75:
                        callable_absent.add(sp)
            except Exception:
                pass
        pos_cet = sorted(sp for sp in positive if role_map.get(sp) == "cetacean")
        pos_out = sorted(sp for sp in positive if role_map.get(sp) in {"land", "hippo"})
        absent_cet = sorted(sp for sp in callable_absent if role_map.get(sp) == "cetacean")
        if pos_out:
            interpretation = "CONFLICT: exact disruption is also present in a validation terrestrial/hippo outgroup."
        elif pos_cet and not absent_cet:
            interpretation = "CORROBORATED: exact primary stem-event signature is independently present in validation cetacean genome(s)."
        elif pos_cet and absent_cet:
            interpretation = "MIXED: some validation cetaceans support the exact lesion while others have callable absence; gene loss may still be shared through different lesions."
        elif absent_cet:
            interpretation = "NO EXACT-MUTATION SUPPORT: callable validation cetaceans lack this exact lesion; this does not by itself refute lineage-wide gene loss."
        else:
            interpretation = "INCONCLUSIVE: validation genomes were not callable for this exact event."
        rows.append({
            "event_key": key,
            "event_type": ev.get("event_type", ""),
            "exon_index": ev.get("exon_index", ""),
            "validation_positive_cetaceans": len(pos_cet),
            "validation_positive_cetacean_species": ";".join(pos_cet),
            "validation_callable_absent_cetaceans": len(absent_cet),
            "validation_callable_absent_cetacean_species": ";".join(absent_cet),
            "validation_positive_outgroups": len(pos_out),
            "validation_positive_outgroup_species": ";".join(pos_out),
            "interpretation": interpretation,
        })
    return pd.DataFrame(rows)

def _codonize_projection(seq: str, events: Sequence[Dict[str, Any]], ref_len: int) -> Tuple[str, Dict[str, Any]]:
    s = (seq or "").upper().replace("U", "T")
    if len(s) < ref_len:
        s += "N" * (ref_len - len(s))
    elif len(s) > ref_len:
        s = s[:ref_len]
    chars = list(s)
    masked_codons = set()
    # Mask codons directly affected by frame-changing events. Downstream coordinates stay
    # anchored to the primary reference, so the alignment does not inherit the frameshift.
    for e in events or []:
        et = str(e.get("event_type", ""))
        if "frameshift" not in et:
            continue
        # Candidate BLAST-gap indels are not allowed to remove otherwise usable codons from
        # PAML. Explicit deletions are already represented as N in the reference projection.
        if et.startswith("candidate_") or str(e.get("evidence_class", "")) == "alignment_gap_candidate":
            continue
        cp = _as_int(e.get("codon_pos"), None)
        if cp:
            masked_codons.add(cp)
    ncod = len(chars) // 3
    stop_masked = 0
    unknown_masked = 0
    out = []
    for c in range(1, ncod + 1):
        cod = "".join(chars[(c-1)*3:c*3])
        if c in masked_codons or set(cod) - DNA:
            out.append("NNN")
            unknown_masked += 1
            continue
        aa = str(Seq(cod).translate())
        if aa == "*":
            out.append("NNN")
            stop_masked += 1
        else:
            out.append(cod)
    return "".join(out), {
        "frameshift_codons_masked": len(masked_codons),
        "stop_codons_masked": stop_masked,
        "unknown_codons_masked": unknown_masked,
    }


def build_codon_alignment(outdir: Path, ref_cds: str, results: List[Dict[str, Any]],
                          panel: pd.DataFrame) -> Tuple[Path, Path, pd.DataFrame, Dict[str, str]]:
    adir = outdir / "selection_and_timing" / "codon_alignment"
    adir.mkdir(parents=True, exist_ok=True)
    # Remove the terminal stop column entirely if the reference contains it.
    effective_len = len(ref_cds) - 3 if len(ref_cds) >= 3 and str(Seq(ref_cds[-3:]).translate()) == "*" else len(ref_cds)
    effective_len -= effective_len % 3
    by_sp = {str(r.get("species_key")): r for r in results if r.get("status") == "ok"}
    seqs = {}
    audit_rows = []
    name_map = {}
    used = set()
    for _, p in panel.iterrows():
        sp = str(p["Species Key"])
        r = by_sp.get(sp)
        if not r:
            continue
        proj = str(r.get("target_cds_reference_projection", ""))
        if not proj:
            continue
        clean, audit = _codonize_projection(proj, r.get("events", []), effective_len)
        if len(clean) != effective_len:
            continue
        base = re.sub(r"[^A-Za-z0-9_]", "_", sp.replace(" ", "_"))[:28] or "taxon"
        nm = base
        k = 2
        while nm in used:
            nm = (base[:24] + f"_{k}")[:28]; k += 1
        used.add(nm)
        name_map[sp] = nm
        seqs[nm] = clean
        audit_rows.append({"species_key": sp, "paml_name": nm, **audit,
                           "aligned_nt": len(clean), "N_fraction": clean.count("N") / max(1, len(clean))})
    if len(seqs) < 8:
        raise RuntimeError(f"Only {len(seqs)} species yielded usable codon projections; too few for robust branch analysis")
    fasta = adir / "cetacean_panel.codon_alignment.fasta"
    with open(fasta, "w") as f:
        for nm, seq in seqs.items():
            f.write(f">{nm}\n{seq}\n")
    phy = adir / "cetacean_panel.codon_alignment.phy"
    with open(phy, "w") as f:
        f.write(f" {len(seqs)} {effective_len}\n")
        for nm, seq in seqs.items():
            f.write(f"{nm}  {seq}\n")
    audit_df = pd.DataFrame(audit_rows)
    audit_df.to_csv(adir / "alignment_masking_audit.tsv", sep="\t", index=False)
    pd.DataFrame([{"species_key": k, "paml_name": v} for k, v in name_map.items()]).to_csv(
        adir / "species_name_map.tsv", sep="\t", index=False)
    (adir / "README.txt").write_text(
        "PAML-safe codon alignment method\n"
        "* Each target CDS is projected onto the primary-reference nucleotide coordinates.\n"
        "* Inserted bases are excluded from the PAML projection.\n"
        "* Explicit deletions and unresolved reference positions are N.\n"
        "* Codons directly affected by frame-changing indels are NNN.\n"
        "* Premature/terminal stop codons are NNN; the primary-reference terminal stop column is removed.\n"
        "This preserves homologous codon phase after frame-disrupting events rather than translating a shifted pseudogene frame.\n"
    )
    return fasta, phy, audit_df, name_map


def _tree_to_paml_labeled(panel_tree: Path, name_map: Dict[str, str], stem_loss: bool) -> str:
    tree = Phylo.read(str(panel_tree), "newick")
    # Keep only taxa present in alignment.
    keep = set(name_map)
    for tip in list(tree.get_terminals()):
        if tip.name not in keep:
            try:
                tree.prune(tip)
            except Exception:
                pass
    # Rename tips first.
    for tip in tree.get_terminals():
        tip.name = name_map.get(tip.name, safe_name(tip.name))
    parents, _ = assign_parents(tree)
    cet = next((c for c in tree.find_clades() if c.name == "Cetacea"), None)
    if cet is None:
        raise RuntimeError("Cetacea node missing from analysis tree")
    # PAML branch labels are placed after the child node/tip token. Category 1 is the
    # transitional cetacean stem, category 2 contains descendant pseudogenic branches.
    descendant_ids = {id(x) for x in cet.find_clades()}

    def render(cl) -> str:
        if cl.is_terminal():
            base = cl.name
        else:
            base = "(" + ",".join(render(x) for x in cl.clades) + ")"
        label = ""
        if cl is cet:
            label = " #1"
        elif id(cl) in descendant_ids:
            label = " #2"
        return base + label
    return render(tree.root) + ";\n"


def _parse_codeml_omegas(text: str) -> List[float]:
    patterns = [
        r"w \(dN/dS\) for branches:\s*([0-9eE+\-.\s]+)",
        r"omega \(dN/dS\) =\s*([0-9eE+\-.\s]+)",
    ]
    hits = []
    for pat in patterns:
        for m in re.finditer(pat, text):
            vals = []
            for x in re.findall(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", m.group(1)):
                try: vals.append(float(x))
                except ValueError: pass
            if vals:
                hits.append(vals)
    # Prefer a 3-category line and the latest occurrence.
    three = [x for x in hits if len(x) >= 3]
    return three[-1][:3] if three else (hits[-1] if hits else [])


def run_paml_branch_models(outdir: Path, alignment_phy: Path, panel_tree: Path,
                           name_map: Dict[str, str], codeml_exe: str,
                           stem_loss: bool) -> pd.DataFrame:
    pdir = outdir / "selection_and_timing" / "paml"
    pdir.mkdir(parents=True, exist_ok=True)
    labeled = _tree_to_paml_labeled(panel_tree, name_map, stem_loss)
    rows = []
    for cf_name, codon_freq in [("CF1", 1), ("CF2", 2)]:
        rdir = pdir / cf_name
        rdir.mkdir(parents=True, exist_ok=True)
        seq = rdir / "alignment.phy"
        tree = rdir / "tree.nwk"
        shutil.copy2(alignment_phy, seq)
        tree.write_text(labeled)
        ctl = rdir / "codeml.ctl"
        ctl.write_text(textwrap.dedent(f"""\
            seqfile = alignment.phy
            treefile = tree.nwk
            outfile = mlc.txt
            noisy = 3
            verbose = 1
            runmode = 0
            seqtype = 1
            CodonFreq = {codon_freq}
            clock = 0
            aaDist = 0
            model = 2
            NSsites = 0
            icode = 0
            Mgene = 0
            fix_kappa = 0
            kappa = 2
            fix_omega = 0
            omega = 0.5
            getSE = 0
            RateAncestor = 0
            Small_Diff = 5e-7
            cleandata = 0
            method = 0
        """))
        cp = subprocess.run([codeml_exe, ctl.name], cwd=str(rdir), stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, check=False)
        mlc = rdir / "mlc.txt"
        combined = (mlc.read_text(errors="replace") if mlc.exists() else "") + "\n" + cp.stdout + "\n" + cp.stderr
        omegas = _parse_codeml_omegas(combined)
        row = {
            "codon_frequency_model": cf_name, "CodonFreq": codon_freq,
            "returncode": cp.returncode, "omega_functional": float("nan"),
            "omega_transition": float("nan"), "omega_pseudogene_estimated": float("nan"),
            "omega_vector": ";".join(map(str, omegas)), "output": str(mlc),
        }
        if len(omegas) >= 3:
            row["omega_functional"], row["omega_transition"], row["omega_pseudogene_estimated"] = omegas[:3]
            row["omega_background_terrestrial"] = omegas[0]
            row["omega_cetacean_stem"] = omegas[1]
            row["omega_crown_cetacea"] = omegas[2]
            row["crown_category_interpretation"] = "post-loss pseudogenic" if stem_loss else "crown Cetacea (not assumed pseudogenic)"
        elif stem_loss:
            row["parse_warning"] = "Could not parse the expected three branch-category omega estimates"
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(pdir / "paml_omega_summary.tsv", sep="\t", index=False)
    return df


def meredith_component_times(total_branch_myr: float, omega_m: float, omega_f: float,
                             omega_p: float, functional_ds_ratio: float) -> Tuple[float, float]:
    """Resolve a mixed branch into functional and pseudogenic durations.

    Let r = dS_functional / dS_pseudogene.  The mixed omega satisfies
      omega_m = (omega_f*r*Tf + omega_p*Tp)/(r*Tf + Tp),  T=Tf+Tp.
    Solving gives the expression below. r=1 is Meredith's equal-dS model;
    r=0.7 reproduces their second model.
    """
    r = float(functional_ds_ratio)
    den = (omega_p - omega_m) + r * (omega_m - omega_f)
    if not all(math.isfinite(x) for x in [total_branch_myr, omega_m, omega_f, omega_p, r]):
        return float("nan"), float("nan")
    if total_branch_myr <= 0 or r <= 0 or den <= 0:
        return float("nan"), float("nan")
    tf = total_branch_myr * (omega_p - omega_m) / den
    tp = total_branch_myr - tf
    if tf < 0 or tp < 0 or tf > total_branch_myr or tp > total_branch_myr:
        return float("nan"), float("nan")
    return tf, tp


def build_loss_timing_report(outdir: Path, paml_df: pd.DataFrame, stem_info: Dict[str, Any],
                             older_age_ma: float, younger_age_ma: float) -> pd.DataFrame:
    tdir = outdir / "selection_and_timing"
    tdir.mkdir(parents=True, exist_ok=True)
    branch_duration = older_age_ma - younger_age_ma
    rows = []
    if stem_info.get("cetacean_stem_loss_supported") and branch_duration > 0 and not paml_df.empty:
        for _, r in paml_df.iterrows():
            wf = _as_float(r.get("omega_functional"))
            wm = _as_float(r.get("omega_transition"))
            wp_est = _as_float(r.get("omega_pseudogene_estimated"))
            for psource, wp in [("estimated_from_descendant_pseudogene_branches", wp_est), ("fixed_to_1", 1.0)]:
                for ds_model, ratio in [("equal_synonymous_rates", 1.0), ("functional_dS_0.7x_pseudogene_dS", 0.7)]:
                    tf, tp = meredith_component_times(branch_duration, wm, wf, wp, ratio)
                    loss_age = older_age_ma - tf if math.isfinite(tf) else float("nan")
                    valid = math.isfinite(loss_age) and younger_age_ma <= loss_age <= older_age_ma
                    rows.append({
                        "branch": "Whippomorpha_to_Cetacea_stem",
                        "older_node": "Whippomorpha", "older_bound_ma": older_age_ma,
                        "younger_node": "Cetacea", "younger_bound_ma": younger_age_ma,
                        "branch_duration_myr": branch_duration,
                        "codon_frequency_model": r.get("codon_frequency_model"),
                        "omega_functional": wf, "omega_mixed_stem": wm,
                        "omega_pseudogene": wp, "omega_pseudogene_source": psource,
                        "synonymous_rate_model": ds_model, "functional_to_pseudogene_dS_ratio": ratio,
                        "functional_duration_myr": tf, "pseudogenic_duration_myr": tp,
                        "estimated_loss_age_ma": loss_age,
                        "valid_within_phylogenetic_bracket": bool(valid),
                    })
    df = pd.DataFrame(rows)
    df.to_csv(tdir / "meredith_loss_timing_estimates.tsv", sep="\t", index=False)
    valid = df[df.get("valid_within_phylogenetic_bracket", pd.Series(dtype=bool)) == True] if not df.empty else pd.DataFrame()
    summary = {
        "cetacean_stem_loss_supported": bool(stem_info.get("cetacean_stem_loss_supported")),
        "phylogenetic_bracket_ma": [older_age_ma, younger_age_ma],
        "valid_meredith_estimate_count": len(valid),
        "meredith_min_age_ma": float(valid.estimated_loss_age_ma.min()) if len(valid) else None,
        "meredith_max_age_ma": float(valid.estimated_loss_age_ma.max()) if len(valid) else None,
        "meredith_median_age_ma": float(valid.estimated_loss_age_ma.median()) if len(valid) else None,
        "interpretation": (
            "Loss is phylogenetically bracketed on the cetacean stem; Meredith estimates refine its position within that branch."
            if stem_info.get("cetacean_stem_loss_supported") else
            "No stringent cetacean-stem loss was inferred, so a stem Meredith date is not reported."
        ),
    }
    (tdir / "loss_timing_summary.json").write_text(json.dumps(summary, indent=2))
    return df


def _event_query_sequences(event: Dict[str, Any], ref_cds: str, target_projection: str,
                           flank: int = 75) -> Tuple[str, str]:
    """Build compact intact/disrupted allele queries for independent-read validation.

    Indel alleles are reconstructed explicitly from the event call instead of relying on
    the reference-coordinate projection, which intentionally masks/deletes indel bases.
    """
    if str(event.get("event_type", "")).startswith("potential_splice_") and event.get("assembly_genomic_context"):
        return "", str(event.get("assembly_genomic_context", "")).upper()
    cds_pos = _as_int(event.get("cds_pos"), None)
    if not cds_pos:
        return "", ""
    pos0 = max(0, cds_pos - 1)
    length = max(1, _as_int(event.get("length"), 1) or 1)
    start = max(0, pos0 - flank)
    end = min(len(ref_cds), pos0 + flank + length + 3)
    ref = ref_cds[start:end].upper()
    local_pos = pos0 - start
    et = str(event.get("event_type", ""))
    tar = ""
    if et == "probable_exon_deletion":
        # A synthetic CDS exon-junction is not a valid genomic WGS query.  Export
        # the intact reference exon segment so reads can test residual exon coverage.
        return ref, ""
    if "deletion" in et and not et.startswith("candidate_"):
        tar = ref[:local_pos] + ref[min(len(ref), local_pos + length):]
    elif "insertion" in et and event.get("sequence"):
        ins = str(event.get("sequence", "")).upper()
        # event position is the reference anchor. Insert after the anchor base.
        anchor = min(len(ref), local_pos + 1)
        tar = ref[:anchor] + ins + ref[anchor:]
    elif event.get("alt_codon_seq") and event.get("codon_pos"):
        cp = _as_int(event.get("codon_pos"), None)
        if cp:
            cod0 = 3 * (cp - 1)
            a = cod0 - start
            tar = ref
            if 0 <= a <= len(ref) - 3:
                tar = ref[:a] + str(event.get("alt_codon_seq")).upper() + ref[a+3:]
    if not tar:
        proj = (target_projection or "").upper()
        if proj:
            tar = proj[start:min(len(proj), end)]
    return ref, tar


def discover_short_read_runs(species: str, max_runs: int = 3) -> List[Dict[str, Any]]:
    """Best-effort discovery of public Illumina WGS SRA runs without downloading reads."""
    term = f'"{species}"[Organism] AND WGS[Strategy] AND ILLUMINA[Platform] AND PAIRED[Layout]'
    try:
        u = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({
            "db":"sra", "term":term, "retmax":"30", "retmode":"json"
        })
        data = json.loads(urllib.request.urlopen(u, timeout=45).read().decode("utf-8"))
        ids = data.get("esearchresult", {}).get("idlist", [])
        if not ids:
            return []
        s = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({
            "db":"sra", "id":",".join(ids), "retmode":"json"
        })
        sm = json.loads(urllib.request.urlopen(s, timeout=45).read().decode("utf-8"))
        out = []
        for uid in sm.get("result", {}).get("uids", []):
            rec = sm.get("result", {}).get(uid, {})
            run_blob = str(rec.get("runs", ""))
            for m in re.finditer(r'<Run\s+acc="([SED]RR\d+)"([^>]*)', run_blob):
                attrs = m.group(2)
                spots_m = re.search(r'total_spots="(\d+)"', attrs)
                out.append({
                    "species_key": species, "sra_run": m.group(1),
                    "total_spots": int(spots_m.group(1)) if spots_m else None,
                    "search_term": term,
                })
        # largest datasets first, but cap to limit verification work.
        out.sort(key=lambda x: -(x.get("total_spots") or 0))
        seen = set(); uniq = []
        for x in out:
            if x["sra_run"] not in seen:
                seen.add(x["sra_run"]); uniq.append(x)
            if len(uniq) >= max_runs: break
        return uniq
    except Exception as e:
        logging.warning("SRA discovery failed for %s: %s", species, e)
        return []



def _mpileup_indel_support(bases: str, event_type: str, length: int, sequence: str = "") -> int:
    """Count pileup indel annotations matching the candidate allele."""
    b=str(bases or ""); want_ins="insertion" in str(event_type); want_del="deletion" in str(event_type)
    if not (want_ins or want_del): return 0
    sign="+" if want_ins else "-"; seq=str(sequence or "").upper(); count=0
    for m in re.finditer(r"([+-])(\d+)([ACGTNacgtn]+)", b):
        if m.group(1)!=sign: continue
        n=int(m.group(2)); s=m.group(3)[:n].upper()
        if n!=int(length): continue
        if seq and want_ins and s != seq[:n]: continue
        count += 1
    return count


def attempt_auto_short_read_validation(outdir: Path, results: List[Dict[str,Any]], panel: pd.DataFrame,
                                       target_species: Sequence[str], cache_root: Path,
                                       datasets_exe: Optional[str], *, max_runs: int = 1,
                                       max_spots: int = 5_000_000, enabled: bool = False) -> pd.DataFrame:
    """Bounded raw-read validation for unresolved single-indel conflicts.

    This path is intentionally opt-in because even bounded WGS retrieval can be expensive.  It
    samples public Illumina WGS reads with fastq-dump, maps them to a 3-kb local assembly window,
    and tests the exact indel in samtools mpileup.  Confirmed reads validate the genomic allele;
    strong reference-only pileup installs a causal veto. Other event types stay in the exported
    verification bundle for manual/transcript follow-up.
    """
    vdir=outdir/"short_read_verification"/"auto_validation"; vdir.mkdir(parents=True,exist_ok=True)
    if not enabled:
        pd.DataFrame([{"status":"SKIPPED","schema":READ_VALIDATION_SCHEMA_VERSION}]).to_csv(vdir/"status.tsv",sep="\t",index=False)
        return pd.DataFrame()
    fq=shutil.which("fastq-dump"); mm=shutil.which("minimap2"); sam=shutil.which("samtools")
    missing=[x for x,v in [("fastq-dump",fq),("minimap2",mm),("samtools",sam)] if not v]
    if missing:
        pd.DataFrame([{"status":"TOOLS_UNAVAILABLE","missing_tools":";".join(missing),"schema":READ_VALIDATION_SCHEMA_VERSION}]).to_csv(vdir/"status.tsv",sep="\t",index=False)
        return pd.DataFrame()
    pmap={str(x.get("Assembly Accession","")):x for x in panel.to_dict(orient="records")}
    rmap={str(r.get("species_key","")):r for r in results if r.get("status")=="ok"}
    rows=[]; scratch=Path(cache_root)/"scratch"/"read_validation"; scratch.mkdir(parents=True,exist_ok=True)
    for sp in sorted(set(map(str,target_species))):
        r=rmap.get(sp)
        if not r: continue
        acc=str(r.get("assembly_accession","")); loc=r.get("locus",{}) or {}; contig=str(loc.get("contig",""))
        candidates=[e for e in (r.get("events",[]) or []) if truthy(e.get("gene_disrupting")) and _event_evidence_rank(e.get("event_evidence_level"))>=3 and ("insertion" in str(e.get("event_type","")) or "deletion" in str(e.get("event_type","")))]
        if not candidates or not contig or acc not in pmap: continue
        genome=Path(str(r.get("genome_fasta","") or "")); temporary=False
        if not genome.exists():
            try:
                gz=ensure_shared_compressed_genome(pmap[acc],Path(cache_root),str(datasets_exe or "datasets")); genome=materialize_genome(gz,scratch,acc); temporary=True
            except Exception as exc:
                rows.append({"species_key":sp,"status":"GENOME_UNAVAILABLE","reason":str(exc),"schema":READ_VALIDATION_SCHEMA_VERSION}); continue
        idx=None
        try:
            idx=SeqIO.index(str(genome),"fasta")
            runs=discover_short_read_runs(sp,max_runs=max_runs)
            for e in candidates:
                pos=_as_int(e.get("genomic_start") or e.get("subject_start") or e.get("interval_start"))
                if not pos: continue
                et=str(e.get("event_type","")); ln=max(1,_as_int(e.get("length"),1) or 1); seq=str(e.get("sequence","") or "")
                ws=max(1,pos-1500); we=pos+1500; local=get_seq(idx,contig,ws,we,"+")
                if not local: continue
                local_pos=pos-ws+1
                eid=md5_text(f"{sp}|{et}|{pos}|{ln}")[:12]
                ed=vdir/safe_name(sp)/eid; ed.mkdir(parents=True,exist_ok=True); fa=ed/"locus.fa"; fa.write_text(f">locus\n{local}\n")
                validated=False; refuted=False
                for runrec in runs:
                    run=str(runrec.get("sra_run","")); rd=ed/run; rd.mkdir(parents=True,exist_ok=True)
                    cp=subprocess.run([fq,"--split-files","-X",str(max(1,int(max_spots))),"-O",str(rd),run],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,check=False)
                    r1=rd/f"{run}_1.fastq"; r2=rd/f"{run}_2.fastq"; single=rd/f"{run}.fastq"
                    reads=[str(x) for x in (r1,r2) if x.exists()]
                    if not reads and single.exists(): reads=[str(single)]
                    if cp.returncode!=0 or not reads:
                        rows.append({"species_key":sp,"event_type":et,"genomic_position":pos,"sra_run":run,"status":"FASTQ_DUMP_FAILED","reason":(cp.stderr or "")[-500:],"schema":READ_VALIDATION_SCHEMA_VERSION}); shutil.rmtree(rd,ignore_errors=True); continue
                    bam=rd/"local.bam"
                    p1=subprocess.Popen([mm,"-a","-x","sr",str(fa),*reads],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
                    p2=subprocess.run([sam,"sort","-o",str(bam),"-"],stdin=p1.stdout,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,check=False)
                    if p1.stdout: p1.stdout.close()
                    p1.wait()
                    if p2.returncode!=0:
                        rows.append({"species_key":sp,"event_type":et,"genomic_position":pos,"sra_run":run,"status":"MAPPING_FAILED","reason":(p2.stderr or "")[-500:],"schema":READ_VALIDATION_SCHEMA_VERSION}); shutil.rmtree(rd,ignore_errors=True); continue
                    subprocess.run([sam,"index",str(bam)],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=False)
                    mp=subprocess.run([sam,"mpileup","-f",str(fa),"-r",f"locus:{local_pos}-{local_pos}",str(bam)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,check=False)
                    line=(mp.stdout or "").strip().splitlines()
                    depth=0; alt=0
                    if line:
                        fs=line[0].split("\t")
                        if len(fs)>=5:
                            depth=_as_int(fs[3],0) or 0; alt=_mpileup_indel_support(fs[4],et,ln,seq)
                    af=alt/max(1,depth)
                    status="INCONCLUSIVE"
                    if depth>=8 and af>=0.80: status="ALT_CONFIRMED"; validated=True
                    elif depth>=8 and af<=0.10: status="REFERENCE_SUPPORTED"; refuted=True
                    rows.append({"species_key":sp,"assembly_accession":acc,"event_type":et,"genomic_position":pos,"event_length":ln,"sra_run":run,"depth":depth,"alt_support_count":alt,"alt_fraction":af,"status":status,"schema":READ_VALIDATION_SCHEMA_VERSION})
                    shutil.rmtree(rd,ignore_errors=True)
                    if validated or refuted: break
                if validated:
                    e["raw_read_validated"]=True; e["raw_read_loss_veto"]=False; e["raw_read_validation_schema"]=READ_VALIDATION_SCHEMA_VERSION
                    _append_reason_once(e,"event_adjudication_reason","independent raw WGS reads support the assembly disruption allele")
                elif refuted:
                    e["raw_read_refuted"]=True; e["raw_read_loss_veto"]=True; e["loss_support_event"]=False; e["raw_read_validation_schema"]=READ_VALIDATION_SCHEMA_VERSION
                    _append_reason_once(e,"event_adjudication_reason","raw WGS pileup supports the reference allele and vetoes this assembly-only disruption as causal loss evidence")
        finally:
            if idx is not None: idx.close()
            if temporary: genome.unlink(missing_ok=True)
    df=pd.DataFrame(rows); df.to_csv(vdir/"read_validation.tsv",sep="\t",index=False)
    pd.DataFrame([{"status":"COMPLETED","tested_species":len(set(df.species_key)) if not df.empty and "species_key" in df.columns else 0,"schema":READ_VALIDATION_SCHEMA_VERSION}]).to_csv(vdir/"status.tsv",sep="\t",index=False)
    return df


def write_short_read_verification_bundle(outdir: Path, ref_cds: str, results: List[Dict[str, Any]],
                                         panel: pd.DataFrame, stem_shared_df: pd.DataFrame,
                                         discover_sra: bool = True) -> Path:
    vdir = outdir / "short_read_verification"
    qdir = vdir / "event_queries"
    qdir.mkdir(parents=True, exist_ok=True)
    result_by_sp = {str(r.get("species_key")): r for r in results if r.get("status") == "ok"}
    stem_keys = set(stem_shared_df.event_key.astype(str)) if not stem_shared_df.empty and "event_key" in stem_shared_df.columns else set()
    tier_map = dict(zip(panel["Species Key"].astype(str), panel.get("Panel Analysis Tier", pd.Series("PRIMARY", index=panel.index)).astype(str)))
    qc_map = dict(zip(panel["Species Key"].astype(str), panel.get("Panel QC Tier", pd.Series("", index=panel.index)).astype(str)))
    slot_map = dict(zip(panel["Species Key"].astype(str), panel.get("Panel Slot", pd.Series("", index=panel.index)).astype(str)))
    manifest_rows = []
    for sp, r in result_by_sp.items():
        for i, e in enumerate(r.get("events", []), 1):
            if not e.get("gene_disrupting") or e.get("confidence") not in {"HIGH", "MEDIUM"}:
                continue
            if str(e.get("event_type", "")) == "frameshift_induced_stop":
                # Derived consequence; verify the causal upstream frameshift instead.
                continue
            eid = "EV_" + md5_text("|".join([sp, str(e.get("event_type")), str(e.get("exon_index")), str(e.get("cds_pos")), str(e.get("length", ""))]))[:14]
            refq, tarq = _event_query_sequences(e, ref_cds, r.get("target_cds_reference_projection", ""))
            qfile = qdir / f"{eid}.fa"
            with open(qfile, "w") as f:
                if refq:
                    f.write(f">{eid}|REFERENCE|{safe_name(sp)}|{e.get('event_type','')}\n{refq}\n")
                if tarq and set(tarq) <= DNA_N and tarq.count("N") / max(1, len(tarq)) <= 0.20:
                    f.write(f">{eid}|ASSEMBLY_ALLELE|{safe_name(sp)}|{e.get('event_type','')}\n{tarq}\n")
            if qfile.stat().st_size == 0:
                qfile.unlink(missing_ok=True)
            try:
                ekey = event_signature(pd.Series(e))
            except Exception:
                ekey = ""
            manifest_rows.append({
                "event_id": eid, "event_key": ekey, "species_key": sp, "assembly_accession": r.get("assembly_accession"),
                "panel_analysis_tier": tier_map.get(sp, ""), "panel_qc_tier": qc_map.get(sp, ""),
                "panel_slot": slot_map.get(sp, ""),
                "contig": (r.get("locus", {}) or {}).get("contig", ""),
                "strand": (r.get("locus", {}) or {}).get("strand", ""),
                "locus_start": (r.get("locus", {}) or {}).get("start"),
                "locus_end": (r.get("locus", {}) or {}).get("end"),
                "event_type": e.get("event_type"), "confidence": e.get("confidence"),
                "exon_index": e.get("exon_index"), "cds_pos": e.get("cds_pos"),
                "length": e.get("length"), "gene_disrupting": e.get("gene_disrupting"),
                "is_shared_cetacean_stem_event": bool(ekey in stem_keys),
                "gene_level_loss_veto": truthy(e.get("gene_level_loss_veto", False)),
                "compensating_indel_cluster": truthy(e.get("compensating_indel_cluster", False)),
                "compensating_indel_cluster_id": e.get("compensating_indel_cluster_id", ""),
                "outgroup_single_replicated_lesion_conflict": truthy(r.get("gene_level_outgroup_single_lesion_conflict", False)) and str(e.get("event_evidence_level", "")) == "E4_REPLICATED",
                "verification_priority": (
                    "CRITICAL_RESOLVE_GENOMIC_ANNOTATION_CONFLICT" if truthy(r.get("gene_level_outgroup_single_lesion_conflict", False)) and str(e.get("event_evidence_level", "")) == "E4_REPLICATED" else
                    "LOW_COMPENSATED_OR_ALIGNMENT_CLUSTER" if truthy(e.get("gene_level_loss_veto", False)) else
                    "HIGH_ACTIVE_LOSS_SUPPORT" if truthy(e.get("loss_support_event", False)) else
                    "CANDIDATE"
                ),
                "genomic_start": e.get("genomic_start") or e.get("subject_start") or e.get("interval_start"),
                "genomic_end": e.get("genomic_end") or e.get("subject_end") or e.get("interval_end"),
                "query_fasta": str(qfile.relative_to(vdir)) if qfile.exists() else "",
                "verification_note": (
                    "Splice-site query is an assembly-derived genomic context containing the noncanonical motif; require independent read support for that motif."
                    if str(e.get("event_type", "")).startswith("potential_splice_") else
                    "Reference-exon query tests whether independent reads retain sequence across a putative exon deletion; interpret absence only relative to local/control depth."
                    if str(e.get("event_type", "")) == "probable_exon_deletion" else
                    "Compare intact and disrupted allele-query support in independent WGS reads; inspect read-level alignments and local depth around the variant."
                ),
            })
    mf = pd.DataFrame(manifest_rows)
    # Exact shared mutation keys are flagged when the phylogenetic layer maps them to the cetacean stem.
    mf.to_csv(vdir / "event_manifest.tsv", sep="\t", index=False)

    run_rows = []
    if discover_sra:
        disrupted_species = sorted(set(mf.species_key.astype(str))) if not mf.empty else []
        for sp in disrupted_species:
            run_rows.extend(discover_short_read_runs(sp, max_runs=3))
    runs = pd.DataFrame(run_rows)
    runs.to_csv(vdir / "short_read_runs.tsv", sep="\t", index=False)

    remote = vdir / "verify_remote_sra.sh"
    remote.write_text(r"""#!/usr/bin/env bash
set -euo pipefail
# Requires NCBI BLAST+ with blastn_vdb support (BLAST+ 2.13 or newer recommended).
# Usage: bash verify_remote_sra.sh [threads]
THREADS="${1:-4}"
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$HERE/remote_sra_hits"
mkdir -p "$OUT"
command -v blastn_vdb >/dev/null || { echo "blastn_vdb not found in PATH" >&2; exit 2; }
python3 - "$HERE" "$OUT" <<'PY2'
import csv, pathlib, subprocess, sys
here=pathlib.Path(sys.argv[1]); out=pathlib.Path(sys.argv[2])
runs={}
rp=here/'short_read_runs.tsv'
if rp.exists():
    with rp.open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            runs.setdefault(r['species_key'], []).append(r['sra_run'])
with (here/'event_manifest.tsv').open() as f:
    for e in csv.DictReader(f, delimiter='\t'):
        if not e.get('query_fasta'):
            continue
        q=here/e['query_fasta']; sp=e['species_key']; eid=e['event_id']
        for run in runs.get(sp, []):
            op=out/f'{eid}.{run}.blast.tsv'
            cmd=['blastn_vdb','-db',run,'-query',str(q),'-task','blastn-short','-dust','no',
                 '-evalue','1e-5','-outfmt','6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore','-out',str(op)]
            print('RUN', ' '.join(cmd), flush=True)
            subprocess.run(cmd, check=False)
PY2
""")
    remote.chmod(0o755)

    local = vdir / "verify_local_reads.sh"
    local.write_text(r"""#!/usr/bin/env bash
set -euo pipefail
# Fallback for a selected SRR. Downloads only the requested run.
# Usage: bash verify_local_reads.sh SRR123456 event_queries/EV_x.fa
RUN="${1:?SRR run required}"
QUERY="${2:?event query FASTA required}"
THREADS="${THREADS:-8}"
command -v prefetch >/dev/null || { echo "prefetch not found" >&2; exit 2; }
command -v fasterq-dump >/dev/null || { echo "fasterq-dump not found" >&2; exit 2; }
command -v makeblastdb >/dev/null || { echo "makeblastdb not found" >&2; exit 2; }
command -v blastn >/dev/null || { echo "blastn not found" >&2; exit 2; }
prefetch "$RUN"
mkdir -p "reads_$RUN"
fasterq-dump --split-files --threads "$THREADS" -O "reads_$RUN" "$RUN"
cat "reads_$RUN/${RUN}_1.fastq" "reads_$RUN/${RUN}_2.fastq" | awk 'NR%4==1{gsub(/^@/,">");print} NR%4==2{print}' > "reads_$RUN/${RUN}.fa"
makeblastdb -dbtype nucl -in "reads_$RUN/${RUN}.fa" >/dev/null
blastn -task blastn-short -dust no -query "$QUERY" -db "reads_$RUN/${RUN}.fa" -outfmt 6 > "reads_$RUN/query_hits.tsv"
echo "Hits: reads_$RUN/query_hits.tsv"
""")
    local.chmod(0o755)
    (vdir / "README.txt").write_text(
        "Short-read verification bundle\n\n"
        "event_manifest.tsv lists every medium/high-confidence gene-disrupting assembly event.\n"
        "event_queries/*.fa contains the reference and reconstructed assembly allele around the event when coding coordinates are available.\n"
        "short_read_runs.tsv contains up to three public Illumina WGS SRA runs per affected species when discoverable.\n"
        "verify_remote_sra.sh queries SRA runs with blastn_vdb from modern NCBI BLAST+ and therefore avoids downloading whole read sets when remote VDB access is available.\n"
        "verify_local_reads.sh is a slower fallback for an explicitly chosen SRR.\n\n"
        "Verification criterion: the independent reads should support the disrupted allele at adequate depth and should not exclusively support the intact reference allele. Review repetitive/low-complexity loci manually.\n"
        "v3.15 verification_priority=CRITICAL_RESOLVE_GENOMIC_ANNOTATION_CONFLICT marks single replicated terrestrial/hippo lesions that are intentionally kept as CONFLICT until read/transcript evidence resolves them.\n"
        "Events in short compensating-indel clusters remain in the manifest for audit but are LOW_COMPENSATED_OR_ALIGNMENT_CLUSTER because they do not create a persistent frameshift.\n"
    )
    return vdir


def write_timing_html(outdir: Path, gene: str, stem_info: Dict[str, Any],
                      stem_events: pd.DataFrame, paml_df: pd.DataFrame, timing_df: pd.DataFrame,
                      validation_states: Optional[pd.DataFrame] = None,
                      validation_event_support: Optional[pd.DataFrame] = None,
                      validation_summary: Optional[pd.DataFrame] = None) -> Path:
    p = outdir / "gene_loss_timing_report.html"
    def dfhtml(df):
        if df is None or df.empty:
            return "<p>No rows.</p>"
        return df.to_html(index=False, escape=True, border=0)
    valid = timing_df[timing_df.valid_within_phylogenetic_bracket == True] if not timing_df.empty and "valid_within_phylogenetic_bracket" in timing_df.columns else pd.DataFrame()
    if len(valid):
        interval = f"{valid.estimated_loss_age_ma.min():.2f} to {valid.estimated_loss_age_ma.max():.2f} Ma; median {valid.estimated_loss_age_ma.median():.2f} Ma"
    else:
        interval = "not estimable"
    body = f"""<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(gene)} cetacean loss timing</title>
    <style>body{{font-family:system-ui,Arial;max-width:1200px;margin:2rem auto;padding:0 1rem;line-height:1.45}}table{{border-collapse:collapse;width:100%;font-size:13px}}th,td{{border:1px solid #ddd;padding:5px;vertical-align:top}}th{{background:#f4f4f4}}code{{background:#f4f4f4;padding:2px 4px}}</style></head><body>
    <h1>{html.escape(gene)}: cetacean gene-loss chronology</h1>
    <p><b>Inference policy:</b> PRIMARY genomes determine the formal stem-loss call, PAML branch estimates and Meredith timing. VALIDATION genomes are reported separately and cannot create or move the formal loss event.</p>
    <h2>PRIMARY stem-lineage decision</h2><pre>{html.escape(json.dumps(stem_info, indent=2, default=str))}</pre>
    <p><b>Phylogenetic bracket:</b> Whippomorpha 53.92 Ma to crown Cetacea 36.72 Ma.</p>
    <p><b>Meredith-model range:</b> {html.escape(interval)}</p>
    <h2>PRIMARY shared mutations mapped to the cetacean stem</h2>{dfhtml(stem_events)}
    <h2>VALIDATION gene-state summary</h2>{dfhtml(validation_summary)}
    <h2>VALIDATION species gene states</h2>{dfhtml(validation_states)}
    <h2>VALIDATION support for exact PRIMARY stem events</h2>{dfhtml(validation_event_support)}
    <h2>PAML branch-category omega estimates (PRIMARY genomes only)</h2>{dfhtml(paml_df)}
    <h2>Meredith et al. timing calculations</h2>{dfhtml(timing_df)}
    <h2>Interpretation</h2><p>The topology-based bracket and molecular estimate are reported separately. Fragmented validation assemblies can strengthen or challenge lesion-level evidence, but are excluded from omega estimation to prevent assembly fragmentation and missing-data burden from biasing the molecular date.</p>
    </body></html>"""
    p.write_text(body, encoding="utf-8")
    return p


def cetacean_parse_args(argv: Optional[Sequence[str]] = None):
    p = argparse.ArgumentParser(
        prog="cetacean_gene_loss_pipeline_v3.20.0.py",
        description="Infer cetacean gene-loss origins with conservative structural evidence, gene-family-aware orthology scoring, multi-reference integration, CESAR2 exon sanity checks, deep synteny, reason-specific unresolved-state rescue, TOGA-style reading-frame scoring, and one integrated HTML report."
    )
    p.add_argument("gene", help="Protein-coding gene symbol. This is the only required argument.")
    p.add_argument("--out-root", type=Path, default=Path("cetacean_gene_loss_results"),
                   help="Parent output directory; each gene gets its own subdirectory")
    p.add_argument("--cache-root", type=Path, default=Path(os.environ.get("CETACEAN_GENELOSS_CACHE", Path.home()/".cache"/"cetacean_gene_loss")),
                   help="Persistent shared cache for the frozen panel and compressed genomes")
    p.add_argument("--refresh-panel", action="store_true", help="Re-evaluate current NCBI assemblies and freeze a new panel manifest")
    p.add_argument("--panel-only", action="store_true",
                   help="Discover/QC/freeze the species panel, write its manifest, and exit before downloading genomes")
    p.add_argument("--resume", action=argparse.BooleanOptionalAction, default=True)
    p.add_argument("--skip-sra-discovery", action="store_true", help="Create verification queries/scripts without querying SRA metadata")
    p.add_argument("--auto-read-validation", action=argparse.BooleanOptionalAction, default=True,
                   help="Automatically attempt bounded raw-read validation for unresolved single-lesion conflicts when fastq-dump, minimap2 and samtools are installed (use --no-auto-read-validation to disable)")
    p.add_argument("--auto-read-max-runs", type=int, default=1,
                   help="Maximum SRA runs per unresolved species for automatic read validation")
    p.add_argument("--auto-read-max-spots", type=int, default=500000,
                   help="Maximum spot ID passed to fastq-dump for each bounded validation run (default: 500k)")
    p.add_argument("--skip-validation-genomes", action="store_true",
                   help="Do not download/analyze validation-only genomes (saves disk/time; PRIMARY estimates are unchanged)")
    p.add_argument("--whippomorpha-age-ma", type=float, default=DEFAULT_WHIPPOMORPHA_AGE_MA)
    p.add_argument("--cetacea-age-ma", type=float, default=DEFAULT_CETACEA_AGE_MA)
    p.add_argument("--blast-threads", type=int, default=4)
    p.add_argument("--repeat-threads", type=int, default=2)
    p.add_argument("--min-free-space-gb", type=float, default=8.0)
    p.add_argument("--log-level", choices=["DEBUG","INFO","WARNING","ERROR"], default="INFO")
    p.add_argument("--no-repeatmasker", action="store_true")
    p.add_argument("--report-only", action="store_true", help="Rebuild timing/report layers from completed per-assembly analyses")
    p.add_argument("--skip-annotation-audit", action="store_true",
                   help="Skip NCBI species-level transcript/CDS annotation cross-checks (not recommended for final calls)")
    p.add_argument("--force-annotation-audit", action="store_true",
                   help="Refresh cached species annotation audits for this gene")
    p.add_argument("--skip-gff-exception-audit", action="store_true",
                   help="Skip assembly-specific NCBI GFF3 exception/transl_except audit (not recommended for final calls)")
    p.add_argument("--skip-hyphy-relax", action="store_true",
                   help="Skip HyPhy RELAX tests even when a HyPhy executable is available")
    p.add_argument("--relax-alpha", type=float, default=0.05,
                   help="FDR threshold for per-lineage HyPhy RELAX support (default: 0.05)")
    p.add_argument("--relax-max-n-fraction", type=float, default=0.25,
                   help="Maximum masked codon fraction allowed for a RELAX-tested lineage (default: 0.25)")
    p.add_argument("--relax-min-reference-species", type=int, default=2,
                   help="Minimum intact PRIMARY species required as the RELAX reference set (default: 2)")
    p.add_argument("--relax-min-usable-codons", type=int, default=150,
                   help="Minimum usable MACSE-aligned codons required for a RELAX-tested lineage (default: 150)")
    p.add_argument("--skip-macse", action="store_true",
                   help="Skip the MACSE selection-alignment and TOGA-inspired gene-integrity layer")
    p.add_argument("--macse-exe", default="",
                   help="Optional MACSE executable or jar path; by default search PATH for macse/macse2")
    p.add_argument("--macse-min-column-coverage", type=float, default=0.50,
                   help="Minimum fraction of taxa with an informative codon for a MACSE column to enter RELAX")
    p.add_argument("--macse-max-refine-iter", type=int, default=3,
                   help="MACSE alignSequences refinement iterations; 3 is a practical gene-scale default")
    p.add_argument("--allow-projection-relax-fallback", action="store_true",
                   help="If MACSE is unavailable/fails, allow RELAX to fall back to the older reference-projection alignment (not recommended)")
    p.add_argument("--skip-cesar2", action="store_true",
                   help="Skip optional CESAR2 gene/exon-aware realignment even when a CESAR2 binary is available")
    p.add_argument("--cesar2-exe", default="",
                   help="Optional CESAR2 executable path; by default search PATH for cesar")
    p.add_argument("--cesar2-query-flank", type=int, default=120,
                   help="Genomic nt added around each recovered coding exon for CESAR2 exon realignment")
    p.add_argument("--cesar2-gene-flank", type=int, default=5000,
                   help="Genomic nt added around the selected locus for the CESAR2 whole-gene audit")
    p.add_argument("--skip-multiref-projection", action="store_true",
                   help="Skip v3.19 independent multi-reference exon projection/integration")
    p.add_argument("--multiref-projection-count", type=int, default=5,
                   help="Maximum independently QC-passed reference transcript models projected into each target genome (default: 5)")
    p.add_argument("--multiref-min-informative", type=int, default=3,
                   help="Minimum same-locus informative reference projections required for a multi-reference consensus call")
    p.add_argument("--multiref-consensus-fraction", type=float, default=0.67,
                   help="Fraction of informative reference projections that must agree on intact/disrupted state")
    p.add_argument("--skip-spliceai", action="store_true",
                   help="Skip optional SpliceAI custom-sequence splice-site rescue")
    p.add_argument("--spliceai-context-flank", type=int, default=5000,
                   help="Genomic bases on each side of a candidate splice site supplied as real sequence context to SpliceAI")
    p.add_argument("--spliceai-rescue-threshold", type=float, default=0.50,
                   help="SpliceAI donor/acceptor probability threshold for expected-site or nearby cryptic-site rescue")
    p.add_argument("--spliceai-nearby-window", type=int, default=50,
                   help="Bases around the expected splice junction searched for a high-confidence nearby alternative splice site")
    p.add_argument("--skip-isoform-aware", action="store_true",
                   help="Skip v3.19 all-annotated-isoform gene-level classification")
    p.add_argument("--skip-copy-audit", action="store_true",
                   help="Skip v3.19 paralog/copy/processed-pseudogene audit of competing miniprot loci")
    p.add_argument("--processed-copy-max-span-ratio", type=float, default=2.0,
                   help="Maximum alternative-locus genomic-span/CDS-length ratio used as one processed-pseudogene-like criterion")
    p.add_argument("--skip-gene-family-orthology", action="store_true",
                   help="Skip v3.20 local gene-family/copy-tree orthology audit")
    p.add_argument("--gene-family-min-identity", type=float, default=0.60,
                   help="Minimum median protein identity to independent ortholog anchors for selected-copy family support")
    p.add_argument("--gene-family-conflict-margin", type=float, default=0.05,
                   help="Alternative-copy identity advantage over the selected locus that triggers a gene-family conflict")
    p.add_argument("--family-orthology-flank", type=int, default=1000000,
                   help="Local annotated gene-family window around the selected locus used to assign paralog identity")
    p.add_argument("--orthology-rescue-threshold", type=float, default=0.72,
                   help="Minimum integrated orthology evidence score allowed to rescue a weak annotation/de-novo locus disagreement")
    p.add_argument("--skip-wide-synteny", action="store_true",
                   help="Skip v3.17 wide-locus GFF3 neighborhood/synteny validation")
    p.add_argument("--wide-synteny-flank", type=int, default=1000000,
                   help="Genomic window on each side of the selected locus used for neighboring-gene synteny (v3.20 default: 1 Mb)")
    p.add_argument("--wide-synteny-neighbors", type=int, default=5,
                   help="Number of neighboring annotated genes retained on each side of the focal locus (v3.20 default: 5)")
    p.add_argument("--toga-central-fraction", type=float, default=0.80,
                   help="Central fraction of CDS used for TOGA-style inactivating-mutation classification (default: 0.80)")
    p.add_argument("--toga-lost-max-intact-frame", type=float, default=0.60,
                   help="Maximum estimated intact-reading-frame fraction compatible with a direct TOGA-style LOST call")
    p.add_argument("--toga-sense-lost-threshold", type=float, default=0.35,
                   help="Sense-codon fraction below which extensive frame-preserving deletion can support LOST")
    p.add_argument("--toga-sense-ul-threshold", type=float, default=0.50,
                   help="Sense-codon fraction below which extensive frame-preserving deletion supports UNCERTAIN_LOSS")
    p.add_argument("--skip-miniprot", action="store_true",
                   help="Skip v3.9 miniprot protein-to-genome locus/event validation")
    p.add_argument("--miniprot-exe", default="",
                   help="Optional miniprot executable path; by default search PATH")
    p.add_argument("--miniprot-threads", type=int, default=2,
                   help="Threads for per-species miniprot candidate-locus validation")
    p.add_argument("--miniprot-locus-flank", type=int, default=100000,
                   help="Genomic flank around each BLAST locus candidate supplied to miniprot")
    p.add_argument("--miniprot-max-intron", type=int, default=500000,
                   help="Maximum intron size allowed in miniprot local gene models")
    p.add_argument("--event-local-flank", type=int, default=80,
                   help="Reference bases on each side used for independent local DNA realignment of candidate indels")
    p.add_argument("--event-local-min-identity", type=float, default=0.80,
                   help="Minimum identity for stable local DNA indel validation")
    p.add_argument("--event-terminal-fraction", type=float, default=0.10,
                   help="Fraction at each CDS end where a single lesion is down-weighted as terminal")
    p.add_argument("--skip-msa-event-refinement", action="store_true",
                   help="Skip the v3.12 multi-species ortholog MSA event-consensus layer")
    p.add_argument("--msa-min-intact-outgroups", type=int, default=3,
                   help="Minimum high-confidence intact terrestrial orthologs required for MSA event polarization (default: 3)")
    p.add_argument("--msa-min-multiref-agreement", type=float, default=0.75,
                   help="Fraction of informative intact-anchor comparisons that must recover the same target-relative indel for positive MSA corroboration (default: 0.75)")
    p.add_argument("--msa-min-flank-identity", type=float, default=0.80,
                   help="Minimum identity to the intact-outgroup consensus in flanks around an event (default: 0.80)")
    p.add_argument("--msa-min-clade-purity", type=float, default=0.67,
                   help="Minimum carrier purity inside the event MRCA for phylogenetic-coherence support (default: 0.67)")
    p.add_argument("--msa-event-window-nt", type=int, default=75,
                   help="Reference nucleotides on each side used for local multi-reference MSA event checks (default: 75)")
    p.add_argument("--skip-ancestral-locus-refinement", action="store_true",
                   help="Skip v3.17 multi-reference ancestral coding-locus reconstruction and event-window alignment QC")
    p.add_argument("--ancestral-min-anchor-bases", type=int, default=3,
                   help="Minimum intact reference orthologs required to call an ancestral alignment column")
    p.add_argument("--ancestral-min-consensus-fraction", type=float, default=0.67,
                   help="Minimum fraction of informative intact references agreeing on an ancestral alignment state")
    p.add_argument("--event-alignment-window-nt", type=int, default=90,
                   help="Reference nucleotides on each side shown/scored around every gene-disrupting event")
    p.add_argument("--event-alignment-min-flank-bases", type=int, default=25,
                   help="Minimum informative ancestral bases required independently on each event flank")
    p.add_argument("--event-alignment-high-identity", type=float, default=0.90,
                   help="Minimum target-vs-ancestral flank identity for HIGH event-window alignment quality")
    p.add_argument("--event-alignment-medium-identity", type=float, default=0.80,
                   help="Minimum target-vs-ancestral flank identity for MEDIUM event-window alignment quality")
    p.add_argument("--event-alignment-min-callable-fraction", type=float, default=0.75,
                   help="Minimum target callable fraction on each flank for MEDIUM event-window quality")
    p.add_argument("--skip-cross-species-reconciliation", action="store_true",
                   help="Skip v3.17 close-relative lesion + flanking-region reconciliation (not recommended for final calls)")
    p.add_argument("--cross-species-flank-window", type=int, default=60,
                   help="Reference-coordinate nt on each side used to compare homologous flanks between close relatives")
    p.add_argument("--cross-species-min-flank-identity", type=float, default=0.85,
                   help="Minimum left/right homologous flank identity for close-relative reconciliation")
    p.add_argument("--cross-species-min-flank-bases", type=int, default=20,
                   help="Minimum informative A/C/G/T flank bases required for a cross-species comparison")
    p.add_argument("--compensating-indel-max-span", type=int, default=15,
                   help="Maximum CDS distance (nt) for nearby frameshift candidates whose cumulative frame offset returns to 0 to be treated as a compensated/local-gap cluster for loss inference")
    p.add_argument("--joint-intact-min-locus-identity", type=float, default=0.85,
                   help="Minimum annotation-to-selected-locus identity for the joint intact rescue when all other positive evidence is pristine (default: 0.85)")
    p.add_argument("--integrated-loss-min-direct-tips", type=int, default=3,
                   help="Minimum hard LOST descendant tips required before an ancestral CETACEAN loss can propagate a final integrated LOST call (default: 3)")
    p.add_argument("--integrated-loss-min-child-lineages", type=int, default=2,
                   help="Minimum independent child lineages containing hard LOST descendants for robust inherited-loss propagation (default: 2)")
    p.add_argument("--keep-intermediate-html", action="store_true",
                   help="Retain audit/intermediate HTML files; by default only the integrated master HTML report is kept")
    p.add_argument("--alternate-assembly-validation", type=int, default=1,
                   help="For ambiguous species, test up to this many genuinely independent same-species assemblies for exact lesion replication; 0 disables")
    p.add_argument("--unknown-rescue-assemblies", type=int, default=2,
                   help="After integrated inference, if unresolved PRIMARY species remain, test up to this many additional genuinely independent same-species assemblies per unresolved species; 0 disables")
    p.add_argument("--unknown-rescue-trigger-states", default="UNKNOWN,CONFLICT",
                   help="Comma-separated final refined states that trigger the late extra-assembly rescue stage (default: UNKNOWN,CONFLICT)")
    return p.parse_args(argv)


def _analysis_namespace_for_cetacean(args, outdir: Path, refs: Dict[str, Any], blastn_exe: str,
                                     datasets_exe: str) -> Dict[str, Any]:
    # Defaults mirror the mature v2 CLI so the evidence engine behaves identically.
    return {
        "gene": args.gene, "taxon": "Cetacea", "outdir": str(outdir), "resume": bool(args.resume),
        "min_free_space_gb": args.min_free_space_gb, "datasets_exe": datasets_exe,
        "download_retries": 4, "download_backoff": 5.0, "no_ftp_fallback": False,
        "exons": str(refs["primary_exons"]), "blastn_exe": blastn_exe,
        "blast_threads": max(1, args.blast_threads), "force_blast": False,
        "max_locus_gap": 2_000_000, "rescue_trigger_exon_fraction": 0.40,
        "rescue_trigger_coverage": 0.45, "discovery_queries": str(refs["discovery_queries"]),
        "rescue_locus_flank": 500_000, "keep_locus_candidates": 5, "locus_flank": 20_000,
        "large_indel_threshold": 50, "exon_n_flank": 100, "keep_genomes": True,
        "miniprot_exe": getattr(args, "resolved_miniprot_exe", None),
        "miniprot_threads": max(1, int(getattr(args, "miniprot_threads", 2))),
        "miniprot_locus_flank": int(getattr(args, "miniprot_locus_flank", 100000)),
        "miniprot_max_intron": int(getattr(args, "miniprot_max_intron", 500000)),
        "event_local_flank": int(getattr(args, "event_local_flank", 80)),
        "event_local_min_identity": float(getattr(args, "event_local_min_identity", 0.80)),
        "event_terminal_fraction": float(getattr(args, "event_terminal_fraction", 0.10)),
    }


def write_cache_inventory(outdir: Path, panel: pd.DataFrame, cache_root: Path) -> Path:
    rows = []
    total = 0
    for _, r in panel.iterrows():
        acc = str(r.get("Assembly Accession", ""))
        gz = cache_root / "genomes" / safe_name(acc) / f"{safe_name(acc)}.genomic.fna.gz"
        size = gz.stat().st_size if gz.exists() else 0
        total += size
        rows.append({
            "assembly_accession": acc, "species_key": r.get("Species Key", ""),
            "panel_analysis_tier": r.get("Panel Analysis Tier", "PRIMARY"),
            "panel_qc_tier": r.get("Panel QC Tier", ""),
            "compressed_genome_path": str(gz), "compressed_bytes": size,
            "compressed_gib": size / (1024**3), "present": gz.exists(),
        })
    path = outdir / "inputs" / "shared_genome_cache_inventory.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    primary_total = sum(x["compressed_bytes"] for x in rows if x.get("panel_analysis_tier") == "PRIMARY")
    validation_total = sum(x["compressed_bytes"] for x in rows if x.get("panel_analysis_tier") == "VALIDATION")
    (outdir / "inputs" / "shared_genome_cache_summary.json").write_text(json.dumps({
        "panel_genomes": len(rows), "compressed_bytes": total,
        "compressed_gib": total / (1024**3),
        "primary_compressed_gib": primary_total / (1024**3),
        "validation_compressed_gib": validation_total / (1024**3),
        "policy": "compressed genomes are shared across genes; uncompressed scratch is deleted after each species"
    }, indent=2))
    return path


def _safe_read_tsv(path: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(path, sep="\t") if path.exists() else pd.DataFrame()
    except (pd.errors.EmptyDataError, UnicodeDecodeError):
        return pd.DataFrame()


# =============================================================================
# v3.2.0 enhanced phylogenetic event map, branch-specific PAML, Meredith timing,
# and detailed self-contained report.
# =============================================================================

V32_DATED_NODE_AGES_MA = {
    # Six-partition autocorrelated (AR) posterior mean ages from McGowen et al. 2020.
    # Tips are automatically assigned age 0 Ma.
    "Whippomorpha": 53.92,
    "Cetacea": 36.72,
    "Odontoceti": 34.13,
    "Mysticeti": 25.73,
    "Physeteroidea": 22.11,
    "Delphinoidea": 19.78,
    "Balaenopteroidea": 15.74,
    "Delphinidae": 12.72,
}

V32_DATED_NODE_SOURCE = (
    "McGowen MR et al. (2020), Systematic Biology 69:479-501, six-partition "
    "autocorrelated MCMCTree posterior mean ages."
)


def _v32_node_label(cl) -> str:
    if getattr(cl, "name", None):
        return str(cl.name)
    tips = [str(t.name) for t in cl.get_terminals()]
    if len(tips) == 1:
        return tips[0]
    return "MRCA[" + str(len(tips)) + "]: " + (tips[0] if tips else "?") + " .. " + (tips[-1] if tips else "?")


def _v32_fitch_details(tree, tip_states: Dict[str, Optional[int]]) -> Dict[str, Any]:
    """Fitch parsimony with deterministic ancestral assignments and branch transitions."""
    sets: Dict[int, set] = {}
    score = 0
    for cl in tree.find_clades(order="postorder"):
        if cl.is_terminal():
            st = tip_states.get(str(cl.name), None)
            sets[id(cl)] = {0, 1} if st is None else {int(st)}
        else:
            child_sets = [sets[id(c)] for c in cl.clades]
            inter = set.intersection(*child_sets) if child_sets else {0, 1}
            if inter:
                sets[id(cl)] = inter
            else:
                sets[id(cl)] = set.union(*child_sets)
                score += 1

    parents, depth = assign_parents(tree)
    assigned: Dict[int, int] = {id(tree.root): 0 if 0 in sets[id(tree.root)] else 1}
    transitions: List[Dict[str, Any]] = []
    for cl in tree.find_clades(order="preorder"):
        if cl is tree.root:
            continue
        par = parents[id(cl)]
        pst = assigned[id(par)]
        sset = sets[id(cl)]
        st = pst if pst in sset else (0 if 0 in sset else 1)
        assigned[id(cl)] = st
        if st != pst:
            transitions.append({
                "transition": "LOSS" if pst == 0 and st == 1 else "REVERSION",
                "parent_node": _v32_node_label(par),
                "child_node": _v32_node_label(cl),
                "parent_state": pst,
                "child_state": st,
                "depth": depth[id(cl)],
                "descendants": [str(t.name) for t in cl.get_terminals()],
                "n_descendants": len(cl.get_terminals()),
            })
    return {"score": score, "sets": sets, "assigned": assigned, "parents": parents, "depth": depth,
            "transitions": transitions}


def _v32_state_map(states_df: pd.DataFrame) -> Dict[str, Optional[int]]:
    out: Dict[str, Optional[int]] = {}
    if states_df is None or states_df.empty:
        return out
    for _, r in states_df.iterrows():
        st = str(r.get("gene_state", "UNKNOWN"))
        out[str(r.get("species_key", ""))] = 1 if st == "LOST" else 0 if st == "INTACT" else None
    return out


def _v32_age_for_node(label: str, *, is_terminal: bool = False, overrides: Optional[Dict[str, float]] = None) -> Optional[float]:
    if is_terminal:
        return 0.0
    ages = dict(V32_DATED_NODE_AGES_MA)
    if overrides:
        ages.update(overrides)
    v = ages.get(str(label))
    return float(v) if v is not None and math.isfinite(float(v)) else None


def _v32_load_age_overrides(outdir: Path) -> Dict[str, float]:
    """Optional user override table: inputs/node_ages.tsv with node,age_ma columns."""
    p = outdir / "inputs" / "node_ages.tsv"
    out: Dict[str, float] = {}
    if p.exists():
        try:
            d = pd.read_csv(p, sep="\t")
            for _, r in d.iterrows():
                node = str(r.get("node", r.get("Node", ""))).strip()
                age = _as_float(r.get("age_ma", r.get("Age Ma", float("nan"))))
                if node and math.isfinite(age) and age >= 0:
                    out[node] = age
        except Exception as e:
            logging.warning("Could not read optional node-age overrides %s: %s", p, e)
    return out



def _v34_transition_support(tr: Dict[str, Any], states_df: pd.DataFrame) -> Dict[str, Any]:
    """Decide whether a Fitch-assigned transition is sufficiently observed to report formally.

    UNKNOWN tips are {0,1} under Fitch and can otherwise be assigned to LOST simply to minimize
    changes. We therefore require substantial callable coverage of an internal descendant clade,
    near-unanimous callable support, and at least one intact callable species outside a LOSS clade.
    """
    desc=set(map(str,tr.get("descendants",[]) or []))
    d=states_df[states_df.species_key.astype(str).isin(desc)] if not states_df.empty else pd.DataFrame()
    outside=states_df[~states_df.species_key.astype(str).isin(desc)] if not states_df.empty else pd.DataFrame()
    total=len(d)
    callable_d=d[d.gene_state.isin(["LOST","INTACT"])] if not d.empty else pd.DataFrame()
    lost=int((callable_d.gene_state=="LOST").sum()) if not callable_d.empty else 0
    intact=int((callable_d.gene_state=="INTACT").sum()) if not callable_d.empty else 0
    unknown=int((d.gene_state=="UNKNOWN").sum()) if not d.empty else 0
    callable_fraction=(len(callable_d)/total) if total else 0.0
    lost_fraction=(lost/len(callable_d)) if len(callable_d) else 0.0
    intact_fraction=(intact/len(callable_d)) if len(callable_d) else 0.0
    outside_intact=int((outside.gene_state=="INTACT").sum()) if not outside.empty else 0
    terminal=(total==1)
    if tr.get("transition")=="LOSS":
        supported = bool(
            (terminal and lost==1) or
            (not terminal and total>=2 and callable_fraction>=0.70 and lost>=2 and lost_fraction>=0.85 and intact==0 and outside_intact>=1)
        )
        reason=(
            "supported terminal loss" if supported and terminal else
            "supported internal loss: >=70% descendants callable, >=85% callable LOST, no callable intact descendants, intact external anchor" if supported else
            f"ambiguous Fitch loss: callable={len(callable_d)}/{total}, lost={lost}, intact={intact}, unknown={unknown}, outside_intact={outside_intact}"
        )
    else:
        supported = bool(
            (terminal and intact==1) or
            (not terminal and total>=2 and callable_fraction>=0.70 and intact>=2 and intact_fraction>=0.85 and lost==0)
        )
        reason=("supported reversion" if supported else f"ambiguous Fitch reversion: callable={len(callable_d)}/{total}, intact={intact}, lost={lost}, unknown={unknown}")
    return {
        "formal_transition_supported":supported,
        "transition_support_reason":reason,
        "descendant_callable_fraction":callable_fraction,
        "descendant_unknown_count":unknown,
        "outside_intact_anchor_count":outside_intact,
    }

def _v32_origin_table(states_df: pd.DataFrame, tree_path: Path, outdir: Optional[Path] = None) -> pd.DataFrame:
    if states_df is None or states_df.empty or not tree_path.exists():
        return pd.DataFrame()
    tree = Phylo.read(str(tree_path), "newick")
    fmap = _v32_fitch_details(tree, _v32_state_map(states_df))
    meta = states_df.set_index("species_key", drop=False).to_dict(orient="index")
    overrides = _v32_load_age_overrides(outdir) if outdir else {}
    clade_by_label = {_v32_node_label(c): c for c in tree.find_clades(order="preorder")}
    rows = []
    nloss = 0
    nrev = 0
    for tr in fmap["transitions"]:
        if tr["transition"] == "LOSS":
            nloss += 1
            tid = f"GL{nloss:03d}"
        else:
            nrev += 1
            tid = f"RV{nrev:03d}"
        desc = list(tr["descendants"])
        desc_meta = [meta[x] for x in desc if x in meta]
        roles = {str(x.get("panel_role", "")) for x in desc_meta}
        suborders = {str(x.get("panel_suborder", "")) for x in desc_meta if str(x.get("panel_suborder", ""))}
        callable_rows = [x for x in desc_meta if str(x.get("gene_state", "")) in {"LOST", "INTACT"}]
        lost_rows = [x for x in callable_rows if str(x.get("gene_state")) == "LOST"]
        intact_rows = [x for x in callable_rows if str(x.get("gene_state")) == "INTACT"]
        scope = "CETACEAN" if roles and roles <= {"cetacean"} else "OUTGROUP" if "cetacean" not in roles else "MIXED"
        child_cl = clade_by_label.get(tr["child_node"])
        parent_cl = clade_by_label.get(tr["parent_node"])
        older = _v32_age_for_node(tr["parent_node"], is_terminal=bool(parent_cl and parent_cl.is_terminal()), overrides=overrides)
        younger = _v32_age_for_node(tr["child_node"], is_terminal=bool(child_cl and child_cl.is_terminal()), overrides=overrides)
        duration = (older - younger) if older is not None and younger is not None else None
        if duration is not None and duration <= 0:
            duration = None
        rows.append({
            "transition_id": tid,
            "transition_type": tr["transition"],
            "scope": scope,
            "parent_node": tr["parent_node"],
            "child_node": tr["child_node"],
            "older_bound_ma": older,
            "younger_bound_ma": younger,
            "branch_duration_myr": duration,
            "absolute_bracket_available": bool(duration is not None),
            "descendant_species_count": len(desc),
            "callable_descendants": len(callable_rows),
            "lost_descendants": len(lost_rows),
            "intact_descendants": len(intact_rows),
            "lost_fraction_of_callable_descendants": (len(lost_rows) / len(callable_rows)) if callable_rows else float("nan"),
            **_v34_transition_support(tr, states_df),
            "suborders": ";".join(sorted(suborders)),
            "descendant_species": ";".join(desc),
            "chronology_interpretation": (
                f"Transition maps to the branch {tr['parent_node']} -> {tr['child_node']}; absolute branch bracket {older:.2f}-{younger:.2f} Ma."
                if duration is not None else
                f"Transition maps to {tr['parent_node']} -> {tr['child_node']}, but this simplified backbone lacks an absolute age for one or both nodes."
            ),
        })
    candidates_df = pd.DataFrame(rows)
    df = candidates_df[candidates_df.formal_transition_supported == True].copy() if not candidates_df.empty and "formal_transition_supported" in candidates_df else candidates_df
    if outdir is not None:
        tdir = outdir / "tables"; tdir.mkdir(parents=True, exist_ok=True)
        candidates_df.to_csv(tdir / "gene_loss_origin_candidates.tsv", sep="\t", index=False)
        df.to_csv(tdir / "gene_loss_origin_branches.tsv", sep="\t", index=False)
        # Only sufficiently observed transitions enter formal chronology/PAML. Ambiguous
        # minimum-change assignments remain auditable in gene_loss_origin_candidates.tsv.
        df.to_csv(tdir / "phylogenetic_gene_loss_timing.tsv", sep="\t", index=False)
        age_rows = [{"node": k, "age_ma": v, "source": V32_DATED_NODE_SOURCE} for k, v in sorted(V32_DATED_NODE_AGES_MA.items(), key=lambda x: -x[1])]
        if overrides:
            age_rows += [{"node": k, "age_ma": v, "source": "inputs/node_ages.tsv user override"} for k, v in overrides.items()]
        pd.DataFrame(age_rows).drop_duplicates("node", keep="last").to_csv(tdir / "dated_backbone_nodes.tsv", sep="\t", index=False)
    return df


def infer_cetacean_stem_gene_loss(states_df: pd.DataFrame, tree_path: Path) -> Dict[str, Any]:
    """v3.2: retain the stringent stem call, but report independent loss origins explicitly."""
    tree = Phylo.read(str(tree_path), "newick")
    fmap = _v32_fitch_details(tree, _v32_state_map(states_df))
    raw_losses = [x for x in fmap["transitions"] if x["transition"] == "LOSS"]
    raw_reversions = [x for x in fmap["transitions"] if x["transition"] == "REVERSION"]
    losses = [x for x in raw_losses if _v34_transition_support(x, states_df).get("formal_transition_supported")]
    reversions = [x for x in raw_reversions if _v34_transition_support(x, states_df).get("formal_transition_supported")]
    origins = [x["child_node"] for x in losses]
    mys = states_df[states_df.panel_suborder == "Mysticeti"]
    odo = states_df[states_df.panel_suborder == "Odontoceti"]
    land = states_df[states_df.panel_role.isin(["land", "hippo"])]
    hip = states_df[states_df.panel_role == "hippo"]
    cet_species = set(states_df[states_df.panel_role == "cetacean"].species_key.astype(str))
    cet_losses = [x for x in losses if set(x["descendants"]) and set(x["descendants"]) <= cet_species]
    metrics = {
        "mysticeti_lost": int((mys.gene_state == "LOST").sum()),
        "mysticeti_intact": int((mys.gene_state == "INTACT").sum()),
        "mysticeti_callable": int(mys.gene_state.isin(["LOST", "INTACT"]).sum()),
        "odontoceti_lost": int((odo.gene_state == "LOST").sum()),
        "odontoceti_intact": int((odo.gene_state == "INTACT").sum()),
        "odontoceti_callable": int(odo.gene_state.isin(["LOST", "INTACT"]).sum()),
        "land_intact": int((land.gene_state == "INTACT").sum()),
        "land_callable": int(land.gene_state.isin(["LOST", "INTACT"]).sum()),
        "hippo_intact": int((hip.gene_state == "INTACT").sum()),
        "hippo_callable": int(hip.gene_state.isin(["LOST", "INTACT"]).sum()),
        "parsimony_score": fmap["score"],
        "inferred_origins": " | ".join(origins),
        "inferred_reversions": " | ".join(x["child_node"] for x in reversions),
        "independent_loss_origin_count": len(losses),
        "ambiguous_parsimony_loss_assignment_count": len(raw_losses) - len(losses),
        "independent_cetacean_loss_origin_count": len(cet_losses),
        "independent_cetacean_loss_origins": " | ".join(x["child_node"] for x in cet_losses),
    }
    stem = (
        "Cetacea" in origins and
        metrics["mysticeti_lost"] >= 2 and metrics["odontoceti_lost"] >= 4 and
        metrics["land_intact"] >= 3 and
        (metrics["hippo_callable"] == 0 or metrics["hippo_intact"] >= 1) and
        not reversions
    )
    metrics["cetacean_stem_loss_supported"] = bool(stem)
    if stem:
        metrics["loss_scenario"] = "SINGLE_CETACEAN_STEM_LOSS"
        metrics["decision"] = "SUPPORTED: the minimum-change reconstruction places loss on the stem branch leading to crown Cetacea."
    elif cet_losses:
        metrics["loss_scenario"] = "MULTIPLE_OR_LATER_CETACEAN_LOSSES"
        metrics["decision"] = (
            "NO single cetacean-stem loss. The minimum-change reconstruction places independent/later cetacean loss origin(s) at: "
            + " | ".join(x["child_node"] for x in cet_losses)
        )
    else:
        metrics["loss_scenario"] = "NO_CONFIDENT_CETACEAN_LOSS"
        metrics["decision"] = "No confident cetacean loss origin is reconstructed from the callable PRIMARY species."
    return metrics


def summarize_validation_gene_states(validation_states: pd.DataFrame) -> pd.DataFrame:
    """v3.2: descriptive validation summary without assuming a single cetacean-stem loss."""
    if validation_states is None or validation_states.empty:
        return pd.DataFrame([{
            "validation_species": 0, "validation_cetaceans_lost": 0, "validation_cetaceans_intact": 0,
            "validation_cetaceans_unknown": 0, "validation_outgroups_intact": 0, "validation_outgroups_lost": 0,
            "interpretation": "No validation-only genomes were selected/analyzed.",
        }])
    cet = validation_states[validation_states.panel_role == "cetacean"]
    out = validation_states[validation_states.panel_role.isin(["land", "hippo"])]
    cl = int((cet.gene_state == "LOST").sum()); ci = int((cet.gene_state == "INTACT").sum()); cu = int((cet.gene_state == "UNKNOWN").sum())
    oi = int((out.gene_state == "INTACT").sum()); ol = int((out.gene_state == "LOST").sum())
    interpretation = (
        "Descriptive validation evidence only. An intact validation cetacean would challenge a proposed ancestral loss on a branch ancestral to that species, "
        "but does not contradict independent losses reconstructed in other cetacean clades. Exact lesion sharing is evaluated separately in the event matrix."
    )
    return pd.DataFrame([{
        "validation_species": len(validation_states), "validation_cetaceans_lost": cl, "validation_cetaceans_intact": ci,
        "validation_cetaceans_unknown": cu, "validation_outgroups_intact": oi, "validation_outgroups_lost": ol,
        "interpretation": interpretation,
    }])


def _v32_event_state_matrix(outdir: Path) -> Tuple[pd.DataFrame, pd.DataFrame, List[str]]:
    """Create stable event IDs plus PRESENT/ABSENT/UNKNOWN states across the evidence phylogeny."""
    tables = outdir / "tables"
    sev = _safe_read_tsv(tables / "species_events.tsv")
    sex = _safe_read_tsv(tables / "species_exon_summary.tsv")
    phy_primary = _safe_read_tsv(tables / "primary_phylogenetic_event_summary.tsv")
    phy_full = _safe_read_tsv(tables / "phylogenetic_event_summary.tsv")
    panel = _safe_read_tsv(outdir / "inputs" / "selected_species_panel.tsv")
    tree_path = outdir / "species_tree.newick"
    if sev.empty:
        empty = pd.DataFrame()
        empty.to_csv(tables / "event_catalog.tsv", sep="\t", index=False)
        empty.to_csv(tables / "event_sharing_matrix.tsv", sep="\t", index=False)
        return empty, empty, []
    if tree_path.exists():
        tree = Phylo.read(str(tree_path), "newick")
        species_order = [str(t.name) for t in tree.get_terminals()]
    else:
        species_order = sorted(set(sev.species_key.astype(str)))
    panel_meta = panel.set_index("Species Key", drop=False).to_dict(orient="index") if not panel.empty and "Species Key" in panel.columns else {}
    pmap = phy_primary.set_index("event_key").to_dict(orient="index") if not phy_primary.empty and "event_key" in phy_primary.columns else {}
    fmap = phy_full.set_index("event_key").to_dict(orient="index") if not phy_full.empty and "event_key" in phy_full.columns else {}

    def boolish(v) -> bool:
        return str(v).strip().lower() in {"true", "1", "yes"}

    keys = sorted(set(str(x) for x in sev.event_key.dropna().astype(str)))
    # Gene-disrupting events first, then coordinate/order for stable readable IDs.
    key_meta = []
    for key in keys:
        g = sev[sev.event_key.astype(str) == key]
        rep = g.iloc[0]
        key_meta.append((0 if boolish(rep.get("gene_disrupting", False)) else 1,
                         _as_int(rep.get("exon_index"), 9999) or 9999,
                         _as_int(rep.get("cds_pos"), 10**12) or 10**12,
                         str(rep.get("event_type", "")), key))
    key_meta.sort()
    event_id = {x[-1]: f"EVT{i:03d}" for i, x in enumerate(key_meta, 1)}
    catalog_rows = []
    matrix_rows = []
    long_rows = []
    for *_, key in key_meta:
        g = sev[sev.event_key.astype(str) == key]
        rep = g.iloc[0]
        present = set(g[g.species_event_confidence.astype(str).isin(["HIGH", "MEDIUM"])].species_key.astype(str))
        exi = _as_int(rep.get("exon_index"), None)
        states: Dict[str, str] = {sp: "UNKNOWN" for sp in species_order}
        for sp in present:
            if sp in states:
                states[sp] = "PRESENT"
        if exi is not None and not sex.empty and "exon_index" in sex.columns:
            sg = sex[pd.to_numeric(sex.exon_index, errors="coerce") == exi]
            for _, er in sg.iterrows():
                sp = str(er.get("species_key", ""))
                if sp not in states or sp in present:
                    continue
                mh = _as_int(er.get("medium_or_high_assemblies"), 0) or 0
                cov = _as_float(er.get("coverage_max"), 0.0)
                if mh >= 1 and cov >= 0.75:
                    states[sp] = "ABSENT"
        else:
            # For non-exon-specific events, only mark absence when the species-level gene state itself is callable.
            gs = _safe_read_tsv(tables / "species_gene_state.tsv")
            if not gs.empty:
                for _, rr in gs.iterrows():
                    sp = str(rr.get("species_key", ""))
                    if sp in states and sp not in present and str(rr.get("gene_state", "")) in {"INTACT", "LOST"}:
                        states[sp] = "ABSENT"
        pr = pmap.get(key, fmap.get(key, {}))
        eid = event_id[key]
        primary_present = [sp for sp in present if str(panel_meta.get(sp, {}).get("Panel Analysis Tier", "PRIMARY")) == "PRIMARY"]
        validation_present = [sp for sp in present if str(panel_meta.get(sp, {}).get("Panel Analysis Tier", "")) == "VALIDATION"]
        catalog_rows.append({
            "event_id": eid,
            "event_key": key,
            "event_type": rep.get("event_type", ""),
            "gene_disrupting": boolish(rep.get("gene_disrupting", False)),
            "exon": rep.get("exon", ""),
            "exon_index": rep.get("exon_index", ""),
            "exon_pos": rep.get("exon_pos", ""),
            "cds_pos": rep.get("cds_pos", ""),
            "reference_codon": rep.get("reference_codon", ""),
            "length": rep.get("length", ""),
            "motif": rep.get("motif", ""),
            "evidence_class": rep.get("evidence_class", ""),
            "validation_status": rep.get("validation_status", ""),
            "direct_local_validated": boolish(rep.get("direct_local_validated", False)),
            "direct_min_hsp_identity": rep.get("direct_min_hsp_identity", ""),
            "local_indel_validated": boolish(rep.get("local_indel_validated", False)),
            "local_left_flank_identity": rep.get("local_left_flank_identity", ""),
            "local_right_flank_identity": rep.get("local_right_flank_identity", ""),
            "local_observed_delta": rep.get("local_observed_delta", ""),
            "local_expected_delta": rep.get("local_expected_delta", ""),
            "primary_positive_species": len(primary_present),
            "validation_positive_species": len(validation_present),
            "positive_species_total": len(present),
            "positive_species": ";".join(sorted(present)),
            "primary_inferred_origins": pr.get("inferred_origins", ""),
            "primary_inferred_reversions": pr.get("inferred_reversions", ""),
            "mrca": pr.get("mrca", ""),
            "mrca_callable_support_fraction": pr.get("mrca_callable_support_fraction", ""),
            "interpretation": (
                "Candidate BLAST-gap indel; not a direct loss lesion unless local geometry/ORF/annotation criteria promote it."
                if str(rep.get("event_type", "")).startswith("candidate_") else
                "Provisional splice-site observation; exact exon boundary is required and annotation validation remains relevant."
                if str(rep.get("event_type", "")).startswith("potential_splice_") else
                "Derived stop downstream of a frame model; not an independent lesion."
                if str(rep.get("event_type", "")) == "frameshift_induced_stop" else
                "Direct gene-disrupting lesion; inspect branch mapping and callable absences."
                if boolish(rep.get("gene_disrupting", False)) else
                "Sequence event is tracked phylogenetically but is not classified as gene-disrupting by the evidence engine."
            ),
        })
        mr = {"event_id": eid, "event_type": rep.get("event_type", ""), "gene_disrupting": boolish(rep.get("gene_disrupting", False))}
        for sp in species_order:
            mr[sp] = states[sp]
            long_rows.append({"event_id": eid, "event_key": key, "species_key": sp,
                              "state": states[sp], "panel_analysis_tier": panel_meta.get(sp, {}).get("Panel Analysis Tier", ""),
                              "panel_role": panel_meta.get(sp, {}).get("Panel Role", "")})
        matrix_rows.append(mr)
    cat = pd.DataFrame(catalog_rows)
    mat = pd.DataFrame(matrix_rows)
    cat.to_csv(tables / "event_catalog.tsv", sep="\t", index=False)
    mat.to_csv(tables / "event_sharing_matrix.tsv", sep="\t", index=False)
    pd.DataFrame(long_rows).to_csv(tables / "event_phylogeny_map.tsv", sep="\t", index=False)
    return cat, mat, species_order


def _v32_find_clade_by_label(tree, label: str):
    for c in tree.find_clades(order="preorder"):
        if _v32_node_label(c) == label:
            return c
    return None


def _v32_labeled_tree_for_origin(panel_tree: Path, name_map: Dict[str, str], states_df: pd.DataFrame,
                                  target_child_label: str) -> Tuple[str, Dict[str, Any]]:
    """PAML categories under v3.8 adjudicated irreversible loss inference.

    0=functional background; #1=target mixed loss branch; #2=descendants of target loss;
    #3=branches within other independently inferred loss subtrees. No reversible Fitch states
    or artificial regain categories are used.
    """
    tree = Phylo.read(str(panel_tree), "newick")
    keep = set(name_map)
    for tip in list(tree.get_terminals()):
        if str(tip.name) not in keep:
            try: tree.prune(tip)
            except Exception: pass
    parents,_ = assign_parents(tree)
    target = _v32_find_clade_by_label(tree, target_child_label)
    if target is None: raise RuntimeError(f"Target loss-origin branch {target_child_label!r} is absent after alignment pruning")
    if target is tree.root: raise RuntimeError("Cannot label the root as a mixed branch")

    origins = _v37_irreversible_origin_table(states_df, panel_tree, outdir=None)
    other_labels=set(origins.loc[(origins.transition_type=="LOSS") & (origins.child_node.astype(str)!=str(target_child_label)),"child_node"].astype(str)) if not origins.empty else set()
    other_roots=[c for c in tree.find_clades(order="preorder") if _v32_node_label(c) in other_labels]
    target_desc={id(c) for c in target.find_clades()}
    other_desc=set()
    for o in other_roots: other_desc |= {id(c) for c in o.find_clades()}

    category={}
    for cl in tree.find_clades(order="preorder"):
        if cl is tree.root: category[id(cl)]=0
        elif cl is target: category[id(cl)]=1
        elif id(cl) in target_desc: category[id(cl)]=2
        elif id(cl) in other_desc: category[id(cl)]=3
        else: category[id(cl)]=0

    original_tip_names={id(t):str(t.name) for t in tree.get_terminals()}
    for tip in tree.get_terminals(): tip.name=name_map.get(original_tip_names[id(tip)],safe_name(original_tip_names[id(tip)]))
    def render(cl):
        base=str(cl.name) if cl.is_terminal() else "("+",".join(render(x) for x in cl.clades)+")"
        cat=category.get(id(cl),0)
        return base+(f" #{cat}" if cat>0 else "")
    counts=Counter(category.values())
    return render(tree.root)+";\n",{
        "functional_branches":int(counts.get(0,0)),"target_mixed_branches":int(counts.get(1,0)),
        "pseudogene_branches":int(counts.get(2,0)),"other_transition_branches":int(counts.get(3,0)),
    }


def _v32_parse_codeml_omegas(text: str) -> List[float]:
    hits: List[List[float]] = []
    for pat in [r"w \(dN/dS\) for branches:\s*([^\n\r]+)", r"omega \(dN/dS\) =\s*([^\n\r]+)"]:
        for m in re.finditer(pat, text):
            vals = []
            for x in re.findall(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", m.group(1)):
                try:
                    vals.append(float(x))
                except ValueError:
                    pass
            if vals:
                hits.append(vals)
    return hits[-1] if hits else []


def run_paml_branch_models(outdir: Path, alignment_phy: Path, panel_tree: Path,
                           name_map: Dict[str, str], codeml_exe: str,
                           stem_loss: bool) -> pd.DataFrame:
    """v3.2: run a separate Meredith branch model for every inferred PRIMARY cetacean loss origin."""
    pdir = outdir / "selection_and_timing" / "paml"
    pdir.mkdir(parents=True, exist_ok=True)
    states = _safe_read_tsv(outdir / "tables" / "primary_species_gene_state.tsv")
    origins = _v32_origin_table(states, panel_tree, outdir)
    targets = origins[(origins.transition_type == "LOSS") & (origins.scope == "CETACEAN")].copy() if not origins.empty else pd.DataFrame()
    rows: List[Dict[str, Any]] = []
    if targets.empty:
        df = pd.DataFrame([{
            "loss_id": "", "loss_origin": "", "codon_frequency_model": "NOT_RUN", "CodonFreq": "",
            "returncode": 0, "parse_warning": "No PRIMARY cetacean loss origin was inferred, so no Meredith mixed branch exists."
        }])
        df.to_csv(pdir / "paml_omega_summary.tsv", sep="\t", index=False)
        return df

    # Meredith et al. used CodonFreq=3. CF1/CF2 are retained as sensitivity analyses.
    models = [("CF3_MEREDITH", 3, True), ("CF1_SENSITIVITY", 1, False), ("CF2_SENSITIVITY", 2, False)]
    for _, origin in targets.iterrows():
        loss_id = str(origin.transition_id)
        child = str(origin.child_node)
        try:
            labeled, counts = _v32_labeled_tree_for_origin(panel_tree, name_map, states, child)
        except Exception as e:
            rows.append({"loss_id": loss_id, "loss_origin": child, "codon_frequency_model": "NOT_RUN", "returncode": 1,
                         "parse_warning": f"Could not construct branch categories: {type(e).__name__}: {e}"})
            continue
        for cf_name, codon_freq, canonical in models:
            rdir = pdir / loss_id / cf_name
            rdir.mkdir(parents=True, exist_ok=True)
            seq = rdir / "alignment.phy"; treefile = rdir / "tree.nwk"; ctl = rdir / "codeml.ctl"
            shutil.copy2(alignment_phy, seq)
            treefile.write_text(labeled)
            ctl.write_text(textwrap.dedent(f"""\
                seqfile = alignment.phy
                treefile = tree.nwk
                outfile = mlc.txt
                noisy = 3
                verbose = 1
                runmode = 0
                seqtype = 1
                CodonFreq = {codon_freq}
                clock = 0
                aaDist = 0
                model = 2
                NSsites = 0
                icode = 0
                Mgene = 0
                fix_kappa = 0
                kappa = 2
                fix_omega = 0
                omega = 0.5
                getSE = 0
                RateAncestor = 0
                Small_Diff = 5e-7
                cleandata = 0
                method = 0
            """))
            cp = subprocess.run([codeml_exe, ctl.name], cwd=str(rdir), stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, text=True, check=False)
            mlc = rdir / "mlc.txt"
            combined = (mlc.read_text(errors="replace") if mlc.exists() else "") + "\n" + cp.stdout + "\n" + cp.stderr
            omegas = _v32_parse_codeml_omegas(combined)
            row: Dict[str, Any] = {
                "loss_id": loss_id, "loss_origin": child,
                "parent_node": origin.parent_node,
                "codon_frequency_model": cf_name, "CodonFreq": codon_freq,
                "canonical_meredith_model": canonical,
                "returncode": cp.returncode,
                "omega_functional": float("nan"), "omega_transition": float("nan"),
                "omega_pseudogene_estimated": float("nan"), "omega_other_transitions": float("nan"),
                "omega_vector": ";".join(map(str, omegas)), "output": str(mlc),
                **counts,
            }
            if len(omegas) >= 2:
                row["omega_functional"] = omegas[0]
                row["omega_transition"] = omegas[1]
                row["omega_background_functional"] = omegas[0]
                row["omega_target_mixed_branch"] = omegas[1]
                if counts.get("pseudogene_branches", 0) > 0 and len(omegas) >= 3:
                    row["omega_pseudogene_estimated"] = omegas[2]
                    row["omega_post_loss_pseudogene"] = omegas[2]
                    if len(omegas) >= 4:
                        row["omega_other_transitions"] = omegas[3]
                elif counts.get("pseudogene_branches", 0) == 0:
                    row["parse_warning"] = "No post-loss pseudogene branch exists in the sampled topology; estimated pseudogene omega is unavailable, but the fixed omega=1 Meredith sensitivity calculation remains possible."
                else:
                    row["parse_warning"] = "Pseudogene category exists but its omega could not be parsed; fixed omega=1 timing may still be possible."
            else:
                row["parse_warning"] = "Could not parse functional and target mixed-branch omega estimates from codeml output"
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(pdir / "paml_omega_summary.tsv", sep="\t", index=False)
    return df


def _v32_meredith_raw(total_branch_myr: float, omega_m: float, omega_f: float,
                      omega_p: float, functional_ds_ratio: float) -> Tuple[float, float]:
    r = float(functional_ds_ratio)
    vals = [total_branch_myr, omega_m, omega_f, omega_p, r]
    if not all(math.isfinite(float(x)) for x in vals) or total_branch_myr <= 0 or r <= 0:
        return float("nan"), float("nan")
    den = (omega_p - omega_m) + r * (omega_m - omega_f)
    if abs(den) < 1e-12:
        return float("nan"), float("nan")
    tf = total_branch_myr * (omega_p - omega_m) / den
    return tf, total_branch_myr - tf


def build_loss_timing_report(outdir: Path, paml_df: pd.DataFrame, stem_info: Dict[str, Any],
                             older_age_ma: float, younger_age_ma: float) -> pd.DataFrame:
    """v3.2 Meredith timing for each independently inferred cetacean loss branch.

    Every algebraic calculation is retained, including invalid mixtures, so 'not estimable'
    is explained rather than silently producing an empty table.
    """
    tdir = outdir / "selection_and_timing"; tdir.mkdir(parents=True, exist_ok=True)
    states = _safe_read_tsv(outdir / "tables" / "primary_species_gene_state.tsv")
    tree_path = outdir / "primary_species_tree.newick"
    origins = _v32_origin_table(states, tree_path, outdir) if tree_path.exists() else pd.DataFrame()
    omap = origins.set_index("transition_id").to_dict(orient="index") if not origins.empty else {}
    rows: List[Dict[str, Any]] = []
    if paml_df is None or paml_df.empty:
        paml_df = pd.DataFrame()

    for _, pr in paml_df.iterrows():
        loss_id = str(pr.get("loss_id", ""))
        if not loss_id or loss_id not in omap:
            continue
        origin = omap[loss_id]
        older = _as_float(origin.get("older_bound_ma"), float("nan"))
        younger = _as_float(origin.get("younger_bound_ma"), float("nan"))
        T = _as_float(origin.get("branch_duration_myr"), float("nan"))
        wf = _as_float(pr.get("omega_functional"), float("nan"))
        wm = _as_float(pr.get("omega_transition"), float("nan"))
        wp_est = _as_float(pr.get("omega_pseudogene_estimated"), float("nan"))
        for psource, wp in [("estimated_from_post_loss_branches", wp_est), ("fixed_to_1", 1.0)]:
            for ds_model, ratio in [("equal_synonymous_rates", 1.0), ("functional_dS_0.7x_pseudogene_dS", 0.7)]:
                tf, tp = _v32_meredith_raw(T, wm, wf, wp, ratio)
                alg_age = older - tf if math.isfinite(older) and math.isfinite(tf) else float("nan")
                endpoint_ok = all(math.isfinite(x) for x in [wf, wm, wp]) and min(wf, wp) <= wm <= max(wf, wp)
                durations_ok = all(math.isfinite(x) for x in [T, tf, tp]) and T > 0 and -1e-9 <= tf <= T + 1e-9 and -1e-9 <= tp <= T + 1e-9
                bracket_ok = math.isfinite(alg_age) and math.isfinite(older) and math.isfinite(younger) and younger - 1e-9 <= alg_age <= older + 1e-9
                if not math.isfinite(T):
                    status = "NO_ABSOLUTE_BRANCH_BRACKET"
                    reason = "One or both dated endpoints are unavailable on the bundled backbone."
                elif not all(math.isfinite(x) for x in [wf, wm, wp]):
                    status = "PAML_OMEGA_UNAVAILABLE"
                    reason = "Required omega estimate(s) could not be parsed from codeml."
                elif not endpoint_ok:
                    status = "INVALID_MIXED_OMEGA"
                    reason = (f"Mixed-branch omega ({wm:.5g}) is not between functional ({wf:.5g}) and pseudogene ({wp:.5g}) omega; "
                              "the functional-to-pseudogene mixture model cannot yield non-negative component durations.")
                elif not durations_ok or not bracket_ok:
                    status = "INVALID_COMPONENT_DURATIONS"
                    reason = "The algebraic solution places functional/pseudogenic duration outside the physical branch or the loss age outside its phylogenetic bracket."
                else:
                    status = "VALID"
                    reason = "Meredith mixture solution yields non-negative functional and pseudogenic durations within the dated loss branch."
                rows.append({
                    "loss_id": loss_id,
                    "loss_origin": origin.get("child_node", ""),
                    "parent_node": origin.get("parent_node", ""),
                    "scope": origin.get("scope", ""),
                    "older_bound_ma": older, "younger_bound_ma": younger, "branch_duration_myr": T,
                    "codon_frequency_model": pr.get("codon_frequency_model", ""),
                    "CodonFreq": pr.get("CodonFreq", ""),
                    "canonical_meredith_model": bool(pr.get("canonical_meredith_model", False)),
                    "omega_functional": wf, "omega_mixed_branch": wm,
                    "omega_pseudogene": wp, "omega_pseudogene_source": psource,
                    "synonymous_rate_model": ds_model, "functional_to_pseudogene_dS_ratio": ratio,
                    "functional_duration_myr_algebraic": tf,
                    "pseudogenic_duration_myr_algebraic": tp,
                    "algebraic_loss_age_ma": alg_age,
                    "estimated_loss_age_ma": alg_age if status == "VALID" else float("nan"),
                    "calculation_status": status,
                    "valid_within_phylogenetic_bracket": status == "VALID",
                    "interpretation": reason,
                })
    df = pd.DataFrame(rows)
    df.to_csv(tdir / "meredith_loss_timing_estimates.tsv", sep="\t", index=False)
    if not df.empty:
        valid = df[df.calculation_status == "VALID"].copy()
        canonical = valid[valid.canonical_meredith_model == True].copy()
    else:
        valid = canonical = pd.DataFrame()
    per_origin = []
    for loss_id, od in origins[origins.transition_type == "LOSS"].groupby("transition_id") if not origins.empty else []:
        vv = canonical[canonical.loss_id == loss_id] if not canonical.empty else pd.DataFrame()
        va = valid[valid.loss_id == loss_id] if not valid.empty else pd.DataFrame()
        per_origin.append({
            "loss_id": loss_id,
            "loss_origin": od.iloc[0].child_node,
            "scope": od.iloc[0].scope,
            "phylogenetic_older_bound_ma": od.iloc[0].older_bound_ma,
            "phylogenetic_younger_bound_ma": od.iloc[0].younger_bound_ma,
            "canonical_valid_estimates": len(vv),
            "canonical_meredith_min_age_ma": float(vv.estimated_loss_age_ma.min()) if len(vv) else None,
            "canonical_meredith_max_age_ma": float(vv.estimated_loss_age_ma.max()) if len(vv) else None,
            "canonical_meredith_median_age_ma": float(vv.estimated_loss_age_ma.median()) if len(vv) else None,
            "all_sensitivity_valid_estimates": len(va),
            "all_models_min_age_ma": float(va.estimated_loss_age_ma.min()) if len(va) else None,
            "all_models_max_age_ma": float(va.estimated_loss_age_ma.max()) if len(va) else None,
            "timing_interpretation": (
                f"Canonical Meredith estimate available: {vv.estimated_loss_age_ma.min():.2f}-{vv.estimated_loss_age_ma.max():.2f} Ma (median {vv.estimated_loss_age_ma.median():.2f} Ma)."
                if len(vv) else
                "No valid canonical Meredith estimate; inspect calculation_status and interpretation in meredith_loss_timing_estimates.tsv."
            ),
        })
    summary_df = pd.DataFrame(per_origin)
    summary_df.to_csv(tdir / "meredith_loss_timing_summary_by_origin.tsv", sep="\t", index=False)
    summary = {
        "loss_scenario": stem_info.get("loss_scenario", ""),
        "cetacean_stem_loss_supported": bool(stem_info.get("cetacean_stem_loss_supported")),
        "inferred_loss_origins": origins[origins.transition_type == "LOSS"].to_dict(orient="records") if not origins.empty else [],
        "canonical_model": "CodonFreq=3, matching Meredith et al. 2009",
        "valid_meredith_estimate_count": len(valid),
        "canonical_valid_estimate_count": len(canonical),
        "interpretation": (
            "Timing is performed independently for each reconstructed loss-origin branch. A single cetacean-stem date is reported only when the topology supports a single Cetacea origin."
        ),
    }
    (tdir / "loss_timing_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    return df


def _v32_escape(v: Any) -> str:
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return ""
    return html.escape(str(v))


def _v32_num(v: Any, nd: int = 2, suffix: str = "") -> str:
    x = _as_float(v, float("nan"))
    return f"{x:.{nd}f}{suffix}" if math.isfinite(x) else "NA"


def _v32_html_table(df: pd.DataFrame, cols: Optional[Sequence[str]] = None, *, max_rows: Optional[int] = None,
                    classes: str = "") -> str:
    if df is None or df.empty:
        return '<p class="muted">No rows.</p>'
    d = df.copy()
    if cols:
        d = d[[c for c in cols if c in d.columns]]
    if max_rows is not None:
        d = d.head(max_rows)
    return d.to_html(index=False, escape=True, border=0, classes=classes)


def _v32_primary_tree_svg(outdir: Path, states_df: pd.DataFrame, origins: pd.DataFrame,
                          catalog: pd.DataFrame) -> str:
    path = outdir / "primary_species_tree.newick"
    if not path.exists():
        return '<p class="warn">Primary tree file is unavailable.</p>'
    tree = Phylo.read(str(path), "newick")
    tips = tree.get_terminals()
    if not tips:
        return ""
    state_meta = states_df.set_index("species_key", drop=False).to_dict(orient="index") if states_df is not None and not states_df.empty else {}
    parents, depth = assign_parents(tree)
    max_depth = max(depth.values()) if depth else 1
    ystep = 40; top = 35; left = 30; dx = 155; label_xpad = 15
    y: Dict[int, float] = {id(t): top + i * ystep for i, t in enumerate(tips)}
    for cl in tree.find_clades(order="postorder"):
        if not cl.is_terminal():
            ys = [y[id(c)] for c in cl.clades]
            y[id(cl)] = sum(ys) / len(ys)
    x = {id(c): left + depth[id(c)] * dx for c in tree.find_clades(order="preorder")}
    width = max(1400, int(left + (max_depth + 1) * dx + 520))
    height = int(top * 2 + max(1, len(tips) - 1) * ystep + 30)
    loss_by_child: Dict[str, List[str]] = defaultdict(list)
    if origins is not None and not origins.empty:
        for _, r in origins[origins.transition_type == "LOSS"].iterrows():
            loss_by_child[str(r.child_node)].append(str(r.transition_id))
    evt_by_origin: Dict[str, List[str]] = defaultdict(list)
    if catalog is not None and not catalog.empty:
        for _, r in catalog[catalog.gene_disrupting == True].iterrows():
            et = str(r.get("event_type", ""))
            if et.startswith("candidate_") or et.startswith("potential_splice_") or et == "frameshift_induced_stop":
                continue
            for node in str(r.get("primary_inferred_origins", "")).split("|"):
                node = node.strip()
                if node and node.lower() != "nan":
                    evt_by_origin[node].append(str(r.event_id))
    parts = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" aria-label="Primary phylogenetic gene-state tree">']
    parts.append('<defs><style>.br{stroke:#667085;stroke-width:1.5;fill:none}.nodeLabel{font:11px system-ui;fill:#475467}.tipLabel{font:13px system-ui;fill:#101828}.statusText{font:11px system-ui;font-weight:700}.branchTag{font:10px system-ui;font-weight:700;fill:#175cd3}.eventTag{font:10px system-ui;fill:#7f56d9;text-decoration:underline}</style></defs>')
    # branches
    for cl in tree.find_clades(order="preorder"):
        if cl.is_terminal():
            continue
        kids = cl.clades
        if kids:
            parts.append(f'<line class="br" x1="{x[id(cl)]}" y1="{min(y[id(k)] for k in kids)}" x2="{x[id(cl)]}" y2="{max(y[id(k)] for k in kids)}"/>')
        for ch in kids:
            parts.append(f'<line class="br" x1="{x[id(cl)]}" y1="{y[id(ch)]}" x2="{x[id(ch)]}" y2="{y[id(ch)]}"/>')
    # internal labels plus branch tags
    for cl in tree.find_clades(order="preorder"):
        lab = _v32_node_label(cl)
        if not cl.is_terminal() and getattr(cl, "name", None):
            age = _v32_age_for_node(lab, is_terminal=False, overrides=_v32_load_age_overrides(outdir))
            age_txt = f" ({age:.2f} Ma)" if age is not None else ""
            parts.append(f'<text class="nodeLabel" x="{x[id(cl)]+4}" y="{y[id(cl)]-7}">{html.escape(lab+age_txt)}</text>')
        tags = loss_by_child.get(lab, [])
        evts = sorted(set(evt_by_origin.get(lab, [])))
        if tags:
            tx = (x[id(parents[id(cl)])] + x[id(cl)]) / 2 if parents.get(id(cl)) is not None else x[id(cl)]
            parts.append(f'<a href="#loss-{html.escape(tags[0])}"><text class="branchTag" x="{tx}" y="{y[id(cl)]-8}">{html.escape("/".join(tags))}</text></a>')
        if evts:
            tx = (x[id(parents[id(cl)])] + x[id(cl)]) / 2 if parents.get(id(cl)) is not None else x[id(cl)]
            shown = evts[:4]
            txt = ",".join(shown) + (f" +{len(evts)-4}" if len(evts) > 4 else "")
            parts.append(f'<a href="#event-{html.escape(shown[0])}"><text class="eventTag" x="{tx}" y="{y[id(cl)]+11}">{html.escape(txt)}</text></a>')
    # tips
    colors = {"LOST": "#d92d20", "INTACT": "#039855", "UNKNOWN": "#f79009"}
    for t in tips:
        sp = str(t.name); m = state_meta.get(sp, {}); st = str(m.get("gene_state", "UNKNOWN"))
        col = colors.get(st, "#667085")
        parts.append(f'<circle cx="{x[id(t)]}" cy="{y[id(t)]}" r="6" fill="{col}"><title>{html.escape(sp)}: {html.escape(st)}; {html.escape(str(m.get("state_reason", "")))}</title></circle>')
        parts.append(f'<a href="#species-{anchor_id(sp)}"><text class="tipLabel" x="{x[id(t)]+label_xpad}" y="{y[id(t)]+4}">{html.escape(sp)}</text></a>')
        parts.append(f'<text class="statusText" fill="{col}" x="{x[id(t)]+label_xpad+260}" y="{y[id(t)]+4}">{html.escape(st)}</text>')
    parts.append('</svg>')
    return "".join(parts)


def _v32_event_matrix_html(mat: pd.DataFrame, species_order: List[str], panel: pd.DataFrame) -> str:
    if mat is None or mat.empty:
        return '<p class="muted">No species-level events were called.</p>'
    panel_meta = panel.set_index("Species Key", drop=False).to_dict(orient="index") if panel is not None and not panel.empty else {}
    # Display disrupting events first. All events remain in the downloadable TSV.
    d = mat.copy()
    if "gene_disrupting" in d.columns:
        disrupting = d[d.gene_disrupting.astype(str).str.lower().isin(["true", "1"])]
        if not disrupting.empty:
            d = disrupting
    head = ['<div class="matrix-wrap"><table class="matrix"><thead><tr><th>Event</th><th>Type</th>']
    for sp in species_order:
        tier = str(panel_meta.get(sp, {}).get("Panel Analysis Tier", ""))
        cls = " validation-col" if tier == "VALIDATION" else ""
        head.append(f'<th class="rotate{cls}"><span>{html.escape(sp)}</span></th>')
    head.append('</tr></thead><tbody>')
    for _, r in d.iterrows():
        eid = str(r.get("event_id", "")); et = str(r.get("event_type", ""))
        head.append(f'<tr><th><a href="#event-{html.escape(eid)}">{html.escape(eid)}</a></th><td>{html.escape(et)}</td>')
        for sp in species_order:
            st = str(r.get(sp, "UNKNOWN"))
            cls = {"PRESENT": "ev-present", "ABSENT": "ev-absent", "UNKNOWN": "ev-unknown"}.get(st, "ev-unknown")
            head.append(f'<td class="{cls}" title="{html.escape(sp)}: {html.escape(st)}">{ {"PRESENT":"●","ABSENT":"○","UNKNOWN":"?"}.get(st,"?") }</td>')
        head.append('</tr>')
    head.append('</tbody></table></div>')
    return "".join(head)



def _v32_timeline_svg(origins: pd.DataFrame, timing_df: pd.DataFrame) -> str:
    """Compact Ma timeline for phylogenetic brackets and canonical Meredith estimates."""
    if origins is None or origins.empty:
        return '<p class="muted">No inferred transition branches to plot.</p>'
    d = origins[(origins.transition_type == "LOSS") & origins.older_bound_ma.notna() & origins.younger_bound_ma.notna()].copy()
    if d.empty:
        return '<p class="muted">No inferred loss branch has both absolute endpoints on the bundled dated backbone.</p>'
    max_age = max(55.0, float(pd.to_numeric(d.older_bound_ma, errors="coerce").max()) + 2.0)
    width = 1250; left = 230; right = 45; top = 40; rowh = 48
    plotw = width - left - right; height = top + rowh * len(d) + 55
    def xpos(age):
        # older at left, present at right
        return left + (max_age - float(age)) / max_age * plotw
    out = [f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" aria-label="Gene loss timing timeline">']
    out.append('<defs><style>.axis{stroke:#98a2b3;stroke-width:1}.tick{font:10px system-ui;fill:#667085}.lbl{font:12px system-ui;fill:#101828}.bracket{stroke:#175cd3;stroke-width:8;stroke-linecap:round}.estimate{stroke:#d92d20;stroke-width:3}.estdot{fill:#d92d20}.unc{font:10px system-ui;fill:#667085}</style></defs>')
    # axis
    yaxis = height - 35
    out.append(f'<line class="axis" x1="{left}" y1="{yaxis}" x2="{width-right}" y2="{yaxis}"/>')
    for age in range(0, int(max_age)+1, 5):
        x = xpos(age)
        out.append(f'<line class="axis" x1="{x}" y1="{yaxis}" x2="{x}" y2="{yaxis+5}"/><text class="tick" x="{x-8}" y="{yaxis+18}">{age}</text>')
    out.append(f'<text class="tick" x="{width-right-35}" y="{yaxis+32}">Ma</text>')
    for i, (_, r) in enumerate(d.iterrows()):
        y = top + i * rowh
        lid = str(r.transition_id); older=float(r.older_bound_ma); younger=float(r.younger_bound_ma)
        out.append(f'<a href="#loss-{html.escape(lid)}"><text class="lbl" x="10" y="{y+4}">{html.escape(lid+" "+str(r.child_node))}</text></a>')
        out.append(f'<line class="bracket" x1="{xpos(older)}" y1="{y}" x2="{xpos(younger)}" y2="{y}"><title>Phylogenetic bracket {older:.2f}-{younger:.2f} Ma</title></line>')
        if timing_df is not None and not timing_df.empty and "loss_id" in timing_df.columns:
            g = timing_df[(timing_df.loss_id.astype(str)==lid) & (timing_df.calculation_status.astype(str)=="VALID") & (timing_df.canonical_meredith_model.astype(str).str.lower().isin(["true","1"]))]
            if len(g):
                lo=float(g.estimated_loss_age_ma.min()); hi=float(g.estimated_loss_age_ma.max()); med=float(g.estimated_loss_age_ma.median())
                out.append(f'<line class="estimate" x1="{xpos(hi)}" y1="{y}" x2="{xpos(lo)}" y2="{y}"/><circle class="estdot" cx="{xpos(med)}" cy="{y}" r="6"><title>Canonical Meredith {lo:.2f}-{hi:.2f} Ma; median {med:.2f} Ma</title></circle>')
                out.append(f'<text class="unc" x="{min(xpos(lo), width-right-180)+8}" y="{y-10}">Meredith {lo:.2f}-{hi:.2f} Ma</text>')
            else:
                out.append(f'<text class="unc" x="{xpos(younger)+8}" y="{y+4}">no valid canonical Meredith estimate</text>')
    out.append('</svg>')
    return ''.join(out)


def _v32_interpretation(gene: str, stem_info: Dict[str, Any], origins: pd.DataFrame,
                        timing_df: pd.DataFrame, validation_states: pd.DataFrame) -> Tuple[str, str]:
    cet_orig = origins[(origins.transition_type == "LOSS") & (origins.scope == "CETACEAN")] if origins is not None and not origins.empty else pd.DataFrame()
    valid = timing_df[timing_df.calculation_status == "VALID"] if timing_df is not None and not timing_df.empty and "calculation_status" in timing_df.columns else pd.DataFrame()
    canonical = valid[valid.canonical_meredith_model == True] if not valid.empty and "canonical_meredith_model" in valid.columns else pd.DataFrame()
    if stem_info.get("cetacean_stem_loss_supported"):
        headline = "A single cetacean-stem loss is supported by irreversible reconstruction of the PRIMARY consensus states."
    elif len(cet_orig):
        headline = f"A single cetacean-stem loss is not supported; {len(cet_orig)} independent/later irreversible cetacean loss origin(s) are reconstructed."
    else:
        headline = "No confident cetacean loss origin is reconstructed from PRIMARY consensus states."
    details = []
    if len(cet_orig):
        details.append("Reconstructed cetacean loss branches: " + "; ".join(f"{r.transition_id} {r.parent_node} → {r.child_node}" for _, r in cet_orig.iterrows()) + ".")
    if len(canonical):
        by = []
        for lid, g in canonical.groupby("loss_id"):
            by.append(f"{lid}: {g.estimated_loss_age_ma.min():.2f}-{g.estimated_loss_age_ma.max():.2f} Ma (median {g.estimated_loss_age_ma.median():.2f} Ma)")
        details.append("Valid canonical Meredith (CodonFreq=3) estimates: " + "; ".join(by) + ".")
    elif len(cet_orig):
        details.append("No valid canonical Meredith age is currently available for one or more reconstructed branches; the timing table states whether the cause is a missing absolute node age, unavailable PAML omega, or an invalid mixed-omega solution.")
    if validation_states is not None and not validation_states.empty:
        vi = int((validation_states.gene_state == "INTACT").sum()); vl = int((validation_states.gene_state == "LOST").sum()); vu = int((validation_states.gene_state == "UNKNOWN").sum())
        details.append(f"VALIDATION genomes are excluded from inference and PAML: {vl} LOST, {vi} INTACT, {vu} UNKNOWN.")
    return headline, " ".join(details)


def write_timing_html(outdir: Path, gene: str, stem_info: Dict[str, Any],
                      stem_events: pd.DataFrame, paml_df: pd.DataFrame, timing_df: pd.DataFrame,
                      validation_states: Optional[pd.DataFrame] = None,
                      validation_event_support: Optional[pd.DataFrame] = None,
                      validation_summary: Optional[pd.DataFrame] = None) -> Path:
    """v3.2 detailed, navigable evidence/timing report with inline phylogeny and event sharing."""
    p = outdir / "gene_loss_timing_report.html"
    tables = outdir / "tables"
    primary_states = _safe_read_tsv(tables / "primary_species_gene_state.tsv")
    all_states = _safe_read_tsv(tables / "species_gene_state.tsv")
    sanity_df = _safe_read_tsv(tables / "gene_level_sanity.tsv")
    sanity = sanity_df.iloc[0].to_dict() if sanity_df is not None and not sanity_df.empty else {}
    panel = _safe_read_tsv(outdir / "inputs" / "selected_species_panel.tsv")
    origins = _v32_origin_table(primary_states, outdir / "primary_species_tree.newick", outdir)
    catalog, matrix, species_order = _v32_event_state_matrix(outdir)
    tree_svg_html = _v32_primary_tree_svg(outdir, primary_states, origins, catalog)
    headline, interp = _v32_interpretation(gene, stem_info, origins, timing_df, validation_states if validation_states is not None else pd.DataFrame())

    valid = timing_df[timing_df.calculation_status == "VALID"] if timing_df is not None and not timing_df.empty and "calculation_status" in timing_df.columns else pd.DataFrame()
    canonical = valid[valid.canonical_meredith_model == True] if not valid.empty and "canonical_meredith_model" in valid.columns else pd.DataFrame()
    cet_orig = origins[(origins.transition_type == "LOSS") & (origins.scope == "CETACEAN")] if not origins.empty else pd.DataFrame()
    disruptive_events = catalog[catalog.gene_disrupting == True] if not catalog.empty else pd.DataFrame()
    if not disruptive_events.empty:
        et = disruptive_events.event_type.astype(str)
        raw_direct = disruptive_events[~et.str.startswith("candidate_") & ~et.str.startswith("potential_splice_") & (et != "frameshift_induced_stop")]
        def _validated_direct_row(rr):
            typ = str(rr.get("event_type", ""))
            if typ == "probable_exon_deletion":
                return True
            if typ in {"premature_stop", "start_lost", "stop_lost"}:
                return truthy(rr.get("direct_local_validated", False))
            return False
        direct_events = raw_direct[raw_direct.apply(_validated_direct_row, axis=1)].copy() if not raw_direct.empty else raw_direct
        candidate_events = disruptive_events.drop(index=direct_events.index)
    else:
        direct_events = pd.DataFrame(); candidate_events = pd.DataFrame()
    primary_lost = int((primary_states.gene_state == "LOST").sum()) if not primary_states.empty else 0
    primary_intact = int((primary_states.gene_state == "INTACT").sum()) if not primary_states.empty else 0
    primary_unknown = int((primary_states.gene_state == "UNKNOWN").sum()) if not primary_states.empty else 0

    if len(canonical):
        meredith_card = f"{canonical.estimated_loss_age_ma.min():.2f}-{canonical.estimated_loss_age_ma.max():.2f} Ma"
        meredith_sub = f"across {len(canonical)} valid canonical calculation(s)"
    else:
        meredith_card = "Not valid/available"
        meredith_sub = "see branch-specific diagnostics below"

    css = r'''
    :root{--ink:#101828;--muted:#667085;--border:#d0d5dd;--bg:#f7f8fa;--card:#fff;--good:#039855;--bad:#d92d20;--warn:#f79009;--purple:#7f56d9;--blue:#175cd3}
    *{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:14px/1.5 system-ui,-apple-system,Segoe UI,Arial,sans-serif}header{background:#0b2239;color:#fff;padding:24px 30px;position:sticky;top:0;z-index:20}header h1{margin:0;font-size:25px}.wrap{max-width:1650px;margin:auto;padding:22px}.nav{display:flex;gap:14px;flex-wrap:wrap;margin-top:8px}.nav a{color:#d7e8ff}.card{background:var(--card);border:1px solid var(--border);border-radius:10px;padding:18px;margin:15px 0;box-shadow:0 1px 2px #10182810}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:12px}.metric{border:1px solid #eaecf0;border-radius:9px;padding:14px;background:#fcfcfd}.metric b{display:block;font-size:22px}.metric small,.muted{color:var(--muted)}.conclusion{font-size:17px;border-left:5px solid var(--blue);padding:12px 16px;background:#eff8ff}.warn{border-left:5px solid var(--warn);padding:10px 14px;background:#fffaeb}.badbox{border-left:5px solid var(--bad);padding:10px 14px;background:#fef3f2}.goodbox{border-left:5px solid var(--good);padding:10px 14px;background:#ecfdf3}table{border-collapse:collapse;width:100%;font-size:12px;margin:8px 0}th,td{border:1px solid #eaecf0;padding:6px;vertical-align:top}th{background:#f2f4f7;text-align:left;position:sticky;top:93px;z-index:4}.scroll{overflow:auto;max-height:760px}.treebox{overflow:auto;border:1px solid #eaecf0;background:#fff;border-radius:8px}.legend{display:flex;gap:16px;flex-wrap:wrap;margin:8px 0}.dot{display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:5px}.matrix-wrap{overflow:auto;max-height:850px;border:1px solid #eaecf0}.matrix{width:max-content;min-width:100%}.matrix th.rotate{height:180px;width:30px;min-width:30px;vertical-align:bottom;padding:0}.matrix th.rotate>span{display:inline-block;transform:translate(8px,-4px) rotate(-60deg);transform-origin:left bottom;width:190px}.matrix td{text-align:center;min-width:27px;padding:3px}.ev-present{background:#fecdca;color:#b42318;font-weight:800}.ev-absent{background:#d1fadf;color:#027a48}.ev-unknown{background:#f2f4f7;color:#667085}.validation-col{background:#eef4ff!important}.pill{display:inline-block;border-radius:12px;padding:2px 7px;margin:2px;background:#eef2f6;font-size:11px}.event{border-top:1px solid #eaecf0;padding:12px 0}.event:first-child{border-top:0}.event h4{margin:0 0 5px}.event a,.wrap a{color:#175cd3;text-decoration:none}.event a:hover,.wrap a:hover{text-decoration:underline}.mono{font-family:ui-monospace,SFMono-Regular,Consolas,monospace;font-size:12px}details{margin:8px 0}summary{cursor:pointer;font-weight:600}.status-VALID{background:#ecfdf3}.status-INVALID_MIXED_OMEGA,.status-INVALID_COMPONENT_DURATIONS{background:#fef3f2}.status-NO_ABSOLUTE_BRANCH_BRACKET,.status-PAML_OMEGA_UNAVAILABLE{background:#fffaeb}@media print{header{position:static}.wrap{max-width:none}.card{break-inside:avoid;box-shadow:none}th{position:static}}
    '''
    body = [f'<!doctype html><html><head><meta charset="utf-8"><title>{html.escape(gene)} detailed gene-loss chronology</title><style>{css}</style></head><body>']
    body.append(f'<header><h1>{html.escape(gene)}: phylogenetic gene-loss evidence and molecular timing</h1><div class="nav"><a href="#conclusion">Conclusion</a><a href="#tree">Phylogeny</a><a href="#origins">Loss origins</a><a href="#sharing">Event sharing</a><a href="#events">Event catalog</a><a href="#timing">Meredith timing</a><a href="#paml">PAML</a><a href="#species">Species evidence</a><a href="#validation">Validation</a><a href="#methods">Methods</a></div></header><main class="wrap">')
    body.append(f'<section id="conclusion" class="card"><h2>Executive interpretation</h2><div class="conclusion"><b>{html.escape(headline)}</b><br>{html.escape(interp)}</div>')
    body.append('<div class="grid">')
    body.append(f'<div class="metric"><b>{primary_lost}/{len(primary_states)}</b>PRIMARY species LOST<small>{primary_intact} intact; {primary_unknown} unknown</small></div>')
    body.append(f'<div class="metric"><b>{len(cet_orig)}</b>cetacean loss origin(s)<small>irreversible consensus-state reconstruction</small></div>')
    body.append(f'<div class="metric"><b>{len(direct_events)}</b>validated direct disruptive event groups<small>{len(candidate_events)} candidate/unvalidated/derived groups tracked separately</small></div>')
    body.append(f'<div class="metric"><b>{html.escape(meredith_card)}</b>Meredith timing<small>{html.escape(meredith_sub)}</small></div>')
    body.append('</div>')
    if sanity:
        sstat = str(sanity.get("status", "PASS")); sreason = str(sanity.get("reason", ""))
        cls = "goodbox" if sstat == "PASS" else "badbox" if truthy(sanity.get("block_paml", False)) else "warn"
        body.append(f'<div class="{cls}"><b>Gene-level sanity gate: {html.escape(sstat)}</b><br>{html.escape(sreason)}</div>')
    if not stem_info.get("cetacean_stem_loss_supported"):
        body.append('<div class="warn"><b>Important:</b> the report does not force a cetacean-stem Meredith date when the topology rejects that scenario. Each independently reconstructed cetacean loss branch is instead dated separately when its branch has an absolute age bracket and a valid mixed-omega solution.</div>')
    body.append('<p class="muted">Formal topology uses PRIMARY consensus states after structural evidence, annotation/locus QC, and MACSE/TOGA-like gene-integrity review. Only CLEAR_LOSS is hard LOST and only high-confidence I is a hard INTACT veto; PI/UL/PG/M/PM remain UNKNOWN. Raw BLAST HSP gaps remain candidate indels only. Formal loss reconstruction is irreversible and does not invent gene regain events.</p></section>')

    body.append('<section id="tree" class="card"><h2>PRIMARY phylogenetic tree: gene status, inferred loss branches, and events</h2>')
    body.append('<div class="legend"><span><i class="dot" style="background:#039855"></i>INTACT</span><span><i class="dot" style="background:#d92d20"></i>LOST</span><span><i class="dot" style="background:#f79009"></i>UNKNOWN</span><span><b style="color:#175cd3">GL###</b> inferred gene-loss branch</span><span><b style="color:#7f56d9">EVT###</b> event origin; clickable</span></div>')
    body.append('<p class="muted">Known posterior mean node ages are printed next to major nodes. Click species names for their evidence row and EVT labels for event details.</p>')
    body.append(f'<div class="treebox">{tree_svg_html}</div></section>')

    body.append('<section id="origins" class="card"><h2>Inferred gene-loss chronology</h2>')
    if origins.empty:
        body.append('<p>No state transition was reconstructed.</p>')
    else:
        for _, r in origins.iterrows():
            cls = "goodbox" if r.transition_type == "LOSS" and r.scope == "CETACEAN" else "warn"
            body.append(f'<article id="loss-{html.escape(str(r.transition_id))}" class="{cls}"><b>{html.escape(str(r.transition_id))}: {html.escape(str(r.transition_type))}</b> &nbsp; {html.escape(str(r.parent_node))} → {html.escape(str(r.child_node))}<br>')
            if bool(r.absolute_bracket_available):
                body.append(f'<b>Branch bracket:</b> {_v32_num(r.older_bound_ma)} to {_v32_num(r.younger_bound_ma)} Ma ({_v32_num(r.branch_duration_myr)} Myr). ')
            else:
                body.append('<b>Absolute branch bracket:</b> not available on the bundled dated backbone. ')
            body.append(f'<b>Support:</b> {int(r.lost_descendants)}/{int(r.callable_descendants)} callable descendants are LOST. <span class="pill">{html.escape(str(r.scope))}</span><br><span class="muted">{html.escape(str(r.descendant_species))}</span></article>')
        body.append('<h3>Absolute chronology overview</h3><div class="treebox">' + _v32_timeline_svg(origins, timing_df) + '</div>')
        body.append('<p><a href="tables/gene_loss_origin_branches.tsv">Download gene_loss_origin_branches.tsv</a> · <a href="tables/dated_backbone_nodes.tsv">Dated backbone nodes</a></p>')
    body.append('</section>')

    body.append('<section id="sharing" class="card"><h2>Event sharing across the phylogeny</h2><p>● = event present at medium/high species-level confidence; ○ = confidently callable absence at the homologous exon; ? = insufficient evidence. Blue-tinted headers denote VALIDATION genomes.</p>')
    body.append(_v32_event_matrix_html(matrix, species_order, panel))
    body.append('<p><a href="tables/event_sharing_matrix.tsv">Download matrix</a> · <a href="tables/event_phylogeny_map.tsv">Download long-form event map</a></p></section>')

    body.append('<section id="events" class="card"><h2>Event catalog and branch sharing</h2>')
    if catalog.empty:
        body.append('<p>No events were recovered.</p>')
    else:
        for _, r in catalog.iterrows():
            body.append(f'<article class="event" id="event-{html.escape(str(r.event_id))}"><h4>{html.escape(str(r.event_id))} · {html.escape(str(r.event_type))}</h4>')
            etxt = str(r.event_type)
            provisional = etxt.startswith("candidate_") or etxt.startswith("potential_splice_") or etxt == "frameshift_induced_stop"
            gd = "candidate/provisional" if provisional else ("direct gene-disrupting" if truthy(r.gene_disrupting) else "tracked, non-disrupting")
            body.append(f'<span class="pill">{html.escape(gd)}</span><span class="pill">exon {html.escape(str(r.exon_index))}</span><span class="pill">CDS pos {html.escape(str(r.cds_pos))}</span>')
            body.append(f'<p><b>PRIMARY inferred origin(s):</b> {html.escape(str(r.primary_inferred_origins or "not uniquely resolved"))}<br><b>Species carrying event:</b> {html.escape(str(r.positive_species))}<br><b>Sharing:</b> {int(r.primary_positive_species)} PRIMARY + {int(r.validation_positive_species)} VALIDATION species.</p>')
            if provisional:
                body.append(f'<p><b>Validation:</b> {html.escape(str(r.get("validation_status", "")))}; local-indel validated={html.escape(str(r.get("local_indel_validated", "")))}; left/right flank identity={_v32_num(r.get("local_left_flank_identity"),3)}/{_v32_num(r.get("local_right_flank_identity"),3)}; observed/expected length delta={html.escape(str(r.get("local_observed_delta", "")))}/{html.escape(str(r.get("local_expected_delta", "")))}.</p>')
            if "event_evidence_level" in r.index:
                body.append(f'<p><b>v3.8 adjudication:</b> {html.escape(str(r.get("event_evidence_level", "")))}; loss-support={html.escape(str(r.get("loss_support_event", "")))}; polarization={html.escape(str(r.get("ancestral_polarization", "")))}; local realignment={html.escape(str(r.get("local_realign_validated", "")))}; miniprot frameshift support={html.escape(str(r.get("miniprot_frameshift_support", "")))}.<br><span class="muted">{html.escape(str(r.get("event_adjudication_reason", "")))}</span></p>')
            body.append(f'<div class="mono">event_key: {html.escape(str(r.event_key))}</div></article>')
        body.append('<p><a href="tables/event_catalog.tsv">Download event_catalog.tsv</a></p>')
    body.append('</section>')

    body.append('<section id="timing" class="card"><h2>Meredith et al. branch-specific molecular loss timing</h2>')
    body.append('<p>The canonical calculation uses PAML <code>CodonFreq=3</code>, matching Meredith et al. (2009). CF1 and CF2 are retained as sensitivity analyses. Each inferred loss branch is treated as the mixed branch; post-loss branches are pooled as the pseudogene category. The table always reports diagnostic calculations, even when biologically invalid.</p>')
    if timing_df is None or timing_df.empty:
        body.append('<div class="warn">No branch-specific timing calculations were generated. Check whether a cetacean loss origin exists and whether codeml was available.</div>')
    else:
        # concise canonical summary
        for lid, g in timing_df.groupby("loss_id"):
            origin = str(g.loss_origin.iloc[0]); canon = g[g.canonical_meredith_model == True]
            vv = canon[canon.calculation_status == "VALID"]
            body.append(f'<h3>{html.escape(str(lid))}: {html.escape(origin)}</h3>')
            ob=_as_float(g.older_bound_ma.iloc[0], float("nan")); yb=_as_float(g.younger_bound_ma.iloc[0], float("nan")); dur=_as_float(g.branch_duration_myr.iloc[0], float("nan"))
            if math.isfinite(ob) and math.isfinite(yb):
                body.append(f'<p><b>Phylogenetic branch bracket:</b> {ob:.2f} to {yb:.2f} Ma; duration {dur:.2f} Myr.</p>')
            else:
                body.append('<p><b>Phylogenetic branch bracket:</b> incomplete because one dated node is unavailable.</p>')
            if len(vv):
                body.append(f'<div class="goodbox"><b>Canonical Meredith age:</b> {vv.estimated_loss_age_ma.min():.2f}-{vv.estimated_loss_age_ma.max():.2f} Ma; median {vv.estimated_loss_age_ma.median():.2f} Ma. These values use CodonFreq=3 and the alternative pseudogene-omega / synonymous-rate assumptions.</div>')
            else:
                reasons = "; ".join(sorted(set(str(x) for x in canon.interpretation if str(x) and str(x) != "nan")))
                body.append(f'<div class="badbox"><b>No valid canonical Meredith age for this branch.</b> {html.escape(reasons)}</div>')
            showcols = ["codon_frequency_model","omega_functional","omega_mixed_branch","omega_pseudogene","omega_pseudogene_source","synonymous_rate_model","functional_duration_myr_algebraic","pseudogenic_duration_myr_algebraic","algebraic_loss_age_ma","estimated_loss_age_ma","calculation_status","interpretation"]
            body.append('<div class="scroll">' + _v32_html_table(canon, showcols) + '</div>')
        body.append('<details><summary>All CF1/CF2/CF3 sensitivity calculations</summary><div class="scroll">' + _v32_html_table(timing_df) + '</div></details>')
        body.append('<p><a href="tables/meredith_gene_loss_timing.tsv">Download report timing table</a> · <a href="selection_and_timing/meredith_loss_timing_estimates.tsv">Download full calculations</a> · <a href="selection_and_timing/meredith_loss_timing_summary_by_origin.tsv">Summary by loss origin</a></p>')
    body.append('</section>')

    body.append('<section id="paml" class="card"><h2>PAML branch-model estimates</h2><p>For each GL branch: category 0 = functional background, #1 = target mixed branch, #2 = post-loss pseudogene branches, #3 = other independent loss subtrees. This prevents unrelated independent loss origins from being folded into the target mixed branch; automatic regain/reversion states are not used.</p>')
    body.append('<div class="scroll">' + _v32_html_table(paml_df, ["loss_id","loss_origin","codon_frequency_model","CodonFreq","canonical_meredith_model","omega_functional","omega_transition","omega_pseudogene_estimated","omega_other_transitions","functional_branches","target_mixed_branches","pseudogene_branches","other_transition_branches","returncode","parse_warning","output"]) + '</div></section>')

    body.append('<section id="species" class="card"><h2>PRIMARY species gene-state evidence</h2><div class="scroll">')
    if primary_states.empty:
        body.append('<p>No PRIMARY state table.</p>')
    else:
        d = primary_states.copy()
        body.append('<table><thead><tr><th>Species</th><th>Clade</th><th>State</th><th>Callable exons</th><th>NCBI annotation</th><th>Annotation exception class</th><th>Locus concordance</th><th>Reconstructed ORF</th><th>Direct disruptions</th><th>Locally validated frameshifts</th><th>Validated net frame</th><th>Promoted shared frameshifts</th><th>Provisional events</th><th>Events</th><th>Interpretation</th></tr></thead><tbody>')
        for _, r in d.iterrows():
            sp = str(r.species_key); st = str(r.gene_state)
            ann = str(r.get("annotation_status", "")); acon = str(r.get("annotation_locus_concordance", ""))
            orf = "INTACT" if truthy(r.get("reconstructed_orf_intact", False)) else f"disrupted/uncertain; stops={r.get('reconstructed_internal_stop_count',0)}, mod3={r.get('reconstructed_length_mod3',0)}"
            body.append(f'<tr id="species-{anchor_id(sp)}"><td><a href="report.html#species-{anchor_id(sp)}">{html.escape(sp)}</a></td><td>{html.escape(str(r.panel_clade))}</td><td><b>{html.escape(st)}</b></td><td>{_v32_num(r.callable_exon_fraction,2)}</td><td>{html.escape(ann)}<br><span class="muted">{html.escape(str(r.get("annotation_transcript", "")))}</span></td><td>{html.escape(str(r.get("annotation_exception_class","")))}<br><span class="muted">veto={html.escape(str(bool(r.get("annotation_can_veto_loss",False))))}; {html.escape(str(r.get("annotation_exception_details","")))}</span></td><td>{html.escape(acon)}<br><span class="muted">identity={_v32_num(r.get("annotation_locus_identity"),3)}</span></td><td>{html.escape(orf)}</td><td>{html.escape(str(r.get("strong_disruptive_event_count",0)))}</td><td>{html.escape(str(r.get("locally_validated_frameshift_count",0)))}</td><td>Δ={html.escape(str(r.get("validated_frame_delta_sum",0)))}; mod3={html.escape(str(r.get("validated_frame_offset_mod3",0)))}</td><td>{html.escape(str(r.get("promoted_shared_frameshift_count",0)))}</td><td>{html.escape(str(r.get("provisional_disruptive_event_count",0)))}</td><td>{html.escape(str(r.disruptive_events))}</td><td>{html.escape(str(r.state_reason))}</td></tr>')
        body.append('</tbody></table>')
    body.append('</div><p><a href="tables/primary_species_gene_state.tsv">Download PRIMARY state table</a> · <a href="report.html">Open original exon/locus evidence report</a></p></section>')

    body.append('<section id="validation" class="card"><h2>VALIDATION-only evidence</h2><p>Lower-contiguity or otherwise validation-tier genomes are shown here as corroborating evidence only. They do not enter the PRIMARY ancestral reconstruction or PAML alignment.</p>')
    body.append('<h3>Validation species states</h3><div class="scroll">' + _v32_html_table(validation_states if validation_states is not None else pd.DataFrame()) + '</div>')
    body.append('<h3>Validation summary</h3>' + _v32_html_table(validation_summary if validation_summary is not None else pd.DataFrame()))
    body.append('<h3>Validation support for exact stem events</h3><div class="scroll">' + _v32_html_table(validation_event_support if validation_event_support is not None else pd.DataFrame()) + '</div></section>')

    body.append('<section id="methods" class="card"><h2>Interpretation and methods</h2>')
    body.append('<h3>v3.4 evidence hierarchy and false-positive controls</h3><p><b>BLAST HSP gaps are candidate indels, not confirmed frameshifts.</b> They remain provisional unless they are exactly shared by multiple phylogenetically coherent species, generate a severe ORF consequence, lie away from exon boundaries, and are not contradicted by an intact NCBI annotation. Splice dinucleotides are tested only when the exact query exon endpoint maps to a genomic coordinate. A complete species-specific NCBI coding annotation is used as a locus hint; disagreement with the de-novo locus produces ORTHOLOGY_CONFLICT/UNKNOWN. Direct stops, validated exon deletions, and other non-provisional lesions can support loss, but an intact annotation conflict is explicitly surfaced for independent verification.</p><p><a href="tables/species_annotation_audit.tsv">Species annotation audit</a> · <a href="tables/gene_level_sanity.tsv">Gene-level sanity gate</a></p>')
    body.append('<h3>What a Meredith age means</h3><p>A phylogenetically inferred loss branch is treated as a mixed branch containing a functional interval followed by a pseudogenic interval. Its branch duration comes from dated parent and child nodes. PAML estimates ω for the functional background, that mixed branch, and post-loss pseudogene branches.</p><div class="mono">T<sub>f</sub> = T(ω<sub>p</sub> − ω<sub>m</sub>) / [(ω<sub>p</sub> − ω<sub>m</sub>) + r(ω<sub>m</sub> − ω<sub>f</sub>)]<br>T<sub>p</sub> = T − T<sub>f</sub><br>loss age (Ma) = older-node age − T<sub>f</sub><br>r = 1.0 for equal synonymous rates; r = 0.7 for the alternative Meredith assumption.</div>')
    body.append('<h3>When an age is not reported</h3><p>The script does not turn an algebraic number into a biological estimate if the mixed ω is outside the interval between functional and pseudogene ω, if the resulting duration is negative/outside the branch, if PAML fails, or if an absolute age for a branch endpoint is unavailable. The raw algebraic result remains in the table for diagnosis.</p>')
    body.append('<h3>Dating backbone</h3><p>Bundled major-node means are from McGowen et al. (2020), six-partition autocorrelated MCMCTree estimates: Whippomorpha 53.92 Ma; Cetacea 36.72; Odontoceti 34.13; Mysticeti 25.73; Physeteroidea 22.11; Delphinoidea 19.78; Balaenopteroidea 15.74; Delphinidae 12.72. Additional/alternative node ages can be supplied without changing code by creating <code>inputs/node_ages.tsv</code> with columns <code>node</code> and <code>age_ma</code> before <code>--report-only</code>.</p>')
    body.append('<h3>Outputs for audit</h3><p><a href="tables/gene_loss_origin_branches.tsv">gene_loss_origin_branches.tsv</a> · <a href="tables/gene_loss_origin_candidates.tsv">gene_loss_origin_candidates.tsv</a> · <a href="tables/event_catalog.tsv">event_catalog.tsv</a> · <a href="tables/event_sharing_matrix.tsv">event_sharing_matrix.tsv</a> · <a href="selection_and_timing/paml/paml_omega_summary.tsv">paml_omega_summary.tsv</a> · <a href="selection_and_timing/meredith_loss_timing_estimates.tsv">meredith_loss_timing_estimates.tsv</a> · <a href="short_read_verification/">short-read verification directory</a></p>')
    body.append('</section></main></body></html>')
    p.write_text("".join(body), encoding="utf-8")
    return p



# -----------------------------------------------------------------------------
# v3.8 event adjudication + consensus irreversible inference + MACSE/TOGA-inspired integrity + HyPhy RELAX layer
# -----------------------------------------------------------------------------
RELAX_SCHEMA_VERSION = "v3.12-exception-aware-consensus-relax-v3"
INTEGRITY_SCHEMA_VERSION = "v3.17-toga-cesar-synteny-v6"
MACSE_SCHEMA_VERSION = "v3.8-macse-selection-alignment-v1"


def _find_hyphy_exe() -> Optional[str]:
    """Find a HyPhy executable without making it a hard dependency of the whole pipeline."""
    for name in ("hyphy", "HYPHYMP", "HYPHY"):
        p = shutil.which(name)
        if p:
            return p
    return None


def _find_macse_exe(explicit: Optional[str] = None) -> Optional[str]:
    """Find the Bioconda MACSE wrapper (normally `macse`) or an explicitly supplied path."""
    if explicit:
        p = Path(str(explicit)).expanduser()
        if p.exists():
            return str(p.resolve())
        q = shutil.which(str(explicit))
        if q:
            return q
    for name in ("macse", "macse2", "MACSE"):
        p = shutil.which(name)
        if p:
            return p
    return None


def _macse_prefix(macse_exe: str) -> List[str]:
    p = str(macse_exe)
    if p.lower().endswith(".jar"):
        java = shutil.which("java")
        if not java:
            raise RuntimeError("MACSE was supplied as a .jar but java is not available on PATH")
        return [java, "-jar", p]
    return [p]


def _bh_fdr(pvalues: Sequence[float]) -> List[float]:
    """Benjamini-Hochberg adjusted p-values, preserving input order."""
    vals = []
    for i, p in enumerate(pvalues):
        try:
            x = float(p)
        except Exception:
            x = float("nan")
        vals.append((i, x))
    finite = [(i, x) for i, x in vals if math.isfinite(x)]
    m = len(finite)
    out = [float("nan")] * len(vals)
    if not m:
        return out
    ranked = sorted(finite, key=lambda z: z[1])
    prev = 1.0
    for rank0 in range(m - 1, -1, -1):
        i, pv = ranked[rank0]
        rank = rank0 + 1
        q = min(prev, pv * m / rank, 1.0)
        prev = q
        out[i] = q
    return out


def _load_single_fasta_sequence(path: Path) -> str:
    try:
        return str(next(SeqIO.parse(str(path), "fasta")).seq).upper()
    except Exception:
        return ""


def _clean_raw_cds_for_macse(seq: str) -> str:
    """MACSE input is unaligned coding DNA; preserve N but remove alignment punctuation/gaps."""
    s = (seq or "").upper().replace("U", "T")
    return "".join(c for c in s if c in DNA_N)


def _write_fasta_records(path: Path, records: Sequence[Tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i+80] + "\n")


def _read_fasta_map(path: Path) -> Dict[str, str]:
    return {str(r.id): str(r.seq).upper() for r in SeqIO.parse(str(path), "fasta")}


def _macse_run(cmd: Sequence[str], log_path: Path, timeout: int = 7200) -> subprocess.CompletedProcess:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w") as log:
        return subprocess.run(list(map(str, cmd)), stdout=log, stderr=subprocess.STDOUT,
                              text=True, check=False, timeout=timeout)


def _macse_export_hyphy_safe(macse_exe: str, raw_nt: Path, out_nt: Path, out_aa: Path,
                             log_path: Path) -> None:
    """Use MACSE's own codon-aware exporter to mask internal stops/frameshifts."""
    cmd = _macse_prefix(macse_exe) + [
        "-prog", "exportAlignment", "-align", str(raw_nt),
        "-codonForInternalStop", "NNN",
        "-codonForFinalStop", "NNN",
        "-codonForInternalFS", "NNN",
        "-codonForExternalFS", "NNN",
        "-charForRemainingFS", "N",
        "-out_NT", str(out_nt), "-out_AA", str(out_aa),
    ]
    cp = _macse_run(cmd, log_path)
    if cp.returncode != 0 or not out_nt.exists() or out_nt.stat().st_size == 0:
        raise RuntimeError(f"MACSE exportAlignment failed with return code {cp.returncode}; see {log_path}")


def _codon_is_informative(cod: str) -> bool:
    return len(cod) == 3 and set(cod.upper()) <= DNA


def _sanitize_codon_alignment(seq_map: Dict[str, str]) -> Dict[str, str]:
    """Mask partial gaps, residual frameshift symbols and stop codons by whole codon."""
    if not seq_map:
        return {}
    lengths = {len(v) for v in seq_map.values()}
    if len(lengths) != 1:
        raise RuntimeError(f"MACSE returned unequal sequence lengths: {sorted(lengths)}")
    L = next(iter(lengths))
    if L % 3:
        # MACSE export should be codon length. Conservative fallback trims only the terminal remainder.
        L -= L % 3
    out: Dict[str, str] = {}
    for name, seq in seq_map.items():
        seq = seq[:L].upper().replace("U", "T")
        codons = []
        for i in range(0, L, 3):
            cod = seq[i:i+3]
            if len(cod) != 3 or any(c not in "ACGTN-" for c in cod):
                codons.append("NNN"); continue
            if "-" in cod and cod != "---":
                codons.append("NNN"); continue
            if cod == "---":
                codons.append("NNN"); continue
            if "N" in cod:
                codons.append("NNN"); continue
            try:
                if str(Seq(cod).translate()) == "*":
                    codons.append("NNN"); continue
            except Exception:
                codons.append("NNN"); continue
            codons.append(cod)
        out[name] = "".join(codons)
    return out


def _filter_macse_codon_columns(seq_map: Dict[str, str], intact_names: Sequence[str],
                                min_column_coverage: float = 0.50) -> Tuple[Dict[str, str], Dict[str, Any]]:
    if not seq_map:
        return {}, {"retained_codons": 0, "input_codons": 0}
    names = list(seq_map)
    L = len(next(iter(seq_map.values())))
    ncod = L // 3
    intact = [n for n in intact_names if n in seq_map]
    min_intact = min(2, len(intact)) if intact else 0
    keep_cols: List[int] = []
    for c in range(ncod):
        cods = {n: seq_map[n][c*3:(c+1)*3] for n in names}
        informative = sum(_codon_is_informative(x) for x in cods.values())
        intact_info = sum(_codon_is_informative(cods[n]) for n in intact)
        if informative / max(1, len(names)) < float(min_column_coverage):
            continue
        if min_intact and intact_info < min_intact:
            continue
        keep_cols.append(c)
    filtered = {
        n: "".join(seq_map[n][c*3:(c+1)*3] for c in keep_cols)
        for n in names
    }
    return filtered, {
        "input_codons": ncod,
        "retained_codons": len(keep_cols),
        "retained_column_fraction": len(keep_cols) / max(1, ncod),
        "minimum_intact_informative_per_column": min_intact,
        "min_column_coverage": float(min_column_coverage),
    }


def _aligned_sequence_qc(seq: str) -> Dict[str, Any]:
    ncod = len(seq) // 3
    usable = 0
    masked = 0
    for c in range(ncod):
        cod = seq[c*3:(c+1)*3]
        if _codon_is_informative(cod): usable += 1
        else: masked += 1
    return {
        "aligned_codons": ncod,
        "usable_codons": usable,
        "masked_codons": masked,
        "masked_codon_fraction": masked / max(1, ncod),
        "usable_codon_fraction": usable / max(1, ncod),
    }


def _pairwise_nt_identity_from_alignment(a: str, b: str) -> float:
    m = 0; n = 0
    for x, y in zip(a, b):
        if x in DNA and y in DNA:
            n += 1
            m += int(x == y)
    return m / n if n else float("nan")


def build_macse_selection_alignment(outdir: Path, results: List[Dict[str, Any]],
                                    primary_states: pd.DataFrame, annotation_df: pd.DataFrame,
                                    macse_exe: str, *, max_n_fraction: float = 0.25,
                                    min_usable_codons: int = 150,
                                    min_column_coverage: float = 0.50,
                                    max_refine_iter: int = 3) -> Tuple[Path, pd.DataFrame, Dict[str, str], Dict[str, Any]]:
    """Build a genuine frameshift/stop-aware codon MSA for HyPhy using MACSE.

    Unlike the PAML projection alignment, this starts from reconstructed unaligned CDS sequences.
    Structurally LOST sequences are supplied to MACSE as less-reliable sequences; UNKNOWNs are
    not pre-declared pseudogenes and use the standard penalty. This avoids circularly forcing
    frameshifts into ambiguous species.
    """
    mdir = outdir / "selection_and_timing" / "macse"
    mdir.mkdir(parents=True, exist_ok=True)
    state_map = primary_states.set_index("species_key", drop=False).to_dict(orient="index") if not primary_states.empty else {}
    ann_map = annotation_df.set_index("species_key", drop=False).to_dict(orient="index") if annotation_df is not None and not annotation_df.empty else {}
    result_map = {str(r.get("species_key", "")): r for r in results if r.get("status") == "ok"}

    # Stable unique names shared by the MACSE alignment and tree.
    name_map: Dict[str, str] = {}
    used = set()
    standard_records: List[Tuple[str, str]] = []
    lr_records: List[Tuple[str, str]] = []
    source_rows = []
    for sp, st in state_map.items():
        rr = result_map.get(str(sp), {})
        ann = ann_map.get(str(sp), {})
        source = "reconstructed_raw_CDS"
        seq = _clean_raw_cds_for_macse(str(rr.get("target_cds_raw", "") or ""))
        # For a confidently intact/concordant species, the downloaded annotation CDS is a
        # stronger sequence representation than a de-novo BLAST projection.
        if str(st.get("gene_state", "")) == "INTACT" and truthy(st.get("annotation_can_veto_loss", False)):
            ap = Path(str(ann.get("annotation_cds_fasta", ""))) if ann.get("annotation_cds_fasta") else None
            aseq = _load_single_fasta_sequence(ap) if ap and ap.exists() else ""
            aseq = _clean_raw_cds_for_macse(aseq)
            if len(aseq) >= 90:
                seq = aseq; source = "NCBI_intact_annotation_CDS"
        if len(seq) < 90:
            continue
        base = re.sub(r"[^A-Za-z0-9_]", "_", str(sp).replace(" ", "_"))[:28] or "taxon"
        nm = base; k = 2
        while nm in used:
            nm = (base[:24] + f"_{k}")[:28]; k += 1
        used.add(nm); name_map[str(sp)] = nm
        rec = (nm, seq)
        if str(st.get("gene_state", "")) == "LOST":
            lr_records.append(rec)
        else:
            standard_records.append(rec)
        source_rows.append({
            "species_key": sp, "macse_name": nm, "structural_state": st.get("gene_state", ""),
            "sequence_source": source, "input_nt": len(seq), "input_N_fraction": seq.count("N") / max(1, len(seq)),
        })
    if len(standard_records) + len(lr_records) < 8:
        raise RuntimeError("Too few reconstructed CDS sequences for MACSE selection alignment")

    standard_fa = mdir / "input_standard.fasta"
    lr_fa = mdir / "input_structural_lost_less_reliable.fasta"
    _write_fasta_records(standard_fa, standard_records)
    if lr_records:
        _write_fasta_records(lr_fa, lr_records)
    raw_nt = mdir / "macse_raw_NT.fasta"
    raw_aa = mdir / "macse_raw_AA.fasta"
    cmd = _macse_prefix(macse_exe) + [
        "-prog", "alignSequences", "-seq", str(standard_fa),
        "-out_NT", str(raw_nt), "-out_AA", str(raw_aa),
        "-max_refine_iter", str(max(0, int(max_refine_iter))),
    ]
    if lr_records:
        cmd += ["-seq_lr", str(lr_fa), "-fs_lr", "10", "-stop_lr", "10"]
    cp = _macse_run(cmd, mdir / "macse_align.log")
    if cp.returncode != 0 or not raw_nt.exists() or raw_nt.stat().st_size == 0:
        raise RuntimeError(f"MACSE alignSequences failed with return code {cp.returncode}; see {mdir/'macse_align.log'}")

    exported_nt = mdir / "macse_exported_NT.fasta"
    exported_aa = mdir / "macse_exported_AA.fasta"
    _macse_export_hyphy_safe(macse_exe, raw_nt, exported_nt, exported_aa, mdir / "macse_export.log")

    raw_nt_map = _read_fasta_map(raw_nt)
    raw_aa_map = _read_fasta_map(raw_aa) if raw_aa.exists() else {}
    safe_map = _sanitize_codon_alignment(_read_fasta_map(exported_nt))
    intact_names = [name_map[sp] for sp, st in state_map.items() if str(st.get("gene_state", "")) == "INTACT" and sp in name_map]
    filtered_map, col_qc = _filter_macse_codon_columns(safe_map, intact_names, min_column_coverage=min_column_coverage)

    # First-pass tip QC after homologous-column filtering.
    qc_by_name = {n: _aligned_sequence_qc(s) for n, s in filtered_map.items()}
    retained_names = {
        n for n, q in qc_by_name.items()
        if q["masked_codon_fraction"] <= float(max_n_fraction) and q["usable_codons"] >= int(min_usable_codons)
    }
    retained_intact = set(intact_names) & retained_names
    if len(retained_intact) < 2:
        # Keep the two best intact tips if possible; RELAX will still enforce its own reference threshold.
        candidates = sorted((n for n in intact_names if n in qc_by_name), key=lambda n: qc_by_name[n]["usable_codons"], reverse=True)
        retained_names.update(candidates[:2])
    final_map = {n: filtered_map[n] for n in filtered_map if n in retained_names}
    if len(final_map) < 8:
        raise RuntimeError(f"Only {len(final_map)} taxa pass MACSE RELAX alignment QC; need >=8")

    final_fa = mdir / "macse_hyphy_codon_alignment.fasta"
    _write_fasta_records(final_fa, list(final_map.items()))
    final_name_map = {sp: nm for sp, nm in name_map.items() if nm in final_map}

    # Anchor for gene-vs-gene comparisons: best retained structural-intact tip.
    anchor_name = None
    if retained_intact:
        anchor_name = max(retained_intact, key=lambda n: qc_by_name[n]["usable_codons"])
    elif final_map:
        anchor_name = next(iter(final_map))
    reverse_name = {v: k for k, v in name_map.items()}
    pair_dir = mdir / "pairwise_gene_alignments"; pair_dir.mkdir(parents=True, exist_ok=True)

    audit_rows = []
    src_map = {r["macse_name"]: r for r in source_rows}
    for nm in name_map.values():
        raw_nt_seq = raw_nt_map.get(nm, "")
        raw_aa_seq = raw_aa_map.get(nm, "")
        final_seq = filtered_map.get(nm, "")
        q = _aligned_sequence_qc(final_seq) if final_seq else {"aligned_codons":0,"usable_codons":0,"masked_codons":0,"masked_codon_fraction":1.0,"usable_codon_fraction":0.0}
        # Ignore a terminal AA stop when counting internal stops.
        aa_ungapped = raw_aa_seq.replace("-", "")
        internal_stops = aa_ungapped[:-1].count("*") if aa_ungapped else 0
        fs_chars = raw_nt_seq.count("!")
        ident = _pairwise_nt_identity_from_alignment(final_map.get(anchor_name, ""), final_map.get(nm, "")) if anchor_name and nm in final_map else float("nan")
        src = src_map.get(nm, {})
        audit_rows.append({
            **src,
            "macse_frameshift_markers": fs_chars,
            "macse_internal_stop_markers": internal_stops,
            **q,
            "eligible_for_relax": nm in final_map,
            "pairwise_nt_identity_to_anchor": ident,
            "anchor_species": reverse_name.get(anchor_name, "") if anchor_name else "",
            "macse_raw_aligned_nt": len(raw_nt_seq),
        })
        if anchor_name and nm in raw_nt_map and anchor_name in raw_nt_map:
            _write_fasta_records(pair_dir / f"{safe_name(reverse_name.get(nm,nm))}.vs_anchor.macse.fasta", [
                (anchor_name, raw_nt_map[anchor_name]), (nm, raw_nt_map[nm])
            ])
    audit = pd.DataFrame(audit_rows)
    audit.to_csv(mdir / "macse_alignment_audit.tsv", sep="\t", index=False)
    pd.DataFrame([{"species_key": sp, "macse_name": nm} for sp, nm in final_name_map.items()]).to_csv(
        mdir / "species_name_map.tsv", sep="\t", index=False)
    status = {
        "status":"COMPLETED", "schema":MACSE_SCHEMA_VERSION, "macse_executable":macse_exe,
        "input_species":len(name_map), "retained_species":len(final_map),
        "retained_intact_species":sum(1 for sp in final_name_map if str(state_map.get(sp,{}).get("gene_state")) == "INTACT"),
        "max_masked_codon_fraction":float(max_n_fraction), "min_usable_codons":int(min_usable_codons),
        **col_qc, "anchor_species":reverse_name.get(anchor_name, "") if anchor_name else "",
        "command":" ".join(map(str, cmd)),
    }
    pd.DataFrame([status]).to_csv(mdir / "macse_status.tsv", sep="\t", index=False)
    (mdir / "README.txt").write_text(
        "MACSE selection alignment (v3.8)\n"
        "Starts from unaligned reconstructed CDS rather than reference-coordinate projections.\n"
        "Structurally LOST sequences are supplied as MACSE less-reliable sequences; UNKNOWN sequences are not pre-declared pseudogenes.\n"
        "MACSE frameshift/stop-aware alignment is exported with internal frameshifts/stops masked by whole codons, then high-missingness codon columns/tips are removed before HyPhy.\n"
        "pairwise_gene_alignments/ contains anchor-vs-species gene alignments for manual integrity review.\n"
    )
    return final_fa, audit, final_name_map, status


def build_toga_like_integrity(outdir: Path, states_df: pd.DataFrame,
                              macse_audit: pd.DataFrame, results: Optional[List[Dict[str, Any]]] = None,
                              joint_intact_min_identity: float = 0.85,
                              orthology_rescue_threshold: float = 0.72) -> pd.DataFrame:
    """TOGA-inspired classification with v3.12 exception-aware annotation evidence separation.

    Supported non-disruptive variants, supported disruptive candidates (E2), and validated
    loss lesions (E3/E4) are treated separately. MACSE-only frameshifts cannot keep a clean
    non-cetacean ortholog in UNCERTAIN_LOSS, and a weak/divergent annotation cannot veto a
    clade-shared validated lesion.
    """
    tables = outdir / "tables"; tables.mkdir(parents=True, exist_ok=True)
    am = macse_audit.set_index("species_key", drop=False).to_dict(orient="index") if macse_audit is not None and not macse_audit.empty else {}
    result_map = {str(x.get("species_key", "")): x for x in (results or []) if x.get("status") == "ok"}
    rows = []
    for _, r in states_df.iterrows():
        sp = str(r.get("species_key", "")); a = am.get(sp, {}); rr0 = result_map.get(sp, {})
        structural = str(r.get("gene_state", "UNKNOWN")); role = str(r.get("panel_role", "")).lower(); is_cetacean = role == "cetacean"
        is_outgroup = role in {"land", "hippo"}
        structural_reason = str(r.get("state_reason", "") or "")
        callable_frac = _as_float(r.get("callable_exon_fraction"), 0.0)
        usable_frac = _as_float(a.get("usable_codon_fraction"), float("nan"))
        if not math.isfinite(usable_frac): usable_frac = callable_frac
        direct = _as_int(r.get("strong_disruptive_event_count"), 0) or 0
        localfs = _as_int(r.get("locally_validated_frameshift_count"), 0) or 0
        frame_mod = _as_int(r.get("validated_frame_offset_mod3"), 0) or 0
        macse_fs = _as_int(a.get("macse_frameshift_markers"), 0) or 0
        macse_stop = _as_int(a.get("macse_internal_stop_markers"), 0) or 0
        e2_count = _as_int(r.get("e2_supported_event_count"), 0) or 0
        e2_disruptive = _as_int(r.get("e2_supported_disruptive_event_count"), 0) or 0
        e3_loss_count = _as_int(r.get("e3_validated_loss_event_count"), 0) or 0
        e3_shared_count = _as_int(r.get("e3_shared_loss_event_count"), 0) or 0
        events = rr0.get("events", []) or []
        e4_loss_count = sum(1 for e in events if str(e.get("event_evidence_level", "")) == "E4_REPLICATED" and truthy(e.get("loss_support_event")) and truthy(e.get("replication_independence_verified")))
        rf = rr0.get("toga_reading_frame", {}) or {}
        rf_hint = str(rf.get("class_hint", "NOT_TESTED"))
        rf_intact = _as_float(rf.get("intact_reading_frame_fraction"), float("nan"))
        rf_sense = _as_float(rf.get("sense_codon_fraction"), float("nan"))
        rf_gims = _as_int(rf.get("combined_gim_signal_count"), 0) or 0
        rf_gim_exons = _as_int(rf.get("central_gim_exon_count"), 0) or 0
        rf_multi_exon_loss = truthy(rf.get("multi_exon_loss_criterion", False))
        toga_direct_loss = rf_hint in {"L_MULTI_EXON_GIM", "L_EXTENSIVE_DELETION"}
        toga_uncertain_loss = rf_hint == "UL"
        cesar = rr0.get("cesar2", {}) or {}
        cesar_status = str(cesar.get("status", "NOT_RUN"))
        cesar_exon_evidence_status = str(cesar.get("exon_evidence_status", "CESAR2_EXON_EVIDENCE_UNAVAILABLE"))
        cesar_fs_exons = _as_int(cesar.get("frameshift_exon_count"), 0) or 0
        cesar_stop_exons = _as_int(cesar.get("internal_stop_exon_count"), 0) or 0
        cesar_all_intact = truthy(cesar.get("all_parsed_exons_intact", False))
        wide = rr0.get("wide_locus_synteny", {}) or {}
        wide_status = str(wide.get("status", "NOT_TESTED"))
        wide_score = _as_float(wide.get("wide_synteny_score"), float("nan"))
        wide_supported = truthy(wide.get("wide_synteny_supported", False))
        wide_strong = truthy(wide.get("wide_synteny_strong", False))
        mr = rr0.get("multireference_projection", {}) or {}
        mr_consensus = str(mr.get("consensus", "NOT_TESTED"))
        mr_informative = _as_int(mr.get("informative_projection_count"), 0) or 0
        mr_locus_fraction = _as_float(mr.get("same_primary_locus_fraction"), float("nan"))
        mr_intact_fraction = _as_float(mr.get("intact_fraction"), float("nan"))
        iso = rr0.get("isoform_evidence", {}) or {}
        iso_state = str(iso.get("isoform_state", "NOT_TESTED"))
        iso_intact_count = _as_int(iso.get("intact_transcript_count"), 0) or 0
        iso_clean_count = _as_int(iso.get("clean_intact_transcript_count"), 0) or 0
        copy = rr0.get("copy_audit", {}) or {}
        processed_only_alt = truthy(copy.get("processed_only_alternative_intact", False))
        copy_conflict = truthy(copy.get("copy_conflict", False))
        fam = rr0.get("gene_family_orthology", {}) or {}
        family_selected_support = truthy(fam.get("gene_family_selected_support", False))
        family_conflict = truthy(fam.get("gene_family_conflict", False))
        family_selected_identity = _as_float(fam.get("selected_family_identity"), float("nan"))
        local_family_exact = truthy(fam.get("local_family_exact_gene_match", False))
        local_family_hard_conflict = truthy(fam.get("local_family_hard_conflict", False))
        family_conflict = bool(family_conflict or local_family_hard_conflict)
        confs = rr0.get("confidence_scores", {}) or {}
        orthology_score = _as_float(confs.get("orthology_confidence_score"), float("nan"))
        orthology_score_level = str(confs.get("orthology_confidence", "UNAVAILABLE"))
        loss_evidence_score = _as_float(confs.get("loss_evidence_score"), float("nan"))
        intact_evidence_score = _as_float(confs.get("intact_evidence_score"), float("nan"))

        mp = rr0.get("miniprot", {}) or {}; mp_ok = str(mp.get("status", "")) == "OK"
        mp_locus = truthy(mp.get("selected_locus_supported", False))
        mp_raw_conflict = truthy(mp.get("orthology_conflict", False))
        mp_raw_ambiguous = truthy(mp.get("orthology_ambiguous", False))
        copy_resolves_alt = bool(processed_only_alt and not mp_raw_conflict)
        # A generic extra-copy warning is not a hard conflict when local annotation places the
        # selected candidate on the exact requested gene and no alternative candidate maps to that
        # exact gene.  This is critical in tandem gene families such as ADH.
        effective_copy_conflict = bool(copy_conflict and not (local_family_exact and not family_conflict))
        mp_amb = bool(mp_raw_conflict or (mp_raw_ambiguous and not copy_resolves_alt and not local_family_exact) or effective_copy_conflict or family_conflict)
        mp_fs = _as_int(mp.get("frameshift_count"), 0) or 0; mp_stop = _as_int(mp.get("stop_codon_count"), 0) or 0
        mp_ident = _as_float(mp.get("protein_identity"), float("nan")); mp_cov = _as_float(mp.get("protein_coverage"), float("nan"))
        mp_clean = bool(mp_ok and mp_locus and not mp_amb and mp_fs == 0 and mp_stop == 0)

        orth_conf = truthy(r.get("orthology_conflict", False)) or "ORTHOLOGY_CONFLICT" in str(r.get("state_reason", "")).upper() or mp_amb or mr_consensus == "ORTHOLOGY_CONFLICT" or family_conflict
        cands = rr0.get("locus_candidates", []) or []; locus_score_ratio = float("nan"); near_tie_locus = False
        if len(cands) >= 2:
            s1 = _as_float(cands[0].get("score"), float("nan")); s2 = _as_float(cands[1].get("score"), float("nan"))
            if math.isfinite(s1) and s1 > 0 and math.isfinite(s2):
                locus_score_ratio = s2 / s1; c1, c2 = cands[0], cands[1]
                separated = str(c1.get("contig")) != str(c2.get("contig")) or int(c1.get("end",0) or 0) < int(c2.get("start",0) or 0) or int(c2.get("end",0) or 0) < int(c1.get("start",0) or 0)
                near_tie_locus = bool(locus_score_ratio >= 0.90 and separated)
        orth_conf = orth_conf or near_tie_locus

        ann_conf = "ANNOTATION_CONFLICT" in str(r.get("state_reason", "")).upper()
        ann_intact = truthy(r.get("annotation_intact", False)); ann_conc = str(r.get("annotation_locus_concordance", "")); ann_ident = _as_float(r.get("annotation_locus_identity"), float("nan"))
        ann_can_veto = truthy(r.get("annotation_can_veto_loss", False))
        ann_exc_class = str(r.get("annotation_exception_class", "NO_ANNOTATION"))
        ann_exc_details = str(r.get("annotation_exception_details", "") or "")
        strong_ann_intact = bool(ann_intact and ann_can_veto and ann_conc == "CONCORDANT" and (not math.isfinite(ann_ident) or ann_ident >= 0.90) and callable_frac >= 0.90)
        # Exception-rescued/partial annotations can still support locus identity and a probable
        # intact model, but they are never hard vetoes against independently validated lesions.
        weak_ann_intact = bool(ann_intact and ann_conc.startswith("CONCORDANT") and not strong_ann_intact)
        outgroup_single_lesion_conflict = bool(
            is_outgroup and (
                truthy(rr0.get("gene_level_outgroup_single_lesion_conflict", False)) or
                "OUTGROUP_SINGLE_REPLICATED_LESION" in structural_reason.upper()
            )
        )
        structural_conflict_veto = bool(
            structural == "UNKNOWN" and any(tag in structural_reason.upper() for tag in (
                "OUTGROUP_SINGLE_REPLICATED_LESION",
                "HIGH_CONFIDENCE_ANNOTATION_CONFLICT",
                "ANNOTATION_CONFLICT",
            ))
        )
        compensated_event_count = sum(1 for e in events if truthy(e.get("compensating_indel_cluster")))
        gene_level_veto_count = sum(1 for e in events if truthy(e.get("gene_level_loss_veto")))

        # Joint-evidence intact rescue (introduced in v3.16). A single arbitrary identity cutoff should not turn an
        # otherwise pristine land-mammal ortholog into UNKNOWN. This route requires multiple
        # independent positive signals and zero supported disruptive evidence. It is deliberately
        # restricted to non-cetacean references so it cannot erase a robust ancestral cetacean loss.
        joint_intact_rescue = bool(
            (not is_cetacean) and structural == "INTACT" and ann_intact and ann_can_veto and
            ann_conc.startswith("CONCORDANT") and (not math.isfinite(ann_ident) or ann_ident >= 0.85) and
            callable_frac >= 0.95 and usable_frac >= 0.95 and macse_fs == 0 and macse_stop == 0 and
            e2_disruptive == 0 and e3_loss_count == 0 and not orth_conf
        )

        # v3.17 orthology rescue combines protein-to-genome placement, within-gene exon order,
        # and a broad neighboring-gene synteny window.  A discordant NCBI transcript no longer
        # forces PG when the selected locus is independently supported by all three channels.
        chain = rr0.get("gene_chain_synteny", {}) or {}
        chain_score = _as_float(chain.get("gene_chain_synteny_score"), float("nan"))
        chain_supported = truthy(chain.get("gene_chain_synteny_supported", False))
        alternative_intact = truthy(mp.get("alternative_intact_locus_model", False)) and not copy_resolves_alt
        annotation_only_orth_conflict = bool(
            "ORTHOLOGY_CONFLICT" in structural_reason.upper() and not mp_amb and
            not truthy(mp.get("orthology_conflict", False))
        )
        synteny_requirement_met = bool(
            wide_supported or
            (wide_status in {"NOT_TESTED", "GFF_UNAVAILABLE", "ERROR"} and family_selected_support and mr_informative >= 3 and math.isfinite(mr_locus_fraction) and mr_locus_fraction >= 0.67)
        )
        orthology_rescued = bool(
            annotation_only_orth_conflict and mp_locus and chain_supported and synteny_requirement_met and
            (not math.isfinite(chain_score) or chain_score >= 0.70) and not alternative_intact and
            (wide_supported or e3_loss_count >= 1)
        )
        # A strong wide-synteny match can also clear a weak de-novo-vs-annotation disagreement
        # if miniprot independently supports the same locus and there is no near-tie competitor.
        if (not orthology_rescued) and orth_conf and mp_locus and chain_supported and wide_strong and not alternative_intact and not near_tie_locus:
            orthology_rescued = True
        # v3.20 evidence-score rescue: an annotation-vs-de-novo disagreement may be cleared when
        # several independent orthology channels converge. A genuine alternative-copy/family
        # conflict is never cleared by the aggregate score.
        score_rescue = bool(
            orth_conf and math.isfinite(orthology_score) and orthology_score >= float(orthology_rescue_threshold) and
            not effective_copy_conflict and not family_conflict and mr_consensus != "ORTHOLOGY_CONFLICT" and
            not near_tie_locus and (family_selected_support or wide_strong or (mr_informative >= 3 and math.isfinite(mr_locus_fraction) and mr_locus_fraction >= 0.67))
        )
        # Multi-reference projections become authoritative for *locus identity* when at least three
        # independent references converge on the same locus and either local family placement,
        # exon-chain coherence or broad synteny supports that locus. This does not validate a loss
        # lesion by itself; it only removes a weak annotation/miniprot ambiguity.
        mr_authoritative_rescue = bool(
            orth_conf and mr_consensus in {"INTACT_CONSENSUS","DISRUPTED_CONSENSUS","MIXED"} and
            mr_informative >= 3 and math.isfinite(mr_locus_fraction) and mr_locus_fraction >= 0.67 and
            not family_conflict and not effective_copy_conflict and
            (family_selected_support or chain_supported or wide_supported)
        )
        if score_rescue or mr_authoritative_rescue:
            orthology_rescued = True
        if orthology_rescued:
            orth_conf = False

        cls = "N"; reason = "insufficient data"; supplementary = "UNKNOWN"
        if orth_conf:
            cls = "PG"; reason = "orthology/paralog locus conflict; gene status cannot be interpreted safely"
        elif callable_frac < 0.50 or usable_frac < 0.50:
            cls = "M"; reason = ">50% of the coding sequence is unavailable/unusable"
        elif toga_direct_loss:
            if structural_conflict_veto or strong_ann_intact:
                cls = "UL"; supplementary = "CONFLICT"
                reason = (
                    "TOGA-style central-CDS damage satisfies a direct loss criterion, but a surviving high-confidence "
                    "coding model/structural conflict prevents a hard loss call until reads/transcripts or another "
                    "independent lesion resolve the discrepancy"
                )
            else:
                cls = "L"
                reason = (
                    f"clear loss by TOGA-style transcript damage: class={rf_hint}; combined central GIM signals={rf_gims} "
                    f"across {rf_gim_exons} coding exon(s); estimated intact reading-frame fraction={rf_intact:.3f}; "
                    f"sense-codon fraction={rf_sense:.3f}"
                )
                if cesar_fs_exons:
                    reason += f"; CESAR2 independently reports frameshifting structure in {cesar_fs_exons} exon(s)"
                if wide_supported:
                    reason += "; broad neighboring-gene synteny supports the selected orthologous locus"
        elif e3_loss_count >= 1:
            # Do not let the downstream integrity layer undo a conservative structural conflict.
            # A single E4 lesion in a terrestrial/hippo outgroup can still be a real genomic allele,
            # but if a complete concordant coding model survives it remains a biological conflict
            # until reads/transcripts or a second disabling lesion resolve the discrepancy.
            if structural_conflict_veto:
                cls = "UL"; supplementary = "CONFLICT"
                if outgroup_single_lesion_conflict:
                    reason = (
                        "genomic-vs-annotation conflict: one independently replicated disabling lesion is present in a "
                        "terrestrial/hippo species, but the otherwise complete concordant coding model prevents a hard loss call; "
                        "require raw-read/transcript confirmation or a second independent disabling lesion"
                    )
                else:
                    reason = (
                        "structural conflict preserved: validated lesion evidence conflicts with an intact annotation/gene model; "
                        "the integrity layer cannot re-promote this species to CLEAR_LOSS until independent evidence resolves the conflict"
                    )
            elif strong_ann_intact and e4_loss_count == 0 and e3_loss_count < 2:
                cls = "UL"; supplementary = "CONFLICT"
                reason = "validated genomic lesion conflicts with a high-confidence intact annotation; independent replication or a second validated lesion is required"
            else:
                cls = "L"
                if orthology_rescued:
                    reason = "clear loss: annotation-only orthology conflict is rescued by a coherent miniprot-supported exon chain at the selected locus, and a validated disabling lesion remains at that orthologous locus"
                elif ann_intact and (not ann_can_veto) and e3_shared_count >= 1:
                    reason = f"clear loss: shared validated genomic lesion(s) override an NCBI {ann_exc_class} product model that is explicitly not a hard intact veto"
                elif weak_ann_intact and e3_shared_count >= 1:
                    reason = "clear loss: a locally validated lesion is shared coherently with other loss lineages; weak/divergent annotation is insufficient to veto the genomic event"
                elif e4_loss_count >= 1:
                    reason = "clear loss: disabling lesion is independently replicated in a genuinely distinct assembly/read source"
                elif e3_loss_count >= 2:
                    reason = "clear loss: multiple independent validated disabling lesions agree"
                else:
                    reason = "clear loss: validated gene-disrupting lesion remains supported after gene-aware and multi-species MSA QC"
        elif strong_ann_intact:
            # E2 means supported candidate, not validated inactivation. A clean, locus-concordant
            # protein-coding model plus >=90% recovery outranks E2 candidates, especially short
            # compensated indel clusters. This prevents pig-like -1/+1 gap placement from creating UL.
            cls = "I"
            reason = "high-confidence intact coding annotation at a concordant locus, >=90% coding recovery, and no validated inactivating lesion"
            if e2_disruptive >= 1 or compensated_event_count:
                reason += f"; {e2_disruptive} residual E2 disruptive candidate(s) and {compensated_event_count} compensated-indel event(s) are retained for audit but do not override the intact model"
        elif joint_intact_rescue:
            cls = "I"
            reason = (
                "joint-evidence intact rescue: complete callable/gene-aware CDS, clean protein-coding annotation, "
                f"concordant orthologous locus (identity={ann_ident:.3f}), intact structural state, zero MACSE frame/stop "
                "markers, and no E2/E3 disabling evidence jointly outweigh the marginal annotation-identity cutoff"
            )
        elif mr_consensus == "INTACT_CONSENSUS" and mr_informative >= 3 and callable_frac >= 0.90 and e3_loss_count == 0 and not orth_conf:
            if (not is_cetacean) or iso_clean_count > 0:
                cls = "I"
                reason = f"multi-reference intact consensus: {mr_informative} independent reference projections converge on the selected locus with intact fraction={mr_intact_fraction:.3f}; no validated disabling lesion remains"
                if iso_intact_count > 0:
                    reason += f"; {iso_intact_count} intact annotated isoform(s) independently support an intact gene"
            else:
                cls = "PI"
                reason = f"partially intact: {mr_informative} independent reference projections support an intact selected locus, but cetacean ancestral-loss evidence is kept separate from direct intactness"
        elif cesar_all_intact and callable_frac >= 0.90 and usable_frac >= 0.90 and e3_loss_count == 0 and not orth_conf:
            if not is_cetacean:
                cls = "I"
                reason = "high-confidence intact ortholog: CESAR2 reconstructs all parsed coding exons without frameshift/internal stop, coding recovery is high, and no validated disabling lesion remains"
                if wide_supported:
                    reason += "; broad neighboring-gene synteny independently supports the locus"
            else:
                cls = "PI"
                reason = "partially intact direct projection: CESAR2 reconstructs the recovered coding exons cleanly and no validated lesion remains, but cetacean ancestral-loss evidence is evaluated separately"
        elif toga_uncertain_loss:
            cls = "UL"; supplementary = "PROBABLY_LOST"
            reason = (
                f"uncertain loss by TOGA-style central-CDS review: combined GIM signals={rf_gims} across {rf_gim_exons} exon(s), "
                f"intact reading-frame fraction={rf_intact:.3f}, sense-codon fraction={rf_sense:.3f}; evidence does not satisfy the multi-exon/extensive-damage LOST criterion"
            )
        elif e2_disruptive >= 1:
            cls = "UL"; supplementary = "PROBABLY_LOST"; reason = "probable loss: at least one supported disruptive lesion remains, but exact genomic validation is not strong enough for CLEAR_LOSS"
        elif ann_conf and strong_ann_intact:
            cls = "UL"; supplementary = "CONFLICT"; reason = "uncertain loss: projected lesion evidence conflicts with a high-confidence intact coding annotation"
        elif macse_stop >= 1 or macse_fs >= 1:
            if mp_clean and e2_disruptive == 0 and e3_loss_count == 0:
                if (not is_cetacean) and callable_frac >= 0.90 and usable_frac >= 0.90 and (not math.isfinite(mp_cov) or mp_cov >= 0.90):
                    cls = "I"; reason = "high-confidence intact non-cetacean ortholog: MACSE-only FS/stop markers are not reproduced by miniprot or supported genomic lesions"
                else:
                    cls = "PI"; reason = "partially intact: MACSE FS/stop markers are not reproduced by miniprot or supported genomic lesions and are treated as likely alignment noise"
            else:
                cls = "UL"; reason = "uncertain loss: MACSE indicates a frame/stop anomaly that is not yet resolved by exact genomic evidence"
        elif weak_ann_intact:
            cls = "PI"; reason = "partially intact: coding annotation is compatible with the locus, but sequence recovery/concordance is not strong enough to act as a hard ancestral-state veto"
        elif (not is_cetacean) and callable_frac >= 0.95 and usable_frac >= 0.95 and mp_clean and e2_disruptive == 0:
            cls = "I"; reason = "high-confidence intact non-cetacean gene model: near-complete coding recovery, clean miniprot model, and no supported disruptive lesion"
        elif callable_frac >= 0.95 and usable_frac >= 0.95 and mp_clean and e2_disruptive == 0:
            cls = "PI"; reason = "partially intact: near-complete coding recovery and clean miniprot model, but no strong intact annotation is available"
        elif callable_frac >= 0.60 and usable_frac >= 0.60:
            cls = "PI"; reason = "partially intact: substantial coding sequence recovered without validated inactivating lesion"
        else:
            cls = "PM"; reason = "partial/missing coding projection; loss cannot be inferred"

        if score_rescue and cls != "PG":
            reason += f"; orthology conflict rescued by convergent v3.20 evidence score={orthology_score:.3f} ({orthology_score_level})"
        class_name = {"I":"INTACT", "PI":"PARTIALLY_INTACT", "UL":"UNCERTAIN_LOSS", "L":"CLEAR_LOSS", "M":"MISSING", "PM":"PARTIAL_MISSING", "PG":"PARALOG_ORTHOLOGY_UNRESOLVED", "N":"NO_DATA"}[cls]
        if supplementary == "UNKNOWN": supplementary = "INTACT" if cls == "I" else "PROBABLY_INTACT" if cls == "PI" else "LOST" if cls == "L" else "UNKNOWN"
        reference_eligible_intact = bool(
            cls == "I" and (not is_cetacean) and e2_disruptive == 0 and e3_loss_count == 0 and
            (strong_ann_intact or joint_intact_rescue or cesar_all_intact or mr_consensus == "INTACT_CONSENSUS" or
             (mp_clean and callable_frac >= 0.95 and usable_frac >= 0.95)) and
            (not wide_strong or wide_supported)
        )
        rows.append({
            "species_key":sp,"structural_gene_state":structural,"toga_like_class":cls,"toga_like_class_name":class_name,"integrity_supplementary_state":supplementary,"integrity_reason":reason,
            "callable_exon_fraction":callable_frac,"macse_usable_codon_fraction":usable_frac,"macse_usable_codons":_as_int(a.get("usable_codons"), 0) or 0,"macse_frameshift_markers":macse_fs,"macse_internal_stop_markers":macse_stop,
            "pairwise_nt_identity_to_anchor":_as_float(a.get("pairwise_nt_identity_to_anchor"), float("nan")),"annotation_intact":ann_intact,"annotation_locus_concordance":ann_conc,"annotation_locus_identity":ann_ident,
            "annotation_can_veto_loss":ann_can_veto,"annotation_exception_class":ann_exc_class,"annotation_exception_details":ann_exc_details,
            "strong_annotation_intact":strong_ann_intact,"weak_annotation_intact":weak_ann_intact,"orthology_conflict":orth_conf,"annotation_conflict":ann_conf,"near_tie_locus_candidates":near_tie_locus,"second_to_first_locus_score_ratio":locus_score_ratio,
            "outgroup_single_replicated_lesion_conflict":outgroup_single_lesion_conflict,"structural_conflict_veto":structural_conflict_veto,"compensating_indel_event_count":compensated_event_count,"gene_level_loss_veto_event_count":gene_level_veto_count,
            "joint_intact_rescue":joint_intact_rescue,"orthology_rescued":orthology_rescued,"gene_chain_synteny_score":chain_score,"gene_chain_synteny_supported":chain_supported,
            "wide_synteny_status":wide_status,"wide_synteny_score":wide_score,"wide_synteny_supported":wide_supported,"wide_synteny_strong":wide_strong,
            "multireference_projection_consensus":mr_consensus,"multireference_projection_informative_count":mr_informative,"multireference_projection_same_locus_fraction":mr_locus_fraction,"multireference_projection_intact_fraction":mr_intact_fraction,
            "isoform_state":iso_state,"isoform_intact_transcript_count":iso_intact_count,"isoform_clean_intact_transcript_count":iso_clean_count,
            "copy_processed_only_alternative_intact":processed_only_alt,"copy_conflict":copy_conflict,"effective_copy_conflict":effective_copy_conflict,
            "local_family_exact_gene_match":local_family_exact,"local_family_hard_conflict":local_family_hard_conflict,"multireference_authoritative_rescue":mr_authoritative_rescue,
            "gene_family_selected_support":family_selected_support,"gene_family_conflict":family_conflict,"gene_family_selected_identity":family_selected_identity,
            "orthology_confidence_score":orthology_score,"orthology_confidence":orthology_score_level,"orthology_score_rescue":score_rescue,
            "loss_evidence_score":loss_evidence_score,"intact_evidence_score":intact_evidence_score,
            "cesar2_status":cesar_status,"cesar2_exon_evidence_status":cesar_exon_evidence_status,"cesar2_frameshift_exon_count":cesar_fs_exons,"cesar2_internal_stop_exon_count":cesar_stop_exons,"cesar2_all_parsed_exons_intact":cesar_all_intact,
            "toga_reading_frame_class_hint":rf_hint,"toga_combined_gim_signal_count":rf_gims,"toga_central_gim_exon_count":rf_gim_exons,
            "toga_intact_reading_frame_fraction":rf_intact,"toga_sense_codon_fraction":rf_sense,"toga_multi_exon_loss_criterion":rf_multi_exon_loss,
            "direct_validated_disruptions":direct,"locally_validated_frameshifts":localfs,"validated_frame_offset_mod3":frame_mod,"e2_supported_event_count":e2_count,"e2_supported_disruptive_event_count":e2_disruptive,
            "e3_validated_loss_event_count":e3_loss_count,"e3_shared_loss_event_count":e3_shared_count,"e4_replicated_loss_event_count":e4_loss_count,
            "miniprot_status":mp.get("status", "NOT_RUN"),"miniprot_selected_locus_supported":mp_locus,"miniprot_orthology_ambiguous":mp_amb,"miniprot_frameshift_count":mp_fs,"miniprot_stop_codon_count":mp_stop,"miniprot_protein_identity":mp_ident,"miniprot_protein_coverage":mp_cov,
            "reference_eligible_intact":reference_eligible_intact,"schema":INTEGRITY_SCHEMA_VERSION,
        })
    df = pd.DataFrame(rows); df.to_csv(tables / "toga_like_gene_integrity.tsv", sep="\t", index=False); return df

def build_consensus_inference_states(structural_states: pd.DataFrame, integrity_df: pd.DataFrame,
                                     outdir: Optional[Path] = None) -> pd.DataFrame:
    """Build the formal tip states used for ancestry from structural + MACSE/TOGA-like evidence.

    Only CLEAR_LOSS (L) is a hard LOST state. Only a high-confidence INTACT (I) is a hard
    intact veto. PI/UL/PG/M/PM/N are deliberately UNKNOWN for ancestral reconstruction.
    The original structural state is retained in audit columns.
    """
    if structural_states is None or structural_states.empty:
        return pd.DataFrame()
    imap = integrity_df.set_index("species_key", drop=False).to_dict(orient="index") if integrity_df is not None and not integrity_df.empty else {}
    rows=[]
    for _, r in structural_states.iterrows():
        rr=r.to_dict(); sp=str(r.get("species_key","")); ir=imap.get(sp,{})
        structural=str(r.get("gene_state","UNKNOWN")); cls=str(ir.get("toga_like_class","N"))
        consensus="UNKNOWN"; reason="No gene-aware integrity classification available; conservative UNKNOWN."
        if not ir:
            if structural == "LOST":
                consensus="LOST"; reason="Gene-aware integrity unavailable; retaining independently validated structural LOST state."
            else:
                consensus="UNKNOWN"; reason="Gene-aware integrity unavailable; structural non-loss state is not allowed to become a hard intact ancestral veto."
        elif cls == "L":
            consensus="LOST"; reason="TOGA-like CLEAR_LOSS: independently validated structural lesion remains supported after MACSE gene-aware QC."
        elif cls == "I":
            consensus="INTACT"; reason="TOGA-like high-confidence INTACT: strong annotation/locus concordance plus >=90% gene-aware coding recovery and no validated lesion."
        elif cls in {"PI","UL","PG","M","PM","N"}:
            consensus="UNKNOWN"; reason=f"TOGA-like {cls} is not permitted to act as a hard ancestral-state veto or hard loss call."
        rr["structural_gene_state"]=structural
        rr["structural_state_reason"]=str(r.get("state_reason",""))
        rr["gene_state"]=consensus
        rr["state_reason"]=reason
        rr["consensus_inference_state"]=consensus
        rr["consensus_state_reason"]=reason
        rr["toga_like_class"]=cls
        rr["toga_like_class_name"]=ir.get("toga_like_class_name","")
        rr["integrity_reason"]=ir.get("integrity_reason","")
        rr["macse_usable_codons"]=ir.get("macse_usable_codons",float("nan"))
        rr["macse_frameshift_markers"]=ir.get("macse_frameshift_markers",float("nan"))
        rr["macse_internal_stop_markers"]=ir.get("macse_internal_stop_markers",float("nan"))
        rr["annotation_can_veto_loss"]=ir.get("annotation_can_veto_loss", rr.get("annotation_can_veto_loss", False))
        rr["annotation_exception_class"]=ir.get("annotation_exception_class", rr.get("annotation_exception_class", "NO_ANNOTATION"))
        rr["annotation_exception_details"]=ir.get("annotation_exception_details", rr.get("annotation_exception_details", ""))
        rr["reference_eligible_intact"]=ir.get("reference_eligible_intact", False)
        rows.append(rr)
    df=pd.DataFrame(rows)
    if outdir is not None:
        t=outdir/"tables"; t.mkdir(parents=True,exist_ok=True)
        df.to_csv(t/"primary_consensus_inference_state.tsv",sep="\t",index=False)
    return df


def build_phylogeny_refined_species_states(primary_states: pd.DataFrame, integrity_df: pd.DataFrame,
                                           origins: pd.DataFrame, outdir: Path,
                                           min_direct_lost_tips: int = 3,
                                           min_child_lineages: int = 2) -> pd.DataFrame:
    """Integrated final biological state after direct evidence and irreversible ancestry are fixed.

    The integrated-state layer keeps the *direct* hard state separate from the final biological call.
    A robust ancestral loss may therefore yield a final LOST call for an orthology-resolved
    descendant whose direct species evidence is UNKNOWN. This is not circular: the ancestral
    transition must already be supported by multiple hard LOST tips in independent child lineages,
    with no hard INTACT descendant and at least one intact outside anchor.

    Conversely, a genuine annotation/genome conflict remains CONFLICT and an unresolved orthology
    problem remains UNKNOWN. The final table records provenance and confidence so inherited loss is
    never mistaken for a directly observed lesion in that species.
    """
    if primary_states is None or primary_states.empty:
        return pd.DataFrame()
    imap = integrity_df.set_index("species_key", drop=False).to_dict(orient="index") if integrity_df is not None and not integrity_df.empty else {}
    inherited_from = defaultdict(list)
    if origins is not None and not origins.empty:
        for _, o in origins.iterrows():
            if not truthy(o.get("formal_transition_supported", True)) or str(o.get("transition_type", "LOSS")) != "LOSS":
                continue
            tid = str(o.get("transition_id", "")); branch = f"{o.get('parent_node','')}->{o.get('child_node','')}"
            lost_n = _as_int(o.get("lost_descendants"), 0) or 0
            intact_n = _as_int(o.get("intact_descendants"), 0) or 0
            child_support = _as_int(o.get("direct_child_lineages_with_loss"), 0) or 0
            outside_intact = _as_int(o.get("outside_intact_anchor_count"), 0) or 0
            scope = str(o.get("scope", ""))
            # Strong enough to propagate a confident biological state: multiple direct losses,
            # support in at least two child lineages, no hard intact descendant, and an external
            # intact anchor. For CETACEAN stem calls, >=3 direct LOST tips prevents a two-tip fluke.
            robust = bool(
                intact_n == 0 and child_support >= int(min_child_lineages) and outside_intact >= 1 and
                lost_n >= (int(min_direct_lost_tips) if scope == "CETACEAN" else 2)
            )
            for sp in str(o.get("descendant_species", "") or "").split(";"):
                sp = sp.strip()
                if sp:
                    inherited_from[sp].append({
                        "transition_id": tid, "branch": branch, "robust": robust,
                        "lost_descendants": lost_n, "direct_child_lineages_with_loss": child_support,
                        "outside_intact_anchor_count": outside_intact, "scope": scope,
                    })
    rows=[]
    for _, r in primary_states.iterrows():
        rr=r.to_dict(); sp=str(r.get("species_key", "")); hard=str(r.get("gene_state", "UNKNOWN")); ir=imap.get(sp,{})
        cls=str(ir.get("toga_like_class", "N")); supp=str(ir.get("integrity_supplementary_state", "UNKNOWN"))
        refined=hard; provenance="DIRECT_HARD_STATE"; reason=str(r.get("state_reason", "")); confidence="LOW"
        direct_state=hard
        inherited = inherited_from.get(sp, [])
        robust_inherited = [x for x in inherited if x.get("robust")]
        weak_ann = truthy(ir.get("weak_annotation_intact", False))
        strong_ann = truthy(ir.get("strong_annotation_intact", False)) or truthy(ir.get("joint_intact_rescue", False))
        orth_unresolved = bool(cls == "PG" or truthy(ir.get("orthology_conflict", False)))

        if hard == "LOST":
            refined="LOST"; provenance="DIRECT_VALIDATED_LOSS"; confidence="VERY_HIGH"
        elif hard == "INTACT":
            refined="INTACT"; provenance="DIRECT_HIGH_CONFIDENCE_INTACT"; confidence="VERY_HIGH"
        elif supp == "CONFLICT":
            # A direct contradiction outranks phylogenetic propagation until it is resolved.
            refined="CONFLICT"; provenance="GENOMIC_ANNOTATION_CONFLICT"; confidence="UNRESOLVED"
            reason=str(ir.get("integrity_reason", reason))
        elif robust_inherited:
            tags=", ".join(f"{x['transition_id']} {x['branch']}" for x in robust_inherited)
            x=robust_inherited[0]
            if orth_unresolved:
                refined="UNKNOWN"; provenance="ORTHOLOGY_UNRESOLVED_DESPITE_ANCESTRAL_LOSS"; confidence="UNRESOLVED"
                reason=(
                    f"robust ancestral loss ({tags}) predicts loss, but the local orthologous locus is unresolved; "
                    "do not convert a paralog/annotation mismatch into a confident species call"
                )
            elif strong_ann:
                refined="CONFLICT"; provenance="ANCESTRAL_LOSS_VS_STRONG_INTACT_EVIDENCE"; confidence="UNRESOLVED"
                reason=(
                    f"robust ancestral loss ({tags}) conflicts with high-confidence intact evidence in this descendant; "
                    "the ancestral model and the species locus require explicit reconciliation"
                )
            else:
                refined="LOST"; provenance="INHERITED_ROBUST_ANCESTRAL_LOSS"
                confidence="MODERATE" if weak_ann or cls == "PI" else "HIGH"
                reason=(
                    f"high-confidence inherited loss: {tags} is independently supported by {x['lost_descendants']} hard LOST descendant tips "
                    f"across {x['direct_child_lineages_with_loss']} child lineages, with no hard INTACT descendant and "
                    f"{x['outside_intact_anchor_count']} intact outside anchor(s). Direct evidence in {sp} remains {hard}; "
                    "the final LOST state is phylogenetic rather than a claim of a species-specific validated lesion"
                )
        elif inherited:
            tags=", ".join(f"{x['transition_id']} {x['branch']}" for x in inherited)
            refined="PROBABLY_LOST"; provenance="INHERITED_ANCESTRAL_LOSS"; confidence="MODERATE"
            reason=f"species descends from supported loss origin(s) ({tags}), but the origin does not meet the stricter robust-propagation gate"
        elif supp == "PROBABLY_LOST":
            refined="PROBABLY_LOST"; provenance="SUPPORTED_DISRUPTIVE_EVIDENCE"; confidence="MODERATE"; reason=str(ir.get("integrity_reason", reason))
        elif supp == "PROBABLY_INTACT" or cls == "PI":
            refined="PROBABLY_INTACT"; provenance="PARTIAL_INTACT_EVIDENCE"; confidence="MODERATE"; reason=str(ir.get("integrity_reason", reason))
        else:
            refined="UNKNOWN"; provenance="UNRESOLVED"; confidence="LOW"

        rr["direct_evidence_state"]=direct_state
        rr["hard_inference_state"]=hard
        rr["phylogeny_refined_state"]=refined
        rr["phylogeny_refined_provenance"]=provenance
        rr["phylogeny_refined_confidence"]=confidence
        rr["phylogeny_refined_reason"]=reason
        rr["inherited_loss_origins"]=";".join(x["transition_id"] for x in inherited)
        rr["inherited_loss_branches"]=";".join(x["branch"] for x in inherited)
        rr["robust_inherited_loss_origin_count"]=len(robust_inherited)
        rows.append(rr)
    df=pd.DataFrame(rows); t=outdir/"tables"; t.mkdir(parents=True,exist_ok=True)
    df.to_csv(t/"phylogeny_refined_species_state.tsv",sep="\t",index=False)
    final_cols=[c for c in ["species_key","panel_role","panel_suborder","direct_evidence_state","hard_inference_state","phylogeny_refined_state","phylogeny_refined_confidence","phylogeny_refined_provenance","phylogeny_refined_reason","inherited_loss_origins","inherited_loss_branches","robust_inherited_loss_origin_count"] if c in df.columns]
    df[final_cols].to_csv(t/"final_species_gene_state.tsv",sep="\t",index=False)
    return df


def _v37_clade_state_counts(cl, state_map: Dict[str,str]) -> Dict[str,Any]:
    tips=[str(t.name) for t in cl.get_terminals()]
    vals=[state_map.get(x,"UNKNOWN") for x in tips]
    return {
        "descendants":tips,
        "total":len(tips),
        "lost":sum(x=="LOST" for x in vals),
        "intact":sum(x=="INTACT" for x in vals),
        "unknown":sum(x not in {"LOST","INTACT"} for x in vals),
    }


def _v37_irreversible_origin_table(states_df: pd.DataFrame, tree_path: Path,
                                    outdir: Optional[Path] = None) -> pd.DataFrame:
    """Irreversible/Dollo-like loss-origin reconstruction for formal gene-loss inference.

    Root/background is functional. Losses may occur once or independently multiple times, but
    automatic LOST->INTACT regain is forbidden. An internal loss is supported when: (i) there
    are no hard-INTACT descendants, (ii) >=2 LOST descendants, (iii) LOST evidence occurs in
    >=2 direct child lineages, and (iv) >=1 hard-INTACT species exists outside the clade.
    UNKNOWN descendants are allowed and do not veto an otherwise coherent ancestral loss.
    """
    if states_df is None or states_df.empty or not tree_path.exists():
        return pd.DataFrame()
    tree=Phylo.read(str(tree_path),"newick")
    state_map={str(r.get("species_key","")):str(r.get("gene_state","UNKNOWN")) for _,r in states_df.iterrows()}
    parents,depth=assign_parents(tree)
    overrides=_v32_load_age_overrides(outdir) if outdir else {}
    all_intact={sp for sp,st in state_map.items() if st=="INTACT"}
    internal_candidates=[]
    clade_info={}
    for cl in tree.find_clades(order="postorder"):
        info=_v37_clade_state_counts(cl,state_map); clade_info[id(cl)]=info
        if cl.is_terminal():
            continue
        child_lost_support=sum(1 for ch in cl.clades if clade_info[id(ch)]["lost"]>=1)
        outside_intact=len(all_intact-set(info["descendants"]))
        supported=bool(info["intact"]==0 and info["lost"]>=2 and child_lost_support>=2 and outside_intact>=1)
        if supported:
            internal_candidates.append((cl,child_lost_support,outside_intact))
    candidate_ids={id(x[0]) for x in internal_candidates}
    # Keep the oldest/maximal supported clades. Descendant candidates are absorbed by an older
    # supported loss because irreversible loss needs no artificial regain events.
    selected=[]
    for cl,child_support,outside_intact in sorted(internal_candidates,key=lambda x:depth[id(x[0])]):
        anc=parents.get(id(cl)); covered=False
        while anc is not None:
            if id(anc) in candidate_ids:
                covered=True; break
            anc=parents.get(id(anc))
        if not covered:
            selected.append((cl,child_support,outside_intact))
    covered_tips=set()
    for cl,_,_ in selected: covered_tips.update(clade_info[id(cl)]["descendants"])
    # Independent terminal losses not contained in a selected ancestral loss remain separate.
    for tip in tree.get_terminals():
        sp=str(tip.name)
        if state_map.get(sp)=="LOST" and sp not in covered_tips:
            selected.append((tip,1,len(all_intact-{sp})))

    rows=[]
    for i,(cl,child_support,outside_intact) in enumerate(selected,1):
        info=clade_info[id(cl)]
        par=parents.get(id(cl)); parent_label=_v32_node_label(par) if par is not None else "ROOT"
        child_label=_v32_node_label(cl)
        older=_v32_age_for_node(parent_label,is_terminal=bool(par and par.is_terminal()),overrides=overrides) if par is not None else None
        younger=_v32_age_for_node(child_label,is_terminal=cl.is_terminal(),overrides=overrides)
        duration=(older-younger) if older is not None and younger is not None else None
        desc_meta=states_df[states_df.species_key.astype(str).isin(info["descendants"])]
        roles=set(desc_meta.panel_role.astype(str)) if "panel_role" in desc_meta else set()
        suborders=set(x for x in desc_meta.get("panel_suborder",pd.Series(dtype=str)).astype(str) if x)
        scope="CETACEAN" if roles and roles <= {"cetacean"} else "OUTGROUP" if "cetacean" not in roles else "MIXED"
        terminal=cl.is_terminal()
        reason=("supported terminal irreversible loss" if terminal else
                f"supported irreversible internal loss: lost={info['lost']}, intact=0, unknown={info['unknown']}, direct_child_lineages_with_loss={child_support}, outside_intact={outside_intact}")
        rows.append({
            "transition_id":f"GL{i:03d}","transition_type":"LOSS","scope":scope,
            "parent_node":parent_label,"child_node":child_label,
            "older_bound_ma":older,"younger_bound_ma":younger,"branch_duration_myr":duration,
            "absolute_bracket_available":bool(duration is not None),
            "descendant_species_count":info["total"],"callable_descendants":info["lost"]+info["intact"],
            "lost_descendants":info["lost"],"intact_descendants":info["intact"],
            "lost_fraction_of_callable_descendants":(info["lost"]/(info["lost"]+info["intact"])) if (info["lost"]+info["intact"]) else float("nan"),
            "formal_transition_supported":True,"transition_support_reason":reason,
            "descendant_callable_fraction":((info["lost"]+info["intact"])/info["total"]) if info["total"] else 0.0,
            "descendant_unknown_count":info["unknown"],"outside_intact_anchor_count":outside_intact,
            "direct_child_lineages_with_loss":child_support,"suborders":";".join(sorted(suborders)),
            "descendant_species":";".join(info["descendants"]),
            "chronology_interpretation":f"Irreversible-loss reconstruction maps the loss to {parent_label} -> {child_label}; no automatic regain events are permitted.",
            "inference_model":"IRREVERSIBLE_DOLLO_LIKE_V3.11",
        })
    df=pd.DataFrame(rows)
    if outdir is not None:
        tdir=outdir/"tables"; tdir.mkdir(parents=True,exist_ok=True)
        df.to_csv(tdir/"gene_loss_origin_branches.tsv",sep="\t",index=False)
        df.to_csv(tdir/"gene_loss_origin_candidates.tsv",sep="\t",index=False)
        df.to_csv(tdir/"phylogenetic_gene_loss_timing.tsv",sep="\t",index=False)
        age_rows=[{"node":k,"age_ma":v,"source":V32_DATED_NODE_SOURCE} for k,v in sorted(V32_DATED_NODE_AGES_MA.items(),key=lambda x:-x[1])]
        if overrides: age_rows += [{"node":k,"age_ma":v,"source":"inputs/node_ages.tsv user override"} for k,v in overrides.items()]
        pd.DataFrame(age_rows).drop_duplicates("node",keep="last").to_csv(tdir/"dated_backbone_nodes.tsv",sep="\t",index=False)
    return df


# v3.12 formal origin table: keep the legacy function name so downstream report/PAML code uses
# irreversible inference automatically. Reversible Fitch is retained only as a diagnostic helper.
def _v32_origin_table(states_df: pd.DataFrame, tree_path: Path, outdir: Optional[Path] = None) -> pd.DataFrame:
    return _v37_irreversible_origin_table(states_df,tree_path,outdir)


def infer_cetacean_stem_gene_loss(states_df: pd.DataFrame, tree_path: Path) -> Dict[str,Any]:
    """Formal v3.12 stem call using adjudicated consensus states and irreversible loss reconstruction."""
    origins=_v37_irreversible_origin_table(states_df,tree_path,outdir=None)
    mys=states_df[states_df.panel_suborder=="Mysticeti"] if "panel_suborder" in states_df else pd.DataFrame()
    odo=states_df[states_df.panel_suborder=="Odontoceti"] if "panel_suborder" in states_df else pd.DataFrame()
    land=states_df[states_df.panel_role.isin(["land","hippo"])] if "panel_role" in states_df else pd.DataFrame()
    hip=states_df[states_df.panel_role=="hippo"] if "panel_role" in states_df else pd.DataFrame()
    cet=states_df[states_df.panel_role=="cetacean"] if "panel_role" in states_df else pd.DataFrame()
    cet_orig=origins[(origins.transition_type=="LOSS")&(origins.scope=="CETACEAN")] if not origins.empty else pd.DataFrame()
    origin_names=list(cet_orig.child_node.astype(str)) if not cet_orig.empty else []
    metrics={
        "mysticeti_lost":int((mys.gene_state=="LOST").sum()) if not mys.empty else 0,
        "mysticeti_intact":int((mys.gene_state=="INTACT").sum()) if not mys.empty else 0,
        "mysticeti_unknown":int((mys.gene_state=="UNKNOWN").sum()) if not mys.empty else 0,
        "mysticeti_callable":int(mys.gene_state.isin(["LOST","INTACT"]).sum()) if not mys.empty else 0,
        "odontoceti_lost":int((odo.gene_state=="LOST").sum()) if not odo.empty else 0,
        "odontoceti_intact":int((odo.gene_state=="INTACT").sum()) if not odo.empty else 0,
        "odontoceti_unknown":int((odo.gene_state=="UNKNOWN").sum()) if not odo.empty else 0,
        "odontoceti_callable":int(odo.gene_state.isin(["LOST","INTACT"]).sum()) if not odo.empty else 0,
        "land_intact":int((land.gene_state=="INTACT").sum()) if not land.empty else 0,
        "land_callable":int(land.gene_state.isin(["LOST","INTACT"]).sum()) if not land.empty else 0,
        "hippo_intact":int((hip.gene_state=="INTACT").sum()) if not hip.empty else 0,
        "hippo_callable":int(hip.gene_state.isin(["LOST","INTACT"]).sum()) if not hip.empty else 0,
        "cetacean_lost":int((cet.gene_state=="LOST").sum()) if not cet.empty else 0,
        "cetacean_intact":int((cet.gene_state=="INTACT").sum()) if not cet.empty else 0,
        "cetacean_unknown":int((cet.gene_state=="UNKNOWN").sum()) if not cet.empty else 0,
        "inferred_origins":" | ".join(origin_names),"inferred_reversions":"",
        "independent_loss_origin_count":int(len(origins)),
        "ambiguous_parsimony_loss_assignment_count":0,
        "independent_cetacean_loss_origin_count":int(len(cet_orig)),
        "independent_cetacean_loss_origins":" | ".join(origin_names),
        "inference_model":"IRREVERSIBLE_DOLLO_LIKE_V3.11",
    }
    stem="Cetacea" in origin_names
    # Explicit incomplete-tip stem rule: UNKNOWN does not veto if there are no hard intact
    # cetaceans, both major suborders contain independently supported losses, and >=3 intact
    # non-cetacean anchors establish the ancestral functional state.
    incomplete_stem=bool(
        not stem and metrics["cetacean_intact"]==0 and metrics["mysticeti_lost"]>=2 and
        metrics["odontoceti_lost"]>=4 and metrics["land_intact"]>=3
    )
    if incomplete_stem:
        stem=True
        metrics["inferred_origins"]="Cetacea" + ((" | "+metrics["inferred_origins"]) if metrics["inferred_origins"] else "")
        metrics["independent_cetacean_loss_origin_count"]=1
        metrics["independent_cetacean_loss_origins"]="Cetacea"
    metrics["cetacean_stem_loss_supported"]=bool(stem)
    if stem and metrics["cetacean_unknown"]>0:
        metrics["loss_scenario"]="SINGLE_CETACEAN_STEM_LOSS_WITH_INCOMPLETE_TIPS"
        metrics["decision"]=("SUPPORTED_WITH_INCOMPLETE_TIPS: irreversible reconstruction supports loss on the stem leading to crown Cetacea; "
                             f"{metrics['cetacean_lost']} cetaceans are clear LOST, {metrics['cetacean_unknown']} remain UNKNOWN, and no cetacean is a hard INTACT veto.")
    elif stem:
        metrics["loss_scenario"]="SINGLE_CETACEAN_STEM_LOSS"
        metrics["decision"]="SUPPORTED: irreversible reconstruction places loss on the stem branch leading to crown Cetacea."
    elif len(cet_orig):
        metrics["loss_scenario"]="MULTIPLE_OR_LATER_CETACEAN_LOSSES"
        metrics["decision"]="NO single cetacean-stem loss; irreversible reconstruction supports later/independent cetacean losses at: "+" | ".join(origin_names)
    else:
        metrics["loss_scenario"]="NO_CONFIDENT_CETACEAN_LOSS"
        metrics["decision"]="No confident cetacean loss origin is reconstructed from consensus PRIMARY states."
    return metrics

def _hyphy_labeled_tree(panel_tree: Path, name_map: Dict[str, str],
                        test_species: Sequence[str], reference_species: Sequence[str],
                        outpath: Path, *, label_internal_test: bool = False,
                        label_internal_reference: bool = False) -> Path:
    """Write a HyPhy tree and optionally label whole internal clades as Test/Reference."""
    tree = Phylo.read(str(panel_tree), "newick")
    keep = set(name_map)
    for tip in list(tree.get_terminals()):
        if str(tip.name) not in keep:
            try: tree.prune(tip)
            except Exception: pass
    test = set(map(str, test_species)); ref = set(map(str, reference_species))

    # Cache descendant original tip names before renaming terminals.
    descendants: Dict[int, set] = {}
    for c in tree.find_clades(order="postorder"):
        if c.is_terminal(): descendants[id(c)] = {str(c.name)}
        else:
            s = set()
            for ch in c.clades: s |= descendants.get(id(ch), set())
            descendants[id(c)] = s

    for c in tree.find_clades(order="preorder"):
        if c.is_terminal():
            original = str(c.name); nm = name_map.get(original)
            if not nm: continue
            if original in test: c.name = nm + "{Test}"
            elif original in ref: c.name = nm + "{Reference}"
            else: c.name = nm
        else:
            desc = descendants.get(id(c), set())
            label = None
            # Internal branch is Test only when every retained descendant belongs to the test set.
            # This labels the stem/internal branches of true clades (e.g. Cetacea, Mysticeti),
            # but does not invent an ancestral loss for scattered terminal LOST species.
            if label_internal_test and len(desc) >= 2 and desc <= test:
                label = "{Test}"
            elif label_internal_reference and len(desc) >= 2 and desc <= ref:
                label = "{Reference}"
            c.name = label
    outpath.parent.mkdir(parents=True, exist_ok=True)
    Phylo.write(tree, str(outpath), "newick")
    return outpath


def _parse_relax_json(path: Path) -> Dict[str, Any]:
    out = {
        "K": float("nan"), "p_value": float("nan"), "LRT": float("nan"),
        "reference_omega": float("nan"), "test_omega": float("nan"), "parse_status": "NO_JSON",
    }
    if not path.exists() or path.stat().st_size == 0: return out
    try: d = json.loads(path.read_text())
    except Exception as e:
        out["parse_status"] = f"JSON_ERROR:{type(e).__name__}"; return out
    tr = d.get("test results", {}) or {}
    out["K"] = _as_float(tr.get("relaxation or intensification parameter"), float("nan"))
    out["p_value"] = _as_float(tr.get("p-value"), float("nan")); out["LRT"] = _as_float(tr.get("LRT"), float("nan"))
    fits = d.get("fits", {}) or {}; mg = fits.get("MG94xREV with separate rates for branch sets", {}) or {}; rd = mg.get("Rate Distributions", {}) or {}
    for key, dest in (("Reference", "reference_omega"), ("Test", "test_omega")):
        v = rd.get(key)
        try:
            if isinstance(v, list) and v:
                first = v[0]
                if isinstance(first, (list, tuple)) and first: out[dest] = _as_float(first[0], float("nan"))
                elif isinstance(first, dict): out[dest] = _as_float(first.get("omega", first.get("rate")), float("nan"))
                else: out[dest] = _as_float(first, float("nan"))
            elif isinstance(v, dict): out[dest] = _as_float(v.get("omega", v.get("rate")), float("nan"))
        except Exception: pass
    out["parse_status"] = "OK" if math.isfinite(out["K"]) and math.isfinite(out["p_value"]) else "INCOMPLETE_JSON"
    return out


def _run_hyphy_relax_once(hyphy_exe: str, alignment_fasta: Path, panel_tree: Path,
                          name_map: Dict[str, str], test_species: Sequence[str],
                          reference_species: Sequence[str], run_dir: Path, run_id: str,
                          *, label_internal_test: bool = False) -> Dict[str, Any]:
    run_dir.mkdir(parents=True, exist_ok=True)
    tree_path = _hyphy_labeled_tree(
        panel_tree, name_map, test_species, reference_species,
        run_dir / f"{safe_name(run_id)}.tree.nwk", label_internal_test=label_internal_test
    )
    json_path = run_dir / f"{safe_name(run_id)}.RELAX.json"; log_path = run_dir / f"{safe_name(run_id)}.RELAX.log"
    cmd = [hyphy_exe, "relax", "--alignment", str(alignment_fasta), "--tree", str(tree_path),
           "--test", "Test", "--reference", "Reference", "--models", "Minimal", "--output", str(json_path)]
    started = time.time()
    try:
        with open(log_path, "w") as log:
            cp = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True, check=False, timeout=7200)
        rc = int(cp.returncode); err = ""
    except subprocess.TimeoutExpired: rc = 124; err = "TIMEOUT_AFTER_7200_SECONDS"
    except Exception as e: rc = 1; err = f"{type(e).__name__}:{e}"
    parsed = _parse_relax_json(json_path)
    return {
        "run_id":run_id, "test_species":";".join(map(str,test_species)), "reference_species":";".join(map(str,reference_species)),
        "n_test_species":len(set(test_species)), "n_reference_species":len(set(reference_species)),
        "branch_label_mode":"CLADE_INTERNAL_PLUS_TERMINAL" if label_internal_test else "TERMINAL_ONLY",
        "returncode":rc, "runtime_seconds":round(time.time()-started,3),
        "K":parsed["K"], "p_value":parsed["p_value"], "LRT":parsed["LRT"],
        "reference_omega":parsed["reference_omega"], "test_omega":parsed["test_omega"], "parse_status":parsed["parse_status"],
        "error":err, "json_path":str(json_path), "log_path":str(log_path), "tree_path":str(tree_path), "command":" ".join(map(str,cmd)),
    }


def _relax_event_is_validated(row: pd.Series) -> bool:
    """Use only adjudicated gene-disrupting E3/E4 lesions for RELAX/event-sharing support.

    Real in-frame indels are useful phylogenetic markers but cannot promote UNKNOWN -> loss.
    """
    et = str(row.get("event_type", ""))
    if et == "frameshift_induced_stop" or et.startswith("potential_splice_") or "inframe" in et:
        return False
    if "event_evidence_level" in row.index or "loss_support_event" in row.index:
        return bool(
            _event_evidence_rank(row.get("event_evidence_level")) >= 3
            and truthy(row.get("gene_disrupting", False))
            and truthy(row.get("loss_support_event", False))
        )
    if not truthy(row.get("gene_disrupting", True)):
        return False
    if truthy(row.get("direct_local_validated", False)) or truthy(row.get("local_indel_validated", False)):
        return True
    return et == "probable_exon_deletion"

def _shared_events_with_lost(outdir: Path, states_df: pd.DataFrame) -> pd.DataFrame:
    sev = _safe_read_tsv(outdir / "tables" / "species_events.tsv")
    if sev.empty or states_df is None or states_df.empty: return pd.DataFrame()
    primary = set(states_df.species_key.astype(str)); lost = set(states_df.loc[states_df.gene_state == "LOST", "species_key"].astype(str)); unknown = set(states_df.loc[states_df.gene_state == "UNKNOWN", "species_key"].astype(str))
    if not lost or not unknown: return pd.DataFrame()
    sev = sev[sev.species_key.astype(str).isin(primary)].copy()
    if "species_event_confidence" in sev.columns: sev = sev[sev.species_event_confidence.astype(str).isin(["HIGH","MEDIUM"])]
    rows=[]
    for sp in sorted(unknown):
        sg=sev[sev.species_key.astype(str)==sp]
        for key in sorted(set(sg.event_key.dropna().astype(str))):
            tg=sg[sg.event_key.astype(str)==key]
            if tg.empty: continue
            target_row=tg.iloc[0]; allg=sev[sev.event_key.astype(str)==key]; lost_g=allg[allg.species_key.astype(str).isin(lost)]
            if lost_g.empty: continue
            target_validated=any(_relax_event_is_validated(r) for _,r in tg.iterrows())
            validated_lost=sorted(set(str(r.get("species_key")) for _,r in lost_g.iterrows() if _relax_event_is_validated(r)))
            all_lost=sorted(set(lost_g.species_key.astype(str)))
            rows.append({"unknown_species":sp,"event_key":key,"event_type":target_row.get("event_type",""),
                         "target_event_validated":bool(target_validated),"lost_carrier_count":len(all_lost),"lost_carriers":";".join(all_lost),
                         "validated_lost_carrier_count":len(validated_lost),"validated_lost_carriers":";".join(validated_lost),
                         "high_confidence_shared_event":bool(target_validated and len(validated_lost)>=1),
                         "promotion_grade_shared_event":bool(target_validated and len(validated_lost)>=2)})
    return pd.DataFrame(rows)


def _relax_annotation_veto(row: pd.Series) -> bool:
    txt=" ".join([str(row.get("annotation_status","")),str(row.get("state_reason","")),str(row.get("annotation_locus_concordance","")),str(row.get("orthology_warning",""))]).upper()
    # Only a clean/biological high-confidence annotation can veto RELAX-assisted refinement.
    # Exception-rescued NCBI products explicitly represent genome/product discrepancies and
    # therefore are not independent evidence against a validated shared genomic lesion.
    if truthy(row.get("annotation_can_veto_loss",False)): return True
    if "ORTHOLOGY_CONFLICT" in txt or "DISCORDANT_LOCUS" in txt or "POSSIBLE_PARALOG" in txt:
        return True
    return False


def run_hyphy_relax_layer(outdir: Path, alignment_fasta: Path, panel_tree: Path,
                          name_map: Dict[str, str], alignment_audit: pd.DataFrame,
                          states_df: pd.DataFrame, hyphy_exe: Optional[str],
                          alpha: float = 0.05, max_n_fraction: float = 0.25,
                          min_reference_species: int = 2,
                          min_usable_codons: int = 150,
                          alignment_source: str = "MACSE") -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """RELAX using MACSE alignment; clade tests label internal branches, lineage tests terminal only."""
    rdir=outdir/"selection_and_timing"/"hyphy_relax"; rdir.mkdir(parents=True,exist_ok=True)
    base_states=states_df.copy()
    if base_states.empty: return pd.DataFrame(),base_states,pd.DataFrame(),{"status":"NO_STATES"}
    audit_map=alignment_audit.set_index("species_key",drop=False).to_dict(orient="index") if alignment_audit is not None and not alignment_audit.empty else {}
    eligible=set()
    for sp in base_states.species_key.astype(str):
        if sp not in name_map: continue
        a=audit_map.get(sp,{})
        masked=_as_float(a.get("masked_codon_fraction",a.get("N_fraction",float("nan"))),float("nan"))
        usable=_as_int(a.get("usable_codons"),999999) or 0
        if (not math.isfinite(masked) or masked<=max_n_fraction) and usable>=min_usable_codons:
            eligible.add(sp)
    # RELAX reference branches must be high-confidence functional NON-CETACEAN outgroups.
    # Cetaceans are never used as Reference in the Cetacea-clade test, even if a tip is currently
    # classified intact; otherwise the stem/internal test set is fractured.
    # Reference branches are stricter than ordinary INTACT calls: exception-rescued NCBI
    # annotations are excluded unless an independent clean miniprot/ORF model established
    # reference_eligible_intact. This prevents annotation accommodations from contaminating K.
    if "reference_eligible_intact" in base_states.columns:
        ref_mask = (base_states.gene_state=="INTACT") & (base_states.panel_role!="cetacean") & base_states.reference_eligible_intact.fillna(False).astype(bool)
    else:
        ref_mask = (base_states.gene_state=="INTACT") & (base_states.panel_role!="cetacean")
    intact=[sp for sp in base_states.loc[ref_mask,"species_key"].astype(str) if sp in eligible]
    ref_audit_rows=[]
    for _, rr in base_states.iterrows():
        sp=str(rr.get("species_key", ""))
        if str(rr.get("panel_role", "")) == "cetacean":
            continue
        exc=str(rr.get("annotation_exception_class", "NO_ANNOTATION"))
        ref_ok=truthy(rr.get("reference_eligible_intact", False)) if "reference_eligible_intact" in base_states.columns else (str(rr.get("gene_state", ""))=="INTACT")
        if sp not in eligible:
            decision="EXCLUDED_ALIGNMENT_QC"
        elif str(rr.get("gene_state", "")) != "INTACT":
            decision="EXCLUDED_" + str(rr.get("gene_state", "UNKNOWN"))
        elif not ref_ok:
            decision="EXCLUDED_EXCEPTION_OR_MODEL_QC" if exc not in {"CLEAN_INTACT","BIOLOGICAL_EXCEPTION","NO_ANNOTATION"} else "EXCLUDED_NOT_REFERENCE_ELIGIBLE"
        else:
            decision="REFERENCE_CLEAN_INTACT"
        ref_audit_rows.append({
            "species_key":sp,"gene_state":rr.get("gene_state",""),"reference_eligible_intact":ref_ok,
            "annotation_exception_class":exc,"annotation_can_veto_loss":rr.get("annotation_can_veto_loss",False),
            "decision":decision,
        })
    pd.DataFrame(ref_audit_rows).to_csv(rdir/"relax_reference_audit.tsv",sep="\t",index=False)
    if not hyphy_exe:
        note={"status":"HYPHY_NOT_FOUND","reason":"Install HyPhy and rerun --report-only.","reference_species":";".join(intact),"reference_species_count":len(intact),"alignment_source":alignment_source}
        pd.DataFrame([note]).to_csv(rdir/"relax_status.tsv",sep="\t",index=False)
        refined=base_states.copy(); refined["relax_refined_state"]=refined.gene_state; refined["relax_support_class"]="NOT_RUN"; refined["relax_refinement_reason"]=note["reason"]
        return pd.DataFrame(),refined,pd.DataFrame(),note
    if len(intact)<int(min_reference_species):
        note={"status":"INSUFFICIENT_INTACT_REFERENCE","reason":f"Only {len(intact)} alignment-eligible intact PRIMARY species; need >= {min_reference_species}.","reference_species":";".join(intact),"reference_species_count":len(intact),"alignment_source":alignment_source}
        pd.DataFrame([note]).to_csv(rdir/"relax_status.tsv",sep="\t",index=False)
        refined=base_states.copy(); refined["relax_refined_state"]=refined.gene_state; refined["relax_support_class"]="NOT_RUN"; refined["relax_refinement_reason"]=note["reason"]
        return pd.DataFrame(),refined,pd.DataFrame(),note

    state_by_sp=base_states.set_index("species_key",drop=False).to_dict(orient="index")
    tests=[]
    def add_group(run_id,species):
        sp=sorted(set(x for x in species if x in eligible and x not in intact))
        if sp: tests.append((run_id,sp,"GROUP","",True))
    lost_all=list(base_states.loc[base_states.gene_state=="LOST","species_key"].astype(str)); unk_all=list(base_states.loc[base_states.gene_state=="UNKNOWN","species_key"].astype(str))
    cet=base_states[base_states.panel_role=="cetacean"] if "panel_role" in base_states else pd.DataFrame()
    add_group("GROUP_CONSENSUS_LOST",lost_all); add_group("GROUP_CONSENSUS_UNKNOWN",unk_all)
    if not cet.empty:
        add_group("GROUP_CETACEA_CLADE",list(cet.species_key.astype(str)))
        add_group("GROUP_CETACEAN_LOST",list(cet.loc[cet.gene_state=="LOST","species_key"].astype(str)))
        add_group("GROUP_CETACEAN_UNKNOWN",list(cet.loc[cet.gene_state=="UNKNOWN","species_key"].astype(str)))
        if "panel_suborder" in cet:
            for sub in ("Mysticeti","Odontoceti"):
                add_group(f"GROUP_{sub.upper()}_CLADE",list(cet.loc[cet.panel_suborder==sub,"species_key"].astype(str)))
    for sp in sorted(set(lost_all+unk_all)):
        if sp in eligible and sp not in intact: tests.append((f"LINEAGE_{safe_name(sp)}",[sp],"LINEAGE",sp,False))

    run_rows=[]
    for run_id,test_sp,kind,focal,label_internal in tests:
        logging.info("HyPhy RELAX %s | test=%s | reference=%s | internal=%s",run_id,",".join(test_sp),",".join(intact),label_internal)
        row=_run_hyphy_relax_once(hyphy_exe,alignment_fasta,panel_tree,name_map,test_sp,intact,rdir/"runs",run_id,label_internal_test=label_internal)
        row["test_kind"]=kind; row["focal_species"]=focal; row["structural_state"]=state_by_sp.get(focal,{}).get("gene_state","") if focal else "GROUP"; row["alignment_source"]=alignment_source
        run_rows.append(row)
    relax=pd.DataFrame(run_rows)
    if relax.empty: return relax,base_states,pd.DataFrame(),{"status":"NO_ELIGIBLE_TESTS"}
    relax["q_value"]=float("nan")
    for kind in ("GROUP","LINEAGE"):
        idx=list(relax.index[relax.test_kind==kind]); qs=_bh_fdr([_as_float(relax.loc[i,"p_value"],float("nan")) for i in idx])
        for i,q in zip(idx,qs): relax.loc[i,"q_value"]=q
    relax["selection_direction"]=relax.K.apply(lambda k:"RELAXED" if math.isfinite(_as_float(k,float("nan"))) and float(k)<1 else "INTENSIFIED" if math.isfinite(_as_float(k,float("nan"))) and float(k)>1 else "UNRESOLVED")
    relax["significant_relaxation"]=(pd.to_numeric(relax.K,errors="coerce")<1.0)&(pd.to_numeric(relax.q_value,errors="coerce")<=float(alpha))&(relax.returncode==0)

    lineage=relax[relax.test_kind=="LINEAGE"].copy()
    lost_relaxed=pd.to_numeric(lineage.loc[(lineage.structural_state=="LOST")&lineage.significant_relaxation,"K"],errors="coerce").dropna().tolist()
    benchmark=float("nan"); benchmark_source="UNAVAILABLE_NEED_3_SIGNIFICANT_LOST_LINEAGES_OR_SIGNIFICANT_LOST_GROUP"
    if len(lost_relaxed)>=3:
        benchmark=statistics.quantiles(lost_relaxed,n=4,method="inclusive")[2]; benchmark_source="Q75_OF_AT_LEAST_3_SIGNIFICANT_LOST_LINEAGES"
    else:
        g=relax[(relax.run_id=="GROUP_CONSENSUS_LOST")&(relax.selection_direction=="RELAXED")]
        if not g.empty and _as_float(g.iloc[0].get("q_value"),1.0)<=alpha:
            benchmark=_as_float(g.iloc[0].get("K"),float("nan")); benchmark_source="SIGNIFICANT_STRUCTURAL_LOST_GROUP"
    relax["comparable_to_lost_relaxation"]=False
    if math.isfinite(benchmark):
        mask=(relax.test_kind=="LINEAGE")&relax.significant_relaxation&(pd.to_numeric(relax.K,errors="coerce")<=benchmark)
        relax.loc[mask,"comparable_to_lost_relaxation"]=True
    relax["lost_relaxation_benchmark_K"]=benchmark; relax["lost_relaxation_benchmark_source"]=benchmark_source

    shared=_shared_events_with_lost(outdir,base_states)
    shared.to_csv(outdir/"tables"/"relax_shared_event_support.tsv",sep="\t",index=False) if not shared.empty else pd.DataFrame(columns=["unknown_species","event_key","event_type","target_event_validated","lost_carrier_count","lost_carriers","validated_lost_carrier_count","validated_lost_carriers","high_confidence_shared_event","promotion_grade_shared_event"]).to_csv(outdir/"tables"/"relax_shared_event_support.tsv",sep="\t",index=False)
    lineage=relax[relax.test_kind=="LINEAGE"].copy(); line_map=lineage.set_index("focal_species",drop=False).to_dict(orient="index") if not lineage.empty else {}
    refined_rows=[]
    for _,r in base_states.iterrows():
        rr=r.to_dict(); sp=str(r.get("species_key","")); structural=str(r.get("gene_state","UNKNOWN")); lr=line_map.get(sp,{})
        K=_as_float(lr.get("K"),float("nan")); q=_as_float(lr.get("q_value"),float("nan")); sig=bool(lr.get("significant_relaxation",False)); comparable=bool(lr.get("comparable_to_lost_relaxation",False))
        sh=shared[shared.unknown_species.astype(str)==sp] if not shared.empty and "unknown_species" in shared else pd.DataFrame(); promotion=sh[sh.promotion_grade_shared_event==True] if not sh.empty else pd.DataFrame(); high=sh[sh.high_confidence_shared_event==True] if not sh.empty else pd.DataFrame(); veto=_relax_annotation_veto(r)
        refined_state=structural; support="STRUCTURAL_STATE"; reason="Structural classification retained."
        if structural=="LOST":
            if sig: support="STRUCTURAL_LOSS_RELAX_CONCORDANT"; reason=f"Structural loss independently supported by terminal RELAX (K={K:.4g}, q={q:.4g})."
            elif math.isfinite(K) and K>1 and math.isfinite(q) and q<=alpha: support="STRUCTURAL_LOSS_RELAX_DISCORDANT"; reason=f"Structural loss remains primary, but terminal RELAX indicates significant intensification (K={K:.4g}, q={q:.4g}); inspect alignment and loss timing."
            else: support="STRUCTURAL_LOSS_RELAX_NOT_SIGNIFICANT"; reason="Structural loss retained; terminal RELAX can be underpowered when loss occurred on an ancestral branch."
        elif structural=="UNKNOWN":
            if veto: support="ANNOTATION_OR_ORTHOLOGY_VETO"; reason="RELAX cannot promote this UNKNOWN because an intact annotation/orthology conflict is present."
            elif sig and comparable and not promotion.empty:
                refined_state="PROBABLE_LOST"; support="RELAX_PLUS_SHARED_EVENT"; eids=";".join(sorted(set(promotion.event_key.astype(str)))); reason=f"Significant terminal relaxation (K={K:.4g}, q={q:.4g}) is comparable to the robust LOST benchmark (K<={benchmark:.4g}; {benchmark_source}) and exact validated event(s) are shared with >=2 LOST species: {eids}."
            elif sig and not math.isfinite(benchmark) and not promotion.empty:
                support="RELAX_PLUS_SHARED_EVENT_BENCHMARK_UNAVAILABLE"; reason="Significant relaxation and a promotion-grade shared lesion are present, but fewer than three concordant LOST lineages (and no significant LOST-group test) prevent a stable empirical K benchmark; keep UNKNOWN pending more evidence."
            elif sig and comparable: support="RELAX_ONLY_STRONG"; reason="Significant relaxation is comparable to LOST lineages, but no sufficiently validated shared disabling event was found."
            elif sig: support="RELAXED_SUPPORT_ONLY"; reason=f"Significant relaxation detected (K={K:.4g}, q={q:.4g}); without a stable LOST benchmark plus shared validated lesion it remains supporting evidence only."
            elif math.isfinite(K): support="NO_SIGNIFICANT_RELAXATION"; reason=f"No significant terminal relaxation (K={K:.4g}, q={q:.4g}); clade-level tests should be considered for ancestral loss."
            else: support="RELAX_UNTESTABLE"; reason="RELAX could not provide a usable terminal estimate."
        rr.update({"relax_K":K,"relax_p_value":_as_float(lr.get("p_value"),float("nan")),"relax_q_value":q,"relax_selection_direction":lr.get("selection_direction","UNRESOLVED"),"relax_significant_relaxation":sig,"relax_comparable_to_lost":comparable,"relax_shared_validated_event_count":int(len(high)),"relax_promotion_grade_shared_event_count":int(len(promotion)),"relax_refined_state":refined_state,"relax_support_class":support,"relax_refinement_reason":reason,"relax_annotation_veto":veto})
        refined_rows.append(rr)
    refined=pd.DataFrame(refined_rows); refined["relax_assisted_binary_state"]=refined.apply(lambda r:"LOST" if str(r.get("relax_refined_state"))=="PROBABLE_LOST" else str(r.get("gene_state")),axis=1)
    relax.to_csv(rdir/"relax_summary.tsv",sep="\t",index=False); relax[relax.test_kind=="GROUP"].to_csv(rdir/"relax_group_summary.tsv",sep="\t",index=False); relax[relax.test_kind=="LINEAGE"].to_csv(rdir/"relax_lineage_summary.tsv",sep="\t",index=False); refined.to_csv(outdir/"tables"/"relax_refined_species_gene_state.tsv",sep="\t",index=False)
    assisted_states=refined.copy(); assisted_states["gene_state"]=assisted_states["relax_assisted_binary_state"]; assisted_call=infer_cetacean_stem_gene_loss(assisted_states,panel_tree); pd.DataFrame([assisted_call]).to_csv(outdir/"tables"/"relax_assisted_stem_loss_call.tsv",sep="\t",index=False); _v32_origin_table(assisted_states,panel_tree,outdir=None).to_csv(outdir/"tables"/"relax_assisted_loss_origin_branches.tsv",sep="\t",index=False)
    clade_row=relax[relax.run_id=="GROUP_CETACEA_CLADE"]
    note={"status":"COMPLETED","hyphy_executable":hyphy_exe,"schema":RELAX_SCHEMA_VERSION,"alignment_source":alignment_source,"reference_species":";".join(intact),"reference_species_count":len(intact),"lost_relaxation_benchmark_K":benchmark,"lost_relaxation_benchmark_source":benchmark_source,"significant_lost_lineage_count":len(lost_relaxed),"alpha":alpha,"max_masked_codon_fraction":max_n_fraction,"min_usable_codons":min_usable_codons,"cetacea_clade_K":_as_float(clade_row.iloc[0].get("K"),float("nan")) if not clade_row.empty else float("nan"),"cetacea_clade_q":_as_float(clade_row.iloc[0].get("q_value"),float("nan")) if not clade_row.empty else float("nan"),"structural_stem_loss_supported":bool(infer_cetacean_stem_gene_loss(base_states,panel_tree).get("cetacean_stem_loss_supported",False)),"relax_assisted_stem_loss_supported":bool(assisted_call.get("cetacean_stem_loss_supported",False)),"probable_lost_promotions":int((refined.relax_refined_state=="PROBABLE_LOST").sum())}
    pd.DataFrame([note]).to_csv(rdir/"relax_status.tsv",sep="\t",index=False)
    (rdir/"README.txt").write_text("HyPhy RELAX v3.12 integration\nUses the MACSE codon-aware selection alignment, not the conservative PAML reference projection.\nGroup/clade tests label monophyletic internal Test branches when all retained descendants belong to the test set; terminal-lineage tests remain terminal-only.\nA LOST K benchmark requires >=3 significant LOST lineages or a significant relaxed consensus-LOST group.\n")
    return relax,refined,shared,note


def _inject_integrity_html(report_path: Path, integrity: pd.DataFrame, macse_status: Dict[str, Any]) -> None:
    if not report_path.exists(): return
    text=report_path.read_text(encoding="utf-8",errors="ignore")
    if 'href="#integrity"' not in text:
        text=text.replace('<a href="#relax">HyPhy RELAX</a>','<a href="#integrity">Gene integrity</a><a href="#relax">HyPhy RELAX</a>',1)
    parts=['<section id="integrity" class="card"><h2>TOGA-inspired gene integrity classification</h2>',
           '<p>This is <b>not a full TOGA run</b>: full TOGA requires whole-genome chain/net alignments. When CESAR2 is available, v3.17 additionally performs direct coding/splice-aware exon and gene realignment; otherwise that layer fails soft. The integrity classifier combines structural evidence, MACSE, CESAR2, broad neighboring-gene synteny, and TOGA-style central-CDS reading-frame metrics.</p>']
    if macse_status:
        parts.append(f'<div class="grid"><div class="metric"><b>{html.escape(str(macse_status.get("retained_species",0)))}</b>MACSE QC-passed species<small>{html.escape(str(macse_status.get("retained_codons",0)))} retained codons</small></div><div class="metric"><b>{html.escape(str(macse_status.get("anchor_species","")))}</b>gene-alignment anchor<small>pairwise alignments are written for audit</small></div></div>')
    if integrity is not None and not integrity.empty:
        parts.append('<div class="scroll"><table><thead><tr><th>Species</th><th>Structural</th><th>TOGA-like class</th><th>Supplementary state</th><th>Callable exons</th><th>MACSE usable codons</th><th>MACSE FS</th><th>MACSE internal stops</th><th>Interpretation</th></tr></thead><tbody>')
        for _,r in integrity.iterrows():
            parts.append('<tr>'+''.join([f'<td>{html.escape(str(r.get("species_key","")))}</td>',f'<td>{html.escape(str(r.get("structural_gene_state","")))}</td>',f'<td><b>{html.escape(str(r.get("toga_like_class","")))}</b> {html.escape(str(r.get("toga_like_class_name","")))}</td>',f'<td>{html.escape(str(r.get("integrity_supplementary_state","")))}</td>',f'<td>{_v32_num(r.get("callable_exon_fraction"),2)}</td>',f'<td>{html.escape(str(r.get("macse_usable_codons",0)))}</td>',f'<td>{html.escape(str(r.get("macse_frameshift_markers",0)))}</td>',f'<td>{html.escape(str(r.get("macse_internal_stop_markers",0)))}</td>',f'<td>{html.escape(str(r.get("integrity_reason","")))}</td>'])+'</tr>')
        parts.append('</tbody></table></div>')
    parts.append('<p class="muted">I = intact; PI = partially intact/likely intact; UL = uncertain loss; L = clear loss; M/PM = missing/partial missing; PG = orthology/paralog unresolved. MACSE frameshifts alone never create L; they are evidence for UL until supported by genomic lesion validation.</p><p><a href="tables/toga_like_gene_integrity.tsv">TOGA-like integrity TSV</a> · <a href="selection_and_timing/macse/macse_alignment_audit.tsv">MACSE alignment audit</a> · <a href="selection_and_timing/macse/pairwise_gene_alignments/">pairwise gene alignments</a> · <a href="msa_event_consensus_report.html">multi-species event MSA report</a> · <a href="tables/msa_event_refinement.tsv">MSA event refinement TSV</a></p></section>')
    section=''.join(parts)
    if '<section id="relax"' in text: text=text.replace('<section id="relax"',section+'<section id="relax"',1)
    elif '<section id="species"' in text: text=text.replace('<section id="species"',section+'<section id="species"',1)
    elif '</main>' in text: text=text.replace('</main>',section+'</main>',1)
    report_path.write_text(text,encoding="utf-8")


def _inject_phylogeny_refined_html(report_path: Path, refined: pd.DataFrame) -> None:
    if not report_path.exists() or refined is None or refined.empty:
        return
    text=report_path.read_text(encoding="utf-8",errors="ignore")
    if 'href="#refinedstate"' not in text:
        if 'href="#integrity"' in text:
            text=text.replace('<a href="#integrity">Gene integrity</a>','<a href="#integrity">Gene integrity</a><a href="#refinedstate">Refined states</a>',1)
        elif 'href="#relax"' in text:
            text=text.replace('<a href="#relax">HyPhy RELAX</a>','<a href="#refinedstate">Refined states</a><a href="#relax">HyPhy RELAX</a>',1)
    directly_lost=int((refined.get("hard_inference_state",pd.Series(dtype=str)).astype(str)=="LOST").sum())
    inherited_lost=int((refined.get("phylogeny_refined_provenance",pd.Series(dtype=str)).astype(str)=="INHERITED_ROBUST_ANCESTRAL_LOSS").sum())
    final_intact=int((refined.get("phylogeny_refined_state",pd.Series(dtype=str)).astype(str)=="INTACT").sum())
    parts=['<section id="refinedstate" class="card"><h2>Phylogeny-refined species interpretation</h2>',
           '<p>This is a <b>secondary integrated biological interpretation</b>, not an input to ancestral reconstruction. Direct hard tip states are fixed first. A robust irreversible loss supported by multiple hard LOST tips in independent child lineages may then convert an orthology-resolved UNKNOWN descendant to final LOST, while the direct state remains separately visible.</p>',
           f'<div class="grid"><div class="metric"><b>{directly_lost}</b>directly validated LOST<small>species-level genomic evidence</small></div><div class="metric"><b>{inherited_lost}</b>additional robust inherited LOST<small>ancestral loss established independently from direct tips</small></div><div class="metric"><b>{final_intact}</b>final INTACT<small>high-confidence direct/joint intact evidence</small></div></div>',
           '<div class="scroll"><table><thead><tr><th>Species</th><th>Hard/direct state</th><th>Final integrated state</th><th>Confidence</th><th>Provenance</th><th>Reason</th></tr></thead><tbody>']
    for _,r in refined.iterrows():
        parts.append('<tr>'+''.join([f'<td>{html.escape(str(r.get("species_key","")))}</td>',f'<td>{html.escape(str(r.get("hard_inference_state","")))}</td>',f'<td><b>{html.escape(str(r.get("phylogeny_refined_state","")))}</b></td>',f'<td>{html.escape(str(r.get("phylogeny_refined_confidence","")))}</td>',f'<td>{html.escape(str(r.get("phylogeny_refined_provenance","")))}</td>',f'<td>{html.escape(str(r.get("phylogeny_refined_reason","")))}</td>'])+'</tr>')
    parts.append('</tbody></table></div><p><a href="tables/phylogeny_refined_species_state.tsv">phylogeny_refined_species_state.tsv</a> · <a href="tables/final_species_gene_state.tsv">final_species_gene_state.tsv</a></p></section>')
    section=''.join(parts)
    if '<section id="relax"' in text: text=text.replace('<section id="relax"',section+'<section id="relax"',1)
    elif '<section id="species"' in text: text=text.replace('<section id="species"',section+'<section id="species"',1)
    elif '</main>' in text: text=text.replace('</main>',section+'</main>',1)
    report_path.write_text(text,encoding="utf-8")


def _inject_relax_html(report_path: Path, relax: pd.DataFrame, refined: pd.DataFrame,
                       shared: pd.DataFrame, note: Dict[str, Any]) -> None:
    if not report_path.exists(): return
    text=report_path.read_text(encoding="utf-8",errors="ignore")
    if 'href="#relax"' not in text: text=text.replace('<a href="#paml">PAML</a>','<a href="#paml">PAML</a><a href="#relax">HyPhy RELAX</a>',1)
    parts=['<section id="relax" class="card"><h2>HyPhy RELAX: MACSE-based selection diagnostics</h2>',
           '<p>RELAX is run on a separate MACSE frameshift/stop-aware codon alignment. Group/clade tests label eligible internal branches when the complete retained descendant clade is in the Test set; individual species tests remain terminal-only. K&lt;1 indicates relaxation and K&gt;1 intensification. RELAX remains supporting evidence only.</p>']
    status=str(note.get("status","UNKNOWN"))
    if status!="COMPLETED": parts.append(f'<div class="warn"><b>RELAX not completed:</b> {html.escape(str(note.get("reason",status)))}</div>')
    else:
        bk=note.get("lost_relaxation_benchmark_K"); btxt=_v32_num(bk,3) if math.isfinite(_as_float(bk,float("nan"))) else "unavailable"
        parts.append('<div class="grid">'+f'<div class="metric"><b>{html.escape(str(note.get("reference_species_count",0)))}</b>intact reference species<small>{html.escape(str(note.get("reference_species","")))}</small></div>'+f'<div class="metric"><b>{btxt}</b>robust LOST K benchmark<small>{html.escape(str(note.get("lost_relaxation_benchmark_source","")))}</small></div>'+f'<div class="metric"><b>{_v32_num(note.get("cetacea_clade_K"),3)}</b>Cetacea-clade K<small>q={_v32_num(note.get("cetacea_clade_q"),4)}; includes eligible internal branches</small></div>'+f'<div class="metric"><b>{html.escape(str(note.get("probable_lost_promotions",0)))}</b>UNKNOWN → PROBABLE_LOST<small>RELAX + robust benchmark + validated shared event</small></div></div>')
    if relax is not None and not relax.empty:
        groups=relax[relax.test_kind=="GROUP"]
        if not groups.empty:
            parts.append('<h3>Clade/group tests</h3><div class="scroll"><table><thead><tr><th>Test</th><th>Branches</th><th>Test species</th><th>K</th><th>p</th><th>FDR q</th><th>Direction</th></tr></thead><tbody>')
            for _,r in groups.iterrows(): parts.append('<tr>'+''.join([f'<td>{html.escape(str(r.get("run_id","")))}</td>',f'<td>{html.escape(str(r.get("branch_label_mode","")))}</td>',f'<td>{html.escape(str(r.get("test_species","")))}</td>',f'<td>{_v32_num(r.get("K"),3)}</td>',f'<td>{_v32_num(r.get("p_value"),4)}</td>',f'<td>{_v32_num(r.get("q_value"),4)}</td>',f'<td>{html.escape(str(r.get("selection_direction","")))}</td>'])+'</tr>')
            parts.append('</tbody></table></div>')
    if refined is not None and not refined.empty:
        rr=refined[refined.gene_state.isin(["LOST","UNKNOWN"])].copy(); parts.append('<h3>Terminal-lineage tests</h3><div class="scroll"><table><thead><tr><th>Species</th><th>Structural</th><th>K</th><th>p</th><th>q</th><th>Shared validated events</th><th>RELAX-assisted state</th><th>Interpretation</th></tr></thead><tbody>')
        for _,r in rr.iterrows(): parts.append('<tr>'+''.join([f'<td>{html.escape(str(r.get("species_key","")))}</td>',f'<td><b>{html.escape(str(r.get("gene_state","")))}</b></td>',f'<td>{_v32_num(r.get("relax_K"),3)}</td>',f'<td>{_v32_num(r.get("relax_p_value"),4)}</td>',f'<td>{_v32_num(r.get("relax_q_value"),4)}</td>',f'<td>{html.escape(str(r.get("relax_shared_validated_event_count",0)))}</td>',f'<td><b>{html.escape(str(r.get("relax_refined_state","")))}</b></td>',f'<td>{html.escape(str(r.get("relax_refinement_reason","")))}</td>'])+'</tr>')
        parts.append('</tbody></table></div>')
    if shared is not None and not shared.empty:
        useful=shared[(shared.high_confidence_shared_event==True)|(shared.promotion_grade_shared_event==True)]
        if not useful.empty:
            parts.append('<h3>Validated events shared between UNKNOWN and LOST species</h3><div class="scroll">'+_v32_html_table(useful,["unknown_species","event_key","event_type","validated_lost_carrier_count","validated_lost_carriers","promotion_grade_shared_event"])+ '</div>')
    parts.append('<p class="muted">The empirical LOST-lineage benchmark is intentionally unavailable unless at least three LOST terminal branches show significant relaxation, or the structural-LOST group itself shows significant K&lt;1. One extreme lineage can no longer calibrate every UNKNOWN species.</p><p><a href="selection_and_timing/hyphy_relax/relax_summary.tsv">RELAX summary</a> · <a href="selection_and_timing/hyphy_relax/relax_lineage_summary.tsv">lineage tests</a> · <a href="tables/relax_refined_species_gene_state.tsv">refined states</a></p></section>')
    section=''.join(parts)
    if '<section id="species"' in text: text=text.replace('<section id="species"',section+'<section id="species"',1)
    elif '</main>' in text: text=text.replace('</main>',section+'</main>',1)
    report_path.write_text(text,encoding="utf-8")



def _extract_original_species_detail(report_path: Path) -> str:
    """Extract the detailed per-species evidence section from the temporary exon/locus report."""
    if not report_path or not Path(report_path).exists():
        return ""
    text = Path(report_path).read_text(encoding="utf-8", errors="ignore")
    m = re.search(r'(<section id="species"[^>]*>.*?)(?=<section id="methods"|</main>)', text, flags=re.S)
    if not m:
        return ""
    frag = m.group(1)
    frag = frag.replace('id="species"', 'id="species-detail"', 1)
    frag = frag.replace('<h2>Per-species reports</h2>', '<h2>Detailed per-species exon/locus evidence</h2>', 1)
    # Avoid duplicate anchors with the compact species table already present in the master report.
    frag = re.sub(r'id="species-([^"]+)"', r'id="detail-species-\1"', frag)
    frag = re.sub(r'href="#species-([^"]+)"', r'href="#detail-species-\1"', frag)
    frag = frag.replace('href="#overview"', 'href="#workflow"')
    return frag


def _master_state_table(structural: pd.DataFrame, consensus: pd.DataFrame,
                        integrity: pd.DataFrame, refined: pd.DataFrame) -> pd.DataFrame:
    """One row per PRIMARY species showing every state layer without conflating them."""
    if structural is None or structural.empty:
        return pd.DataFrame()
    out = structural[[c for c in ["species_key", "panel_role", "panel_suborder", "panel_clade",
                                  "gene_state", "state_reason", "callable_exon_fraction",
                                  "cross_species_loss_veto_event_count",
                                  "cross_species_lineage_specific_event_count",
                                  "cross_species_shared_intact_like_event_count",
                                  "gene_level_loss_veto_event_count",
                                  "gene_level_compensating_indel_event_count",
                                  "gene_level_outgroup_single_lesion_conflict",
                                  "gene_level_conflict_reason"] if c in structural.columns]].copy()
    out = out.rename(columns={"gene_state":"structural_screen", "state_reason":"structural_reason"})
    if integrity is not None and not integrity.empty:
        keep=[c for c in ["species_key","toga_like_class","toga_like_class_name","integrity_supplementary_state","integrity_reason",
                          "macse_usable_codons","macse_frameshift_markers","macse_internal_stop_markers",
                          "multireference_projection_consensus","multireference_projection_informative_count","multireference_projection_same_locus_fraction","multireference_projection_intact_fraction",
                          "isoform_state","isoform_intact_transcript_count","copy_processed_only_alternative_intact","copy_conflict","effective_copy_conflict",
                          "gene_family_selected_support","gene_family_conflict","gene_family_selected_identity","local_family_exact_gene_match","local_family_hard_conflict","multireference_authoritative_rescue",
                          "orthology_confidence_score","orthology_confidence","orthology_score_rescue",
                          "loss_evidence_score","intact_evidence_score","cesar2_exon_evidence_status"] if c in integrity.columns]
        out=out.merge(integrity[keep],on="species_key",how="left")
    if consensus is not None and not consensus.empty:
        keep=[c for c in ["species_key","gene_state","state_reason"] if c in consensus.columns]
        cc=consensus[keep].rename(columns={"gene_state":"hard_inference_state","state_reason":"hard_state_reason"})
        out=out.merge(cc,on="species_key",how="left")
    if refined is not None and not refined.empty:
        keep=[c for c in ["species_key","direct_evidence_state","phylogeny_refined_state","phylogeny_refined_confidence","phylogeny_refined_provenance","phylogeny_refined_reason","robust_inherited_loss_origin_count"] if c in refined.columns]
        # Avoid a duplicate hard_inference_state from refined because consensus above is canonical.
        out=out.merge(refined[keep],on="species_key",how="left")
    return out


def _integrated_workflow_html() -> str:
    steps = [
        ("1", "Reference and coordinate system", "Select one QC-passed primary coding transcript. Close orthologs may rescue locus discovery, but all lesions are normalized back to the primary CDS/exon coordinates."),
        ("2", "Locus and exon recovery", "Recover the best orthologous locus, assess exon order/synteny, assembly N-content, locus competition, and miniprot protein-to-genome support. Missing sequence is not a deletion by itself."),
        ("3", "Raw event discovery", "Record substitutions, stop/start changes, splice motifs, candidate indels, exon loss candidates, and repeat insertions. BLAST gaps remain discovery candidates only."),
        ("4", "Within-assembly validation", "For indels, require two-sided span geometry, independent local realignment, and/or miniprot frameshift support. Direct stop codons require exact contiguous genomic validation."),
        ("5", "Multi-reference ancestral coding-locus reconstruction", "Build a conservative ancestral proxy from multiple independently intact non-cetacean orthologs. Low-agreement positions become N and alignment gaps are retained so reference-private indels are visible rather than silently inherited from one transcript."),
        ("6", "Event-centered alignment quality", "For every gene-disrupting event in every species, align the target against the ancestral proxy, the primary coordinate reference, and all intact reference orthologs. Quantify left/right flank identity, callable fraction, ancestral support, and event-center callability."),
        ("7", "Across-species lesion + flank reconciliation", "Compare the same lesion among the closest callable relatives. Shared lesions in an independently intact-like relative are vetoed as standalone loss evidence. Callable absence with conserved flanks supports lineage specificity, but never validates a raw gap on its own."),
        ("8", "Multi-species MSA and ancestral polarization", "Use intact non-cetacean anchors and MACSE event windows to distinguish derived alleles from reference-private or gap-placement artifacts and test phylogenetic coherence. Poor event-window alignment can block an alignment-derived frameshift from driving a loss call."),
        ("9", "CESAR2 coding-structure realignment", "When CESAR2 is available, realign the recovered coding exons and whole selected locus with a reading-frame/splice-aware HMM. A clean CESAR2 exon can veto a BLAST/MACSE-only frameshift as a causal loss signal; reproduced frameshifts become independent support."),
        ("10", "Deep locus synteny", "Fetch/cache assembly GFF3 where available and compare up to five annotated neighboring genes on each side across a ±1 Mb window. This provides orthology evidence from genomic neighborhood rather than coding similarity alone."),
        ("11", "Gene-family/copy orthology audit", "Reconstruct competing miniprot copy proteins, compare the selected copy against multiple independent ortholog anchors, flag processed-pseudogene-like alternatives, and build a local copy tree. A stronger non-processed alternative prevents unsafe orthology rescue."),
        ("12", "Separated confidence axes", "Summarize orthology, loss and intact-model evidence independently. These are heuristic evidence scores rather than probabilities, preventing strong mutation evidence from compensating for weak locus identity."),
        ("13", "TOGA-style transcript damage", "Evaluate the central 80% of the CDS, estimate retained intact reading frame and sense-codon fraction, and require multiple independent inactivating signals across multiple coding exons (or the published large-exon exception) before a direct LOST call."),
        ("14", "Gene-level indel and annotation safeguards", "Collapse short frame-restoring indel clusters into compensated/local-alignment events for loss inference. Preserve a terrestrial/hippo single-replicated-lesion versus complete coding-model disagreement as CONFLICT unless independent read/transcript evidence resolves it."),
        ("15", "Gene-integrity classification", "Combine validated lesions, annotation exceptions, miniprot, gene-family evidence, multi-reference projection, MACSE, CESAR2, deep synteny, central-CDS reading-frame damage and confidence axes into TOGA-like I/PI/UL/L/M/PM/PG classes."),
        ("16", "Formal hard tip states and irreversible ancestry", "Only CLEAR_LOSS becomes hard LOST and only high-confidence I becomes hard INTACT. All other classes remain UNKNOWN. Loss origins are reconstructed irreversibly without inventing gene regain."),
        ("17", "Reason-specific unresolved rescue", "Route orthology conflicts to gene-family/synteny evidence, missing sequence to alternate assemblies, single-lesion conflicts to BioSample-aware replication and optional sampled raw-read validation, and PI cases to isoform/transcript evidence."),
        ("18", "Integrated confidence call", "After loss origins are fixed, a robust ancestral loss supported by multiple hard LOST tips in independent child lineages may yield a final LOST call for orthology-resolved descendants. Direct evidence, confidence and provenance remain visible separately; unresolved orthology is never overwritten."),
    ]
    return '<section id="workflow" class="card"><h2>How the final call is made</h2><div class="warn"><b>State semantics:</b> <code>no validated direct lesion</code> is not the same as <code>INTACT</code>. Structural screening, hard inference state, and final phylogeny-refined state are intentionally separate.</div>' + ''.join(
        f'<div class="step"><b>Step {n}: {html.escape(title)}</b><br>{html.escape(desc)}</div>' for n,title,desc in steps
    ) + '</section>'



def _toga_diagnostics_master_html(outdir: Path, integrity_df: pd.DataFrame) -> str:
    """Compact master-report section for v3.17 CESAR2/synteny/reading-frame evidence."""
    rf = _safe_read_tsv(outdir / "tables" / "toga_style_reading_frame.tsv")
    sy = _safe_read_tsv(outdir / "tables" / "wide_locus_synteny.tsv")
    ce = _safe_read_tsv(outdir / "selection_and_timing" / "cesar2" / "cesar2_status.tsv")
    mr = _safe_read_tsv(outdir / "selection_and_timing" / "multireference_projection" / "projection_summary.tsv")
    sa = _safe_read_tsv(outdir / "selection_and_timing" / "spliceai" / "spliceai_splice_audit.tsv")
    iso = _safe_read_tsv(outdir / "tables" / "isoform_aware_gene_state.tsv")
    cp = _safe_read_tsv(outdir / "tables" / "paralog_copy_summary.tsv")
    gf = _safe_read_tsv(outdir / "selection_and_timing" / "gene_family_orthology" / "species_summary.tsv")
    gfa = _safe_read_tsv(outdir / "selection_and_timing" / "gene_family_orthology" / "family_orthology.tsv")
    cf = _safe_read_tsv(outdir / "tables" / "species_confidence_scores.tsv")
    ur = _safe_read_tsv(outdir / "tables" / "unknown_rescue_plan.tsv")
    rv = _safe_read_tsv(outdir / "short_read_verification" / "auto_validation" / "read_validation.tsv")
    parts=['<section id="toga-diagnostics" class="card"><h2>Orthology, coding integrity, and rescue diagnostics</h2>',
           '<p>v3.20 keeps three evidence axes separate: <b>orthology confidence</b>, <b>loss evidence</b>, and <b>intact-model evidence</b>. Scores are heuristic evidence summaries, not calibrated probabilities. Gene-family/copy evidence, multi-reference projection and ±1 Mb neighborhood synteny address locus identity; CESAR2 and event-centered alignments address coding structure; central-CDS damage and independently validated lesions address loss.</p>']
    if integrity_df is not None and not integrity_df.empty:
        cols=[c for c in ["species_key","toga_like_class_name","orthology_confidence_score","orthology_confidence","orthology_score_rescue","loss_evidence_score","intact_evidence_score","gene_family_selected_support","gene_family_conflict","gene_family_selected_identity","multireference_projection_consensus","multireference_projection_informative_count","multireference_projection_same_locus_fraction","multireference_projection_intact_fraction","isoform_state","isoform_intact_transcript_count","copy_processed_only_alternative_intact","copy_conflict","effective_copy_conflict","local_family_exact_gene_match","local_family_hard_conflict","multireference_authoritative_rescue","toga_reading_frame_class_hint","toga_combined_gim_signal_count","toga_central_gim_exon_count","toga_intact_reading_frame_fraction","toga_sense_codon_fraction","cesar2_status","cesar2_exon_evidence_status","cesar2_frameshift_exon_count","cesar2_internal_stop_exon_count","cesar2_all_parsed_exons_intact","wide_synteny_status","wide_synteny_score","wide_synteny_supported","orthology_rescued","integrity_reason"] if c in integrity_df.columns]
        parts.append('<h3>Integrated per-species diagnostics</h3><div class="scroll">'+_v32_html_table(integrity_df,cols)+'</div>')
    if ce is not None and not ce.empty:
        cols=[c for c in ["species_key","assembly_accession","status","gene_mode_status","exon_evidence_status","parsed_exon_count","frameshift_exon_count","internal_stop_exon_count","clean_intact_exon_count","all_parsed_exons_intact"] if c in ce.columns]
        parts.append('<h3>CESAR2 realignment audit</h3><div class="scroll">'+_v32_html_table(ce,cols)+'</div>')
        if "parsed_exon_count" in ce.columns and pd.to_numeric(ce["parsed_exon_count"], errors="coerce").fillna(0).sum() == 0:
            parts.append('<div class="warn"><b>CESAR2 exon evidence unavailable:</b> whole-gene mode may have run, but zero exon projections were parsed. v3.20 treats this as missing evidence, never as evidence of zero damage.</div>')
    else:
        parts.append('<div class="warn"><b>CESAR2 unavailable/not parsed:</b> install the Hiller Lab CESAR2 <code>cesar</code> binary and rerun <code>--report-only</code> while cached genomes are available to add this independent evidence layer.</div>')
    if sy is not None and not sy.empty:
        cols=[c for c in ["species_key","status","upstream_symbols","downstream_symbols","consensus_upstream","consensus_downstream","neighbor_comparison_count","wide_synteny_score","wide_synteny_supported","wide_synteny_strong"] if c in sy.columns]
        parts.append('<h3>Broad neighboring-gene synteny</h3><div class="scroll">'+_v32_html_table(sy,cols)+'</div>')
    if rf is not None and not rf.empty:
        cols=[c for c in ["species_key","class_hint","central_gim_count","cesar2_central_frameshift_exon_count","combined_gim_signal_count","central_gim_exon_count","minimum_loss_exon_count","multi_exon_loss_criterion","intact_reading_frame_fraction","sense_codon_fraction","observed_sense_codon_fraction","central_sense_codon_fraction","central_loss_sense_codon_fraction","callable_codon_fraction","central_callable_codon_fraction","confirmed_deleted_codon_count"] if c in rf.columns]
        parts.append('<h3>Central-CDS reading-frame damage</h3><div class="scroll">'+_v32_html_table(rf,cols)+'</div>')
    if mr is not None and not mr.empty:
        cols=[c for c in ["species_key","reference_projection_count","same_primary_locus_count","same_primary_locus_fraction","informative_projection_count","intact_projection_count","disrupted_projection_count","intact_fraction","disrupted_fraction","consensus"] if c in mr.columns]
        parts.append('<h3>Independent multi-reference projection consensus</h3><div class="scroll">'+_v32_html_table(mr,cols)+'</div>')
    if iso is not None and not iso.empty:
        cols=[c for c in ["species_key","isoform_state","transcript_models_seen","accepted_transcript_count","intact_transcript_count","clean_intact_transcript_count"] if c in iso.columns]
        parts.append('<h3>All-isoform gene-level evidence</h3><div class="scroll">'+_v32_html_table(iso,cols)+'</div>')
    if cp is not None and not cp.empty:
        cols=[c for c in ["species_key","alternative_clean_copy_count","processed_pseudogene_like_count","nonprocessed_copy_candidate_count","processed_only_alternative_intact","copy_conflict"] if c in cp.columns]
        parts.append('<h3>Paralog/copy/processed-pseudogene audit</h3><div class="scroll">'+_v32_html_table(cp,cols)+'</div>')
    if gf is not None and not gf.empty:
        cols=[c for c in ["species_key","reference_anchor_count","selected_family_identity","best_nonprocessed_alternative_identity","gene_family_selected_support","gene_family_conflict","scored_copy_count"] if c in gf.columns]
        parts.append('<h3>Local gene-family/copy orthology audit</h3><div class="scroll">'+_v32_html_table(gf,cols)+'</div><p><a href="selection_and_timing/gene_family_orthology/local_copy_tree.nwk">local copy NJ tree</a> · <a href="selection_and_timing/gene_family_orthology/copy_scores.tsv">copy scores</a></p>')
    if gfa is not None and not gfa.empty:
        cols=[c for c in ["species_key","family_prefix","family_member_count","family_symbols","selected_candidate_annotated_symbol","selected_exact_gene_match","selected_wrong_family_member","alternative_exact_gene_candidate","hard_family_conflict","tree_file"] if c in gfa.columns]
        parts.append('<h3>Annotated local family assignment</h3><div class="scroll">'+_v32_html_table(gfa,cols)+'</div>')
    if cf is not None and not cf.empty:
        cols=[c for c in ["species_key","orthology_confidence_score","orthology_confidence","loss_evidence_score","loss_evidence_level","intact_evidence_score","intact_evidence_level","orthology_component_count","orthology_penalty"] if c in cf.columns]
        parts.append('<h3>Separated evidence confidence</h3><div class="scroll">'+_v32_html_table(cf,cols)+'</div>')
    if ur is not None and not ur.empty:
        cols=[c for c in ["species_key","final_state","toga_like_class_name","rescue_reason","rescue_action","assembly_resampling_recommended","raw_read_validation_recommended"] if c in ur.columns]
        parts.append('<h3>Reason-specific unresolved-species rescue plan</h3><div class="scroll">'+_v32_html_table(ur,cols)+'</div>')
    if rv is not None and not rv.empty:
        cols=[c for c in ["species_key","normalized_event_key","run_accession","depth","alt_count","alt_fraction","validation_status"] if c in rv.columns]
        parts.append('<h3>Automatic sampled raw-read allele validation</h3><div class="scroll">'+_v32_html_table(rv,cols)+'</div>')
    if sa is not None and not sa.empty:
        cols=[c for c in ["species_key","normalized_event_key","event_type","spliceai_class","expected_site_score","nearby_site_score","nearby_offset","loss_veto"] if c in sa.columns]
        parts.append('<h3>SpliceAI splice-site rescue audit</h3><div class="scroll">'+_v32_html_table(sa,cols)+'</div>')
    parts.append('<p><a href="tables/species_confidence_scores.tsv">confidence TSV</a> · <a href="selection_and_timing/gene_family_orthology/species_summary.tsv">gene-family TSV</a> · <a href="tables/unknown_rescue_plan.tsv">rescue-plan TSV</a> · <a href="tables/toga_style_reading_frame.tsv">TOGA-style reading-frame TSV</a> · <a href="tables/wide_locus_synteny.tsv">wide-synteny TSV</a> · <a href="selection_and_timing/cesar2/cesar2_status.tsv">CESAR2 status TSV</a> · <a href="selection_and_timing/multireference_projection/projection_summary.tsv">multi-reference projection TSV</a> · <a href="tables/isoform_aware_gene_state.tsv">isoform-aware TSV</a> · <a href="tables/paralog_copy_summary.tsv">copy audit TSV</a> · <a href="selection_and_timing/spliceai/spliceai_splice_audit.tsv">SpliceAI audit TSV</a></p></section>')
    return ''.join(parts)


def write_integrated_master_report(outdir: Path, gene: str, timing_report: Path, original_report: Path,
                                   structural_states: pd.DataFrame, consensus_states: pd.DataFrame,
                                   integrity_df: pd.DataFrame, refined_states: pd.DataFrame,
                                   reconciliation_df: pd.DataFrame, ancestral_locus_info: Dict[str, Any],
                                   event_alignment_df: pd.DataFrame, *, keep_intermediate_html: bool = False) -> Path:
    """Create the only user-facing HTML report, merging evidence, decision logic, and final states."""
    if not timing_report.exists():
        raise RuntimeError("Cannot build integrated report because the timing/evidence report was not created")
    text = timing_report.read_text(encoding="utf-8", errors="ignore")
    text = re.sub(r'<title>.*?</title>', f'<title>{html.escape(gene)} integrated gene-loss report</title>', text, count=1, flags=re.S)
    text = re.sub(r'<header><h1>.*?</h1>', f'<header><h1>{html.escape(gene)}: integrated gene-loss evidence report</h1>', text, count=1, flags=re.S)
    # Small extra styling used only by the master workflow / interactive event-tracking sections.
    text = text.replace('</style></head>', '.step{padding:10px 12px;margin:8px 0;border-left:4px solid #98a2b3;background:#fcfcfd}.finalstate{font-weight:800}.exonrow{display:flex;gap:8px;flex-wrap:wrap}.exonbox{width:145px;padding:10px;border-radius:7px;border:1px solid #ccd3db}.exonbox span{display:block;font-size:11px;margin-top:3px}.exon-good{background:#e9f7ef}.exon-low{background:#fff5d9}.exon-bad{background:#fdecec}.species h3{margin-bottom:6px}.small{font-size:11px;color:#52606d}.alnblock{overflow:auto;max-height:620px;background:#0b1220;color:#d8e2f0;padding:12px;border-radius:8px;font:11px/1.35 ui-monospace,SFMono-Regular,Consolas,monospace}.eventaln{border-top:1px solid #eaecf0;padding:12px 0}.eventaln:first-child{border-top:0}.species-aln{border:1px solid #eaecf0;border-radius:8px;padding:8px 10px;margin:8px 0}.aln-high{background:#d1fadf}.aln-medium{background:#fff2cc}.aln-low{background:#fecdca}.aln-unresolved{background:#f2f4f7}.gm-legend{display:flex;gap:18px;flex-wrap:wrap;margin:8px 0 12px}.gm-dot{display:inline-block;width:10px;height:10px;border-radius:999px;margin-right:6px;vertical-align:middle}.gm-scale,.gm-table{position:relative}.gm-scale{margin:6px 0 10px 220px;height:28px}.gm-scale-exon{position:absolute;top:0;height:22px;background:#dbeafe;border:1px solid #93c5fd;border-radius:5px;font-size:10px;line-height:22px;text-align:center;overflow:hidden;white-space:nowrap}.gm-row{display:flex;align-items:center;gap:10px;margin:10px 0}.gm-label{width:210px;font-size:12px;font-weight:600;line-height:1.25}.gm-label span{display:block;font-size:10px;font-weight:700;margin-top:2px}.gm-state-lost{color:#b42318}.gm-state-intact{color:#027a48}.gm-state-unknown{color:#b54708}.gm-track{position:relative;flex:1;min-height:38px}.gm-line{position:absolute;left:0;right:0;top:12px;height:2px;background:#98a2b3}.gm-exon{position:absolute;top:6px;height:14px;background:#175cd3;border-radius:4px;opacity:.25}.gm-event{position:absolute;top:1px;width:14px;height:22px;margin-left:-7px;border-radius:999px;border:2px solid #fff;box-shadow:0 0 0 1px rgba(16,24,40,.18);text-decoration:none}.gm-event span{position:absolute;top:23px;left:50%;transform:translateX(-50%);font-size:9px;color:#667085;white-space:nowrap}.gm-event-loss{background:#d92d20}.gm-event-veto{background:#f79009}.gm-event-uncertain{background:#7a5af8}.flash-focus{outline:3px solid #175cd3;outline-offset:4px;border-radius:10px}</style><script>function openGeneEvent(speciesId,eventId){var d=document.getElementById(speciesId);if(d){d.open=true;}var e=document.getElementById(eventId);if(e){e.scrollIntoView({behavior:"smooth",block:"start"});e.classList.add("flash-focus");setTimeout(function(){e.classList.remove("flash-focus");},2200);}return true;}</script></head>', 1)
    if 'href="#workflow"' not in text:
        text = text.replace('<div class="nav">', '<div class="nav"><a href="#workflow">Workflow</a><a href="#ancestral-locus">Ancestral locus</a><a href="#toga-diagnostics">TOGA/CESAR diagnostics</a><a href="#finalstates">Final states</a><a href="#gene-model">Gene model</a><a href="#event-alignments">Event alignments</a><a href="#reconciliation">Lesion reconciliation</a><a href="#species-detail">Detailed species evidence</a>', 1)
    if '<main class="wrap">' in text:
        text = text.replace('<main class="wrap">', '<main class="wrap">' + _integrated_workflow_html() + _ancestral_locus_master_html(ancestral_locus_info) + _toga_diagnostics_master_html(outdir, integrity_df), 1)

    state_table = _master_state_table(structural_states, consensus_states, integrity_df, refined_states)

    # The user-facing tree uses the integrated final state, while loss-origin inference above
    # still uses only hard direct states. This removes the misleading sea of orange UNKNOWN tips
    # without hiding whether a red LOST tip is direct or inherited.
    if refined_states is not None and not refined_states.empty:
        origins_master = _safe_read_tsv(outdir / "tables" / "gene_loss_origin_branches.tsv")
        catalog_master = _safe_read_tsv(outdir / "tables" / "event_catalog.tsv")
        tree_states = refined_states[[c for c in ["species_key","phylogeny_refined_state","phylogeny_refined_reason"] if c in refined_states.columns]].copy()
        if not tree_states.empty:
            tree_states["gene_state"] = tree_states["phylogeny_refined_state"].astype(str).map(lambda x: x if x in {"LOST","INTACT"} else "UNKNOWN")
            tree_states["state_reason"] = tree_states.get("phylogeny_refined_reason", "")
            integrated_svg = _v32_primary_tree_svg(outdir, tree_states, origins_master, catalog_master)
            integrated_tree_section = (
                '<section id="tree" class="card"><h2>Integrated phylogenetic tree: final biological state</h2>'
                '<div class="legend"><span><i class="dot" style="background:#039855"></i>INTACT</span>'
                '<span><i class="dot" style="background:#d92d20"></i>LOST (direct or robustly inherited)</span>'
                '<span><i class="dot" style="background:#f79009"></i>UNRESOLVED / CONFLICT</span>'
                '<span><b style="color:#175cd3">GL###</b> independently reconstructed loss branch</span></div>'
                '<p class="muted">Tree colors use the integrated final state. Loss-origin inference itself was performed earlier using only hard direct tip states. See the state table for provenance and confidence.</p>'
                f'<div class="treebox">{integrated_svg}</div></section>'
            )
            text = re.sub(r'<section id="tree".*?</section>', integrated_tree_section, text, count=1, flags=re.S)
            final_vals = refined_states.get("phylogeny_refined_state", pd.Series(dtype=str)).astype(str)
            n_lost = int((final_vals == "LOST").sum()); n_intact = int((final_vals == "INTACT").sum())
            n_unresolved = int((~final_vals.isin(["LOST","INTACT"])).sum())
            text = re.sub(
                r'<div class="metric"><b>\d+/\d+</b>PRIMARY species LOST<small>.*?</small></div>',
                f'<div class="metric"><b>{n_lost}/{len(refined_states)}</b>FINAL integrated LOST<small>{n_intact} intact; {n_unresolved} unresolved/conflict; direct-vs-inherited provenance retained</small></div>',
                text, count=1, flags=re.S
            )
    final_html = ['<section id="finalstates" class="card"><h2>Single species-state table</h2>',
                  '<p>This table is the recommended place to read species conclusions. The left columns show intermediate evidence layers; <b>Final refined state</b> is the integrated biological interpretation; <b>hard/direct state</b> remains separate so inherited and directly observed loss are never conflated.</p>']
    if not state_table.empty:
        cols=[c for c in ["species_key","panel_role","panel_suborder","structural_screen","toga_like_class_name","orthology_confidence_score","orthology_confidence","loss_evidence_score","intact_evidence_score","gene_family_selected_support","gene_family_conflict","hard_inference_state","phylogeny_refined_state","phylogeny_refined_confidence","phylogeny_refined_provenance","robust_inherited_loss_origin_count","multireference_projection_consensus","multireference_projection_informative_count","multireference_projection_same_locus_fraction","isoform_state","isoform_intact_transcript_count","copy_conflict","effective_copy_conflict","copy_processed_only_alternative_intact","local_family_exact_gene_match","local_family_hard_conflict","multireference_authoritative_rescue","ancestral_alignment_loss_veto_event_count","ancestral_alignment_high_quality_event_count","ancestral_alignment_low_quality_event_count","cross_species_loss_veto_event_count","cross_species_lineage_specific_event_count","gene_level_loss_veto_event_count","gene_level_compensating_indel_event_count","gene_level_outgroup_single_lesion_conflict","structural_reason","integrity_reason","hard_state_reason","phylogeny_refined_reason"] if c in state_table.columns]
        final_html.append('<div class="scroll">'+_v32_html_table(state_table,cols)+'</div>')
    aux_links = ['<a href="tables/final_species_gene_state.tsv">final species state TSV</a>', '<a href="tables/cross_species_lesion_reconciliation.tsv">cross-species reconciliation TSV</a>', '<a href="tables/gene_level_event_safeguards.tsv">gene-level safeguards TSV</a>']
    if (outdir / 'tables' / 'unknown_state_resampling.tsv').exists():
        aux_links.append('<a href="tables/unknown_state_resampling.tsv">late unresolved-species resampling TSV</a>')
    final_html.append('<p>' + ' · '.join(aux_links) + '</p></section>')
    final_section=''.join(final_html)
    species_order = list(state_table["species_key"].astype(str)) if not state_table.empty and "species_key" in state_table.columns else []
    gene_model_section = _gene_model_overview_html(outdir, event_alignment_df, species_order, state_table)
    event_alignment_section = _event_alignment_master_html(event_alignment_df, species_order)
    if '<section id="tree"' in text:
        text=text.replace('<section id="tree"', final_section + gene_model_section + event_alignment_section + '<section id="tree"',1)
    else:
        text=text.replace('</main>',final_section + gene_model_section + event_alignment_section + '</main>',1)

    rec_html=['<section id="reconciliation" class="card"><h2>Close-relative lesion and flanking-region reconciliation</h2>',
              '<p>For each disruptive event, the pipeline compares the closest available relatives at the same reference-coordinate locus. Left/right flanks must be sufficiently informative and conserved before a presence/absence difference is interpreted. A shared lesion in an independently intact-like relative is a <b>causal veto</b>, not evidence that both species are lost.</p>']
    if reconciliation_df is None or reconciliation_df.empty:
        rec_html.append('<p>No informative close-relative reconciliation records were available.</p>')
    else:
        useful=reconciliation_df[reconciliation_df.reconciliation_status.astype(str)!="UNRESOLVED"].copy() if "reconciliation_status" in reconciliation_df.columns else reconciliation_df.copy()
        cols=[c for c in ["species_key","normalized_event_key","event_type","event_evidence_level","loss_support_event","reconciliation_status","shared_relatives","intact_like_carriers","callable_absent_relatives","left_flank_identity_min","right_flank_identity_min","informative_flank_bases_min","min_flank_identity","loss_veto","tier_boost","reason"] if c in useful.columns]
        rec_html.append('<div class="scroll">'+_v32_html_table(useful,cols)+'</div>')
        # Explicitly surface the hippopotamid comparison when those species are in the panel.
        hipmask = pd.Series(False, index=reconciliation_df.index)
        for c in ["species_key","shared_relatives","intact_like_carriers","callable_absent_relatives","unresolved_relatives"]:
            if c in reconciliation_df.columns:
                hipmask = hipmask | reconciliation_df[c].astype(str).str.contains('Hippopotamus amphibius|Hexaprotodon liberiensis', regex=True, na=False)
        hip = reconciliation_df[hipmask].copy()
        if not hip.empty:
            rec_html.append('<h3>Hippopotamidae discrepancy audit</h3><p>The rows below determine whether an apparent <i>Hippopotamus</i>/<i>Hexaprotodon</i> difference is a true lineage-specific lesion or the same allele seen in both species. Opposite hard calls are allowed only when the lesion evidence itself differs after this flank-aware comparison.</p>')
            hcols=[c for c in ["species_key","normalized_event_key","event_evidence_level","loss_support_event","reconciliation_status","shared_relatives","intact_like_carriers","callable_absent_relatives","left_flank_identity_min","right_flank_identity_min","informative_flank_bases_min","min_flank_identity","reason"] if c in hip.columns]
            rec_html.append('<div class="scroll">'+_v32_html_table(hip,hcols)+'</div>')
    rec_html.append('</section>')
    rec_section=''.join(rec_html)
    if '<section id="integrity"' in text:
        text=text.replace('<section id="integrity"',rec_section+'<section id="integrity"',1)
    elif '<section id="species"' in text:
        text=text.replace('<section id="species"',rec_section+'<section id="species"',1)
    else:
        text=text.replace('</main>',rec_section+'</main>',1)

    detail=_extract_original_species_detail(original_report)
    if detail:
        if '<section id="methods"' in text:
            text=text.replace('<section id="methods"',detail+'<section id="methods"',1)
        else:
            text=text.replace('</main>',detail+'</main>',1)

    # Make old report links self-contained because intermediate HTML is deleted by default.
    text = re.sub(r'href="report\.html#species-([^"]+)"', r'href="#detail-species-\1"', text)
    text = text.replace('<a href="msa_event_consensus_report.html">multi-species event MSA report</a> · ', '')
    text = text.replace('<a href="event_evidence_report.html">event evidence report</a> · ', '')
    text = text.replace('Original exon/locus evidence report', 'Detailed exon/locus evidence below')

    master = outdir / "gene_loss_master_report.html"
    master.write_text(text, encoding="utf-8")
    if not keep_intermediate_html:
        for q in [outdir/"report.html", outdir/"gene_loss_timing_report.html", outdir/"event_evidence_report.html", outdir/"msa_event_consensus_report.html"]:
            if q != master:
                q.unlink(missing_ok=True)
    return master

def cetacean_main(argv: Optional[Sequence[str]] = None):
    args = cetacean_parse_args(argv)
    gene = safe_name(args.gene.upper())
    outdir = (args.out_root / gene).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    cache_root = args.cache_root.expanduser().resolve()
    cache_root.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(
        level=getattr(logging, args.log_level), format="%(asctime)s %(levelname)s %(message)s",
        handlers=[logging.StreamHandler(sys.stderr), logging.FileHandler(outdir / "pipeline.log")], force=True,
    )
    logging.info("Cetacean gene-loss pipeline v%s | gene=%s", VERSION, args.gene)

    datasets_exe = require_exe("datasets", required=not args.report_only)
    blastn_exe = require_exe("blastn", required=not (args.report_only or args.panel_only))
    codeml_exe = require_exe("codeml", required=False) if not args.panel_only else None
    hyphy_exe = None if (args.panel_only or args.skip_hyphy_relax) else _find_hyphy_exe()
    macse_exe = None if (args.panel_only or args.skip_macse) else _find_macse_exe(args.macse_exe or None)
    cesar2_exe = None if (args.panel_only or args.skip_cesar2) else _find_cesar2_exe(args.cesar2_exe or None)
    miniprot_exe = None if (args.panel_only or args.skip_miniprot or args.report_only) else _find_miniprot_exe(args.miniprot_exe or None)
    args.resolved_miniprot_exe = miniprot_exe
    args.resolved_cesar2_exe = cesar2_exe
    if not args.panel_only:
        if hyphy_exe:
            logging.info("HyPhy executable: %s", hyphy_exe)
        elif not args.skip_hyphy_relax:
            logging.warning("HyPhy not found on PATH; RELAX layer will be written as NOT_RUN. Install HyPhy and rerun --report-only.")
        if macse_exe:
            logging.info("MACSE executable: %s", macse_exe)
        elif not args.skip_macse:
            logging.warning("MACSE not found on PATH. The v3.12 RELAX layer will not use the older projection alignment unless --allow-projection-relax-fallback is explicitly supplied.")
        if miniprot_exe:
            logging.info("miniprot executable: %s", miniprot_exe)
        elif not args.skip_miniprot and not args.report_only:
            logging.warning("miniprot not found on PATH; v3.15 will retain conservative event calls, but candidate indels cannot receive the full protein-to-genome validation tier.")
    if datasets_exe:
        try:
            cp = subprocess.run([datasets_exe, "--version"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, check=False, timeout=15)
            logging.info("NCBI Datasets CLI: %s", (cp.stdout or "unknown version").strip().replace("\n", " | "))
        except Exception as e:
            logging.debug("Could not obtain datasets --version: %s", e)
    repeatmasker_exe = None if args.no_repeatmasker else require_exe("RepeatMasker", required=False)

    panel_local = outdir / "inputs" / "selected_species_panel.tsv"
    if args.report_only:
        if not panel_local.exists():
            raise RuntimeError("--report-only requires inputs/selected_species_panel.tsv from a completed run")
        panel = pd.read_csv(panel_local, sep="\t").fillna("")
        if "Panel Analysis Tier" not in panel.columns:
            logging.warning("This run predates the tiered panel. Treating all existing species as PRIMARY; rerun --refresh-panel for v3.1 behavior.")
            panel["Panel Analysis Tier"] = "PRIMARY"
    else:
        panel = select_or_load_cetacean_panel(cache_root, datasets_exe, refresh=args.refresh_panel)
        panel_local.parent.mkdir(parents=True, exist_ok=True)
        panel.to_csv(panel_local, sep="\t", index=False)

    primary_panel, validation_panel = _split_panel_tiers(panel)
    if primary_panel.empty:
        raise RuntimeError("Tiered panel contains no PRIMARY genomes")

    if args.panel_only:
        role_counts = primary_panel["Panel Role"].value_counts().to_dict() if "Panel Role" in primary_panel.columns else {}
        sub_counts = primary_panel["Panel Suborder"].value_counts().to_dict() if "Panel Suborder" in primary_panel.columns else {}
        val_clades = validation_panel["Panel Clade"].value_counts().to_dict() if not validation_panel.empty else {}
        logging.info(
            "Panel preflight PASSED: %d total | PRIMARY=%d VALIDATION=%d | PRIMARY roles=%s | PRIMARY suborders=%s | validation clades=%s",
            len(panel), len(primary_panel), len(validation_panel), role_counts, sub_counts, val_clades,
        )
        print(panel_local)
        return

    # Two trees are deliberate. The evidence tree includes validation-only branches so the
    # original comparative report can show them. The primary tree is the only topology used
    # for the formal stem-loss call and PAML/Meredith inference.
    evidence_tree_path = build_cetacean_analysis_tree(panel, outdir / "species_tree.newick")
    primary_tree_path = build_cetacean_analysis_tree(primary_panel, outdir / "primary_species_tree.newick")

    # Build reference panel only from PRIMARY terrestrial relatives. A validation-grade
    # outgroup must never become the coordinate anchor for disruption calls.
    if args.report_only:
        if not (outdir / "reference_exons.fa").exists():
            raise RuntimeError("--report-only requires reference_exons.fa")
        refs = {"primary_exons": outdir / "reference_exons.fa", "discovery_queries": outdir / "references" / "discovery_queries.fa"}
    else:
        taxon_info = resolve_taxon("Cetacea", datasets_exe)
        explicit_refs = [x for x in [
            _tip_for_slot(primary_panel, "land_hippo_common"), _tip_for_slot(primary_panel, "land_hippo_pygmy"),
            _tip_for_slot(primary_panel, "land_bovid"), _tip_for_slot(primary_panel, "land_suina")
        ] if x]
        refs = select_reference_panel(args.gene, taxon_info, primary_panel, datasets_exe, outdir,
                                      num_references=max(3, int(getattr(args, "multiref_projection_count", 5))),
                                      candidate_species=max(10, int(getattr(args, "multiref_projection_count", 5)) + 5), explicit_species=explicit_refs)

    ref_exons, ref_cds = load_reference_exons(Path(refs["primary_exons"]))
    if len(ref_cds) % 3:
        raise RuntimeError("Primary reference CDS is not in-frame")
    panel.to_csv(outdir / "targets_used.tsv", sep="\t", index=False)
    primary_panel.to_csv(outdir / "inputs" / "primary_species_panel.tsv", sep="\t", index=False)
    validation_panel.to_csv(outdir / "inputs" / "validation_species_panel.tsv", sep="\t", index=False)

    # Small NCBI gene packages provide an independent annotation/orthology sanity layer.
    # They are cached per gene/species and reused by --report-only.  The primary reference
    # GeneID also lets us recover species orthologs whose current symbol is LOC/legacy.
    primary_gid = None
    if isinstance(refs, dict):
        primary_gid = _as_int((refs.get("primary", {}) or {}).get("gene_id"))
    if primary_gid is None and (outdir / "run_metadata.json").exists():
        try:
            primary_gid = _as_int((json.loads((outdir / "run_metadata.json").read_text()).get("primary_reference", {}) or {}).get("gene_id"))
        except Exception:
            primary_gid = None
    ortholog_gene_ids: Dict[str, int] = {}
    if primary_gid and datasets_exe and not args.skip_annotation_audit:
        for rr in _gene_summary_rows(primary_gid, datasets_exe, ortholog_all=True):
            bb = _gene_summary_brief(rr)
            if bb.get("gene_id"):
                if bb.get("taxname"):
                    ortholog_gene_ids[species_key(str(bb["taxname"]))] = int(bb["gene_id"])
                if bb.get("tax_id"):
                    ortholog_gene_ids[f"taxid:{int(bb['tax_id'])}"] = int(bb["gene_id"])
    annotation_df = prepare_species_annotation_packages(
        args.gene, panel, datasets_exe, outdir,
        force=bool(args.force_annotation_audit), enabled=not bool(args.skip_annotation_audit),
        ortholog_gene_ids=ortholog_gene_ids,
        gff_cache_root=cache_root,
        gff_exception_audit=not bool(args.skip_gff_exception_audit)
    )
    annotation_query_map = {
        str(r.get("species_key", "")): str(r.get("annotation_query_fasta", ""))
        for r in annotation_df.to_dict(orient="records")
        if r.get("annotation_query_fasta")
    }

    if not args.report_only:
        adict = _analysis_namespace_for_cetacean(args, outdir, refs, blastn_exe, datasets_exe)
        refser = [asdict(e) for e in ref_exons]
        scratch = cache_root / "scratch"
        analysis_panel = primary_panel if args.skip_validation_genomes else panel
        rows = analysis_panel.to_dict(orient="records")
        for i, row in enumerate(rows, 1):
            acc = str(row["Assembly Accession"])
            sp = str(row["Species Key"])
            tier = str(row.get("Panel Analysis Tier", "PRIMARY"))
            analysis_json = outdir / "assemblies" / safe_name(acc) / "analysis.json"
            if args.resume and analysis_json.exists():
                try:
                    old = json.loads(analysis_json.read_text())
                    if (old.get("status") in {"ok", "no_primary_reference_hit", "no_blast_hit"} and
                        old.get("target_cds_reference_projection", "") and
                        old.get("analysis_schema_version") == ANALYSIS_SCHEMA_VERSION):
                        logging.info("[%d/%d] resume %s | %s | %s", i, len(rows), acc, sp, tier)
                        continue
                    elif old.get("status") in {"ok", "no_primary_reference_hit", "no_blast_hit"}:
                        logging.info("[%d/%d] reanalyze legacy schema %s | %s | %s", i, len(rows), acc, sp, tier)
                except Exception:
                    pass
            logging.info("[%d/%d] %s | %s | %s", i, len(rows), acc, sp, tier)
            ensure_disk_headroom(cache_root, _as_int(row.get("Total Sequence Length")), args.min_free_space_gb)
            gz = ensure_shared_compressed_genome(row, cache_root, datasets_exe)
            ensure_disk_headroom(scratch, _as_int(row.get("Total Sequence Length")), args.min_free_space_gb)
            try:
                fna = materialize_genome(gz, scratch, acc)
            except CorruptGenomeCacheError as e:
                # A filesystem/cache corruption can occur after an earlier successful run.
                # Repair only this accession and retry once; all other cached genomes remain untouched.
                logging.warning("%s", e)
                logging.warning("Invalidating and re-downloading only assembly %s", acc)
                gz = ensure_shared_compressed_genome(row, cache_root, datasets_exe, force_refresh=True)
                fna = materialize_genome(gz, scratch, acc)
            try:
                one_adict = dict(adict)
                one_adict["species_annotation_query"] = annotation_query_map.get(sp, "")
                if analysis_json.exists():
                    try:
                        prior = json.loads(analysis_json.read_text())
                        if not prior.get("target_cds_reference_projection"):
                            one_adict["resume"] = False
                    except Exception:
                        one_adict["resume"] = False
                analyze_assembly(row, one_adict, refser, ref_cds, {acc: str(fna)})
            finally:
                fna.unlink(missing_ok=True)
                for suffix in [".fai", ".nhr", ".nin", ".nsq"]:
                    Path(str(fna) + suffix).unlink(missing_ok=True)

    write_cache_inventory(outdir, panel, cache_root)

    run_meta = {
        "pipeline_version": VERSION, "gene": args.gene, "taxon": "Cetacea",
        "taxon_name": "Cetacea",
        "tree_source": "fixed high-level cetartiodactyl/cetacean topology with PRIMARY/VALIDATION separation",
        "evidence_tree": str(evidence_tree_path), "primary_inference_tree": str(primary_tree_path),
        "panel_version": CETACEAN_PANEL_VERSION,
        "panel_manifest": str(panel_local),
        "primary_species_count": len(primary_panel), "validation_species_count": len(validation_panel),
        "validation_genomes_analyzed": not args.skip_validation_genomes,
        "shared_cache": str(cache_root),
        "primary_reference": (refs.get("primary", {}) if isinstance(refs, dict) else {}),
        "reference_manifest": (refs.get("manifest", []) if isinstance(refs, dict) else []),
        "storage_policy": {
            "persistent": "one gzip-compressed genome FASTA per frozen assembly, shared across genes",
            "per_gene": "BLAST/event/locus outputs plus reconstructed CDS; uncompressed genome scratch deleted after each species",
            "gene_package_zips_retained": False, "genome_download_zips_retained": False,
        },
        "inference_policy": {
            "PRIMARY": "multi-species ortholog MSA event adjudication, ancestral-state inference, exact stem-event mapping, codon alignment, PAML and Meredith timing",
            "VALIDATION": "independent event/gene-state corroboration only; excluded from formal omega/timing estimates",
        },
        "absolute_age_calibration_ma": {
            "Whippomorpha": args.whippomorpha_age_ma, "Cetacea": args.cetacea_age_ma,
            "citation_note": "McGowen et al. 2020 Systematic Biology mean divergence-time estimates; command-line overridable",
        },
        "event_msa_policy": {
            "method":"dedicated MACSE ortholog MSA with non-cetacean ancestral anchors and explicit primary-reference coordinate anchor",
            "minimum_intact_outgroups":args.msa_min_intact_outgroups,
            "minimum_multireference_agreement":args.msa_min_multiref_agreement,
            "minimum_flank_identity":args.msa_min_flank_identity,
            "minimum_clade_purity":args.msa_min_clade_purity,
            "promotion_rule":"MSA is corroborative: E2->E3 requires independent genomic support; E3/E4 are never downgraded merely for MSA non-support",
        },
        "ancestral_locus_policy": {
            "schema": ANCESTRAL_LOCUS_SCHEMA,
            "enabled": not args.skip_ancestral_locus_refinement,
            "minimum_anchor_bases": args.ancestral_min_anchor_bases,
            "minimum_consensus_fraction": args.ancestral_min_consensus_fraction,
            "event_window_nt": args.event_alignment_window_nt,
            "minimum_flank_bases": args.event_alignment_min_flank_bases,
            "high_identity": args.event_alignment_high_identity,
            "medium_identity": args.event_alignment_medium_identity,
            "minimum_callable_fraction": args.event_alignment_min_callable_fraction,
            "principle": "reconstruct a conservative aligned ancestral coding-locus proxy from multiple intact references and require reliable two-sided event windows before alignment-derived frameshifts can drive loss",
        },
        "v3_19_precision_layers": {
            "multireference_projection": {"enabled": not args.skip_multiref_projection, "max_references": args.multiref_projection_count, "minimum_informative": args.multiref_min_informative, "consensus_fraction": args.multiref_consensus_fraction},
            "spliceai": {"enabled": not args.skip_spliceai, "context_flank": args.spliceai_context_flank, "rescue_threshold": args.spliceai_rescue_threshold, "nearby_window": args.spliceai_nearby_window, "policy":"rescue/veto only; never promotes loss"},
            "isoform_aware": {"enabled": not args.skip_isoform_aware, "policy":"gene is not called lost merely because one transcript is broken when a clean alternative protein-coding isoform survives"},
            "copy_audit": {"enabled": not args.skip_copy_audit, "processed_copy_max_span_ratio": args.processed_copy_max_span_ratio, "policy":"compact processed-pseudogene-like alternatives do not automatically create a paralog conflict"},
        },
        "cross_species_reconciliation_policy": {
            "schema": CROSS_SPECIES_RECONCILIATION_SCHEMA,
            "enabled": not args.skip_cross_species_reconciliation,
            "flank_window_nt": args.cross_species_flank_window,
            "minimum_flank_identity": args.cross_species_min_flank_identity,
            "minimum_informative_flank_bases": args.cross_species_min_flank_bases,
            "principle": "shared lesions in intact-like close relatives are causal vetoes; callable absence across conserved flanks supports lineage specificity but never validates a raw gap without local genomic evidence",
        },
        "gene_level_safeguard_policy": {
            "schema": GENE_LEVEL_SAFEGUARD_SCHEMA,
            "maximum_short_compensating_indel_span_nt": args.compensating_indel_max_span,
            "joint_intact_min_locus_identity": args.joint_intact_min_locus_identity,
            "principle": "nearby opposite-signed frameshift candidates that restore frame locally cannot drive pseudogene calls; a single replicated terrestrial/hippo lesion that conflicts with a complete concordant coding model remains CONFLICT until reads/transcripts or a second disabling lesion resolve it; final biological states may use robust irreversible ancestry while direct states remain separately auditable",
        },
        "cesar2_policy": {
            "schema": CESAR2_QC_SCHEMA_VERSION,
            "enabled": not args.skip_cesar2,
            "executable": cesar2_exe or "",
            "query_flank_nt": args.cesar2_query_flank,
            "gene_flank_nt": args.cesar2_gene_flank,
            "principle": "CESAR2 is an independent reading-frame/splice-aware realigner; clean CESAR2 exon reconstruction can veto an alignment-derived frameshift as a loss signal, but cannot erase a genuinely replicated genomic allele",
        },
        "wide_locus_synteny_policy": {
            "schema": WIDE_SYNTENY_SCHEMA_VERSION,
            "enabled": not args.skip_wide_synteny,
            "flank_nt": args.wide_synteny_flank,
            "neighbors_each_side": args.wide_synteny_neighbors,
            "principle": "neighboring annotated genes over a broad genomic window provide orthology evidence independent of coding-sequence similarity",
        },
        "toga_style_reading_frame_policy": {
            "schema": READING_FRAME_SCHEMA_VERSION,
            "central_fraction": args.toga_central_fraction,
            "lost_max_intact_frame_fraction": args.toga_lost_max_intact_frame,
            "sense_codon_lost_threshold": args.toga_sense_lost_threshold,
            "sense_codon_uncertain_threshold": args.toga_sense_ul_threshold,
            "principle": "central-CDS GIMs must be distributed across multiple coding exons (or satisfy the large-exon exception), and extensive frame-preserving deletion is judged by retained sense-codon fraction",
        },
        "integrated_final_state_policy": {
            "minimum_direct_lost_tips": args.integrated_loss_min_direct_tips,
            "minimum_child_lineages_with_loss": args.integrated_loss_min_child_lineages,
            "principle": "a final inherited LOST call requires a formally accepted irreversible loss, multiple hard LOST tips in independent child lineages, no hard INTACT descendant, and an intact outside anchor; direct evidence remains a separate column",
        },
    }
    (outdir / "run_metadata.json").write_text(json.dumps(run_meta, indent=2, default=str))

    # v3.8 adjudicates individual lesions before aggregation/reporting. Annotation/locus
    # concordance is attached first, then exact normalized events are polarized with multiple
    # high-confidence intact outgroups. The updated event dossiers are persisted so every
    # downstream table/report sees the same evidence tier.
    tables = outdir / "tables"; tables.mkdir(parents=True, exist_ok=True)
    results = load_existing_results(outdir)
    reset_n = reset_pre_msa_event_evidence(results)
    if reset_n:
        logging.info("v3.17 restored %s event tier(s) from primary evidence before comparative refinement", reset_n)
        persist_result_updates(outdir, results)
    annotation_concordance = attach_annotation_and_orf_qc(results, annotation_df)
    if not annotation_concordance.empty:
        annotation_concordance.to_csv(tables / "species_annotation_audit.tsv", sep="\t", index=False)
    isoform_evidence_df = build_isoform_aware_gene_evidence(annotation_df, results, outdir, enabled=not bool(args.skip_isoform_aware))
    event_adjudication_df = apply_cross_species_event_polarization(results, annotation_concordance, panel)
    if not event_adjudication_df.empty:
        event_adjudication_df.to_csv(tables / "event_adjudication.tsv", sep="\t", index=False)

    # Target the remaining ambiguous species with an independent same-species assembly when one
    # exists. This is the only path to E4_REPLICATED without raw-read evidence. It runs before
    # formal MACSE/ancestral inference so replicated lesions can resolve annotation conflicts.
    alt_validation_df = pd.DataFrame()
    if (not args.report_only) and int(getattr(args, "alternate_assembly_validation", 0)) > 0:
        pre_states = species_gene_states(results, primary_panel)
        alt_targets = set(pre_states.loc[pre_states.gene_state == "UNKNOWN", "species_key"].astype(str)) if not pre_states.empty else set()
        for rr in results:
            sp = str(rr.get("species_key", ""))
            if sp not in set(primary_panel["Species Key"].astype(str)):
                continue
            if any(truthy(e.get("gene_disrupting")) and _event_evidence_rank(e.get("event_evidence_level")) >= 2 and not truthy(e.get("loss_support_event")) for e in (rr.get("events", []) or [])):
                alt_targets.add(sp)
        if alt_targets:
            alt_validation_df = run_alternate_assembly_replication(
                outdir, sorted(alt_targets), primary_panel, results, args, cache_root, datasets_exe,
                adict, refser, ref_cds, annotation_query_map,
                max_per_species=int(getattr(args, "alternate_assembly_validation", 1)),
            )
            if not alt_validation_df.empty:
                alt_validation_df.to_csv(tables / "alternate_assembly_validation.tsv", sep="\t", index=False)
                # E4 upgrades may change the cross-species event summary/polarization.
                event_adjudication_df = apply_cross_species_event_polarization(results, annotation_concordance, panel)
                if not event_adjudication_df.empty:
                    event_adjudication_df.to_csv(tables / "event_adjudication.tsv", sep="\t", index=False)

    # Build one ortholog MSA that serves three related but separate purposes: ordinary
    # multi-species event corroboration, conservative multi-reference ancestral coding-locus
    # reconstruction, and explicit event-window alignment QC for every disruptive event.
    msa_event_info = {}; msa_event_refinement = pd.DataFrame()
    ancestral_locus_info = {}; event_alignment_df = pd.DataFrame()
    need_event_msa = (not args.skip_msa_event_refinement) or (not args.skip_ancestral_locus_refinement)
    if need_event_msa and macse_exe:
        try:
            msa_event_info = build_event_consensus_msa(outdir, ref_cds, results, annotation_concordance, panel, macse_exe,
                                                       max_refine_iter=args.macse_max_refine_iter)
            anchor_n = int((msa_event_info.get("status",{}) or {}).get("intact_outgroup_count",0))
            if not args.skip_msa_event_refinement:
                if anchor_n >= int(args.msa_min_intact_outgroups):
                    msa_event_refinement = refine_events_with_multispecies_msa(
                        outdir, results, ref_cds, msa_event_info, primary_tree_path,
                        min_intact_outgroups=args.msa_min_intact_outgroups,
                        min_multiref_agreement=args.msa_min_multiref_agreement,
                        min_flank_identity=args.msa_min_flank_identity,
                        min_clade_purity=args.msa_min_clade_purity,
                        window_nt=args.msa_event_window_nt)
                    write_msa_event_consensus_report(outdir, msa_event_refinement, msa_event_info)
                else:
                    logging.warning("MSA event refinement skipped: only %s high-confidence intact outgroups; need %s",
                                    anchor_n, args.msa_min_intact_outgroups)

            # First polarization pass after the ordinary MSA layer.
            event_adjudication_df = apply_cross_species_event_polarization(results, annotation_concordance, panel)
            if not event_adjudication_df.empty:
                event_adjudication_df.to_csv(tables / "event_adjudication.tsv", sep="\t", index=False)

            if not args.skip_ancestral_locus_refinement:
                ancestral_locus_info = build_multireference_ancestral_locus(
                    outdir, ref_cds, msa_event_info,
                    min_anchor_bases=args.ancestral_min_anchor_bases,
                    min_consensus_fraction=args.ancestral_min_consensus_fraction,
                )
                if str((ancestral_locus_info.get("status",{}) or {}).get("status","")) == "COMPLETED":
                    event_alignment_df = build_event_window_alignment_quality(
                        outdir, results, ref_cds, msa_event_info, ancestral_locus_info,
                        window_nt=args.event_alignment_window_nt,
                        min_flank_bases=args.event_alignment_min_flank_bases,
                        high_identity=args.event_alignment_high_identity,
                        medium_identity=args.event_alignment_medium_identity,
                        min_callable_fraction=args.event_alignment_min_callable_fraction,
                        min_multiref_agreement=args.msa_min_multiref_agreement,
                    )
                    # The alignment-quality pass may install a causal veto on a real-but-poorly
                    # contextualized allele. Re-polarize so later reloads/report-only runs see one
                    # internally consistent event evidence state.
                    event_adjudication_df = apply_cross_species_event_polarization(results, annotation_concordance, panel)
                    if not event_adjudication_df.empty:
                        event_adjudication_df.to_csv(tables / "event_adjudication.tsv", sep="\t", index=False)
        except Exception as e:
            logging.error("Multi-reference MSA/ancestral-locus refinement failed: %s", e)
            mdir=outdir/"selection_and_timing"/"macse_event_consensus"; mdir.mkdir(parents=True,exist_ok=True)
            pd.DataFrame([{"status":"ERROR","schema":MSA_EVENT_SCHEMA,"reason":f"{type(e).__name__}: {e}"}]).to_csv(mdir/"status.tsv",sep="\t",index=False)
            if not args.skip_ancestral_locus_refinement:
                adir=outdir/"selection_and_timing"/"ancestral_locus"; adir.mkdir(parents=True,exist_ok=True)
                pd.DataFrame([{"status":"ERROR","schema":ANCESTRAL_LOCUS_SCHEMA,"reason":f"{type(e).__name__}: {e}"}]).to_csv(adir/"status.tsv",sep="\t",index=False)
    elif need_event_msa and not macse_exe:
        logging.warning("MACSE is required for multi-reference ancestral locus/event-window alignment refinement; layer not run.")

    # v3.17: independent CESAR2 coding-exon realignment.  This runs on the already selected
    # orthologous locus and can veto an alignment-derived frameshift as a causal loss signal when
    # CESAR2 reconstructs a clean coding exon.  The underlying variant remains in the audit trail.
    cesar2_audit_df = run_cesar2_posthoc_for_results(
        results, ref_exons, cesar2_exe, outdir,
        panel=panel, cache_root=cache_root, datasets_exe=datasets_exe,
        exon_flank=args.cesar2_query_flank,
        gene_flank=args.cesar2_gene_flank,
        enabled=not bool(args.skip_cesar2),
    )
    if cesar2_exe:
        logging.info("CESAR2 gene-aware audit completed for %s exon projection(s)", len(cesar2_audit_df))
    elif not args.skip_cesar2:
        logging.warning("CESAR2 executable not found; v3.17 will keep the layer as unavailable and rely on MACSE/miniprot/ancestral QC.")
    # CESAR2 may have installed an event-level causal veto; synchronize polarization before the
    # close-relative pass so a vetoed gap cannot be re-promoted downstream.
    event_adjudication_df = apply_cross_species_event_polarization(results, annotation_concordance, panel)
    if not event_adjudication_df.empty:
        event_adjudication_df.to_csv(tables / "event_adjudication.tsv", sep="\t", index=False)

    # v3.17: broad neighboring-gene synteny around the selected locus.  This is orthogonal to
    # within-gene exon-chain coherence and helps distinguish the true ortholog from a local paralog.
    wide_synteny_df = build_wide_locus_synteny(
        results, panel, args.gene, datasets_exe, cache_root, outdir,
        flank=args.wide_synteny_flank,
        n_neighbors=args.wide_synteny_neighbors,
        enabled=not bool(args.skip_wide_synteny),
    )

    # v3.19: project several independently QC-passed reference transcript models into each target
    # genome. Agreement across references is used as orthology/intactness support, never as a
    # substitute for exact lesion validation.
    multiref_projection_df, multiref_projection_summary_df = run_multireference_projection_consensus(
        results, panel, outdir, cache_root, datasets_exe, blastn_exe,
        max_references=args.multiref_projection_count,
        min_informative=args.multiref_min_informative,
        consensus_fraction=args.multiref_consensus_fraction,
        max_locus_gap=2_000_000, threads=args.blast_threads,
        enabled=not bool(args.skip_multiref_projection),
    )

    # v3.19: use SpliceAI only as a provisional splice-event rescue/veto layer. A predicted
    # expected/nearby splice site may suppress a motif-only loss signal; lack of a prediction is
    # never allowed to create a hard loss call.
    spliceai_audit_df = run_spliceai_splice_rescue(
        results, panel, outdir, cache_root, datasets_exe,
        enabled=not bool(args.skip_spliceai),
        context_flank=args.spliceai_context_flank,
        rescue_threshold=args.spliceai_rescue_threshold,
        nearby_window=args.spliceai_nearby_window,
    )

    # v3.19: distinguish clean alternative copies from compact processed-pseudogene-like hits.
    copy_audit_df, copy_summary_df = build_paralog_copy_audit(
        results, ref_exons, ref_cds, outdir,
        enabled=not bool(args.skip_copy_audit),
        processed_span_ratio=args.processed_copy_max_span_ratio,
    )

    # v3.20: compare every competing miniprot copy against multiple independently selected
    # ortholog protein anchors and build a local copy tree. This is especially important for
    # paralog-rich families such as ADH, where the best sequence hit need not be the true ortholog.
    gene_family_copy_df, gene_family_summary_df = build_gene_family_orthology_audit(
        results, outdir, ref_cds,
        enabled=not bool(args.skip_gene_family_orthology),
        min_selected_identity=args.gene_family_min_identity,
        conflict_margin=args.gene_family_conflict_margin,
        processed_span_ratio=args.processed_copy_max_span_ratio,
    )
    local_family_annotation_df = build_local_family_orthology_audit(
        results, panel, args.gene, datasets_exe, cache_root, outdir,
        flank=int(getattr(args, "family_orthology_flank", 1_000_000)),
        enabled=not bool(args.skip_gene_family_orthology),
    )

    # The SpliceAI pass can add causal vetoes. Re-run event polarization before close-relative
    # reconciliation so downstream evidence uses one coherent support state.
    event_adjudication_df = apply_cross_species_event_polarization(results, annotation_concordance, panel)
    if not event_adjudication_df.empty:
        event_adjudication_df.to_csv(tables / "event_adjudication.tsv", sep="\t", index=False)

    # v3.17: reconcile lesion calls among the closest available relatives using homologous
    # reference-coordinate flanks. This is the last event-level causal check before aggregation.
    cross_species_reconciliation_df = pd.DataFrame()
    if not args.skip_cross_species_reconciliation:
        cross_species_reconciliation_df = reconcile_cross_species_lesions(
            results, panel, ref_cds,
            flank_nt=args.cross_species_flank_window,
            min_flank_identity=args.cross_species_min_flank_identity,
            min_informative_flank_bases=args.cross_species_min_flank_bases,
        )
        if not cross_species_reconciliation_df.empty:
            cross_species_reconciliation_df.to_csv(tables / "cross_species_lesion_reconciliation.tsv", sep="\t", index=False)
            n_veto = int(cross_species_reconciliation_df.get("loss_veto", pd.Series(dtype=bool)).fillna(False).astype(bool).sum())
            n_lineage = int((cross_species_reconciliation_df.get("reconciliation_status", pd.Series(dtype=str)).astype(str) == "LINEAGE_SPECIFIC_WITH_CONSERVED_FLANKS").sum())
            logging.info("Cross-species lesion reconciliation: %s causal veto(s), %s lineage-specific conserved-flank comparison(s)", n_veto, n_lineage)
    gene_level_safeguard_df = apply_gene_level_indel_safeguards(results, panel, max_compensating_span_nt=args.compensating_indel_max_span)
    gene_level_safeguard_df.to_csv(tables / "gene_level_event_safeguards.tsv", sep="\t", index=False)
    if not gene_level_safeguard_df.empty:
        logging.info("Gene-level safeguards: %s compensated/conflict record(s)", len(gene_level_safeguard_df))
    toga_reading_frame_df = compute_toga_style_reading_frame_metrics(
        results, ref_exons, ref_cds, outdir,
        central_fraction=args.toga_central_fraction,
        lost_max_intact_frame=args.toga_lost_max_intact_frame,
        sense_lost_threshold=args.toga_sense_lost_threshold,
        sense_ul_threshold=args.toga_sense_ul_threshold,
    )
    confidence_score_df = compute_species_confidence_scores(results, outdir)
    persist_result_updates(outdir, results)

    # Preserve all original evidence outputs using the full evidence panel/tree, now including
    # v3.12 exception-aware corrected event-evidence tiers, multi-species MSA consensus, and ancestral polarization.
    original_outputs = aggregate_and_report(outdir, panel, ref_exons, ref_cds, evidence_tree_path,
                                            repeatmasker_exe, args.repeat_threads, run_meta)
    results = load_existing_results(outdir)
    annotation_concordance = attach_annotation_and_orf_qc(results, annotation_df)
    if not annotation_concordance.empty:
        annotation_concordance.to_csv(tables / "species_annotation_audit.tsv", sep="\t", index=False)
    event_adjudication_df = apply_cross_species_event_polarization(results, annotation_concordance, panel)
    if not event_adjudication_df.empty:
        event_adjudication_df.to_csv(tables / "event_adjudication.tsv", sep="\t", index=False)
    if not args.skip_cross_species_reconciliation:
        cross_species_reconciliation_df = reconcile_cross_species_lesions(
            results, panel, ref_cds,
            flank_nt=args.cross_species_flank_window,
            min_flank_identity=args.cross_species_min_flank_identity,
            min_informative_flank_bases=args.cross_species_min_flank_bases,
        )
        if not cross_species_reconciliation_df.empty:
            cross_species_reconciliation_df.to_csv(tables / "cross_species_lesion_reconciliation.tsv", sep="\t", index=False)
    gene_level_safeguard_df = apply_gene_level_indel_safeguards(results, panel, max_compensating_span_nt=args.compensating_indel_max_span)
    gene_level_safeguard_df.to_csv(tables / "gene_level_event_safeguards.tsv", sep="\t", index=False)
    toga_reading_frame_df = compute_toga_style_reading_frame_metrics(
        results, ref_exons, ref_cds, outdir,
        central_fraction=args.toga_central_fraction,
        lost_max_intact_frame=args.toga_lost_max_intact_frame,
        sense_lost_threshold=args.toga_sense_lost_threshold,
        sense_ul_threshold=args.toga_sense_ul_threshold,
    )
    event_alignment_df = synchronize_event_alignment_table(event_alignment_df, results, outdir)
    persist_result_updates(outdir, results)
    event_evidence_report = write_event_evidence_report(outdir, results, event_adjudication_df)
    species_events = _safe_read_tsv(tables / "species_events.tsv")
    species_exons = _safe_read_tsv(tables / "species_exon_summary.tsv")

    # Structural states are descriptive evidence. v3.12 runs exception-aware annotation audit + event adjudication + MACSE/TOGA-like gene integrity
    # BEFORE formal ancestral inference, then converts the result to conservative consensus states.
    all_states = species_gene_states(results, panel)
    primary_structural_states = species_gene_states(results, primary_panel)
    validation_states = species_gene_states(results, validation_panel) if not validation_panel.empty else pd.DataFrame()
    all_states.to_csv(tables / "species_gene_state.tsv", sep="\t", index=False)
    primary_structural_states.to_csv(tables / "primary_structural_gene_state.tsv", sep="\t", index=False)
    validation_states.to_csv(tables / "validation_species_gene_state.tsv", sep="\t", index=False)

    # Build MACSE gene-aware alignment first. Structural LOST tips are supplied as less-reliable
    # sequences to MACSE, but UNKNOWN tips are never pre-declared pseudogenes.
    macse_alignment_fasta = None; macse_alignment_audit = pd.DataFrame(); macse_name_map = {}; macse_status = {}
    integrity_df = pd.DataFrame()
    if not args.skip_macse and macse_exe:
        try:
            macse_alignment_fasta, macse_alignment_audit, macse_name_map, macse_status = build_macse_selection_alignment(
                outdir, results, primary_structural_states, annotation_df, macse_exe,
                max_n_fraction=args.relax_max_n_fraction,
                min_usable_codons=args.relax_min_usable_codons,
                min_column_coverage=args.macse_min_column_coverage,
                max_refine_iter=args.macse_max_refine_iter,
            )
            integrity_df = build_toga_like_integrity(
                outdir, primary_structural_states, macse_alignment_audit, results,
                joint_intact_min_identity=args.joint_intact_min_locus_identity,
                orthology_rescue_threshold=args.orthology_rescue_threshold,
            )
        except Exception as e:
            logging.error("MACSE selection/gene-integrity layer failed: %s", e)
            macse_status = {"status":"ERROR", "reason":f"{type(e).__name__}: {e}", "schema":MACSE_SCHEMA_VERSION}
            mdir = outdir / "selection_and_timing" / "macse"; mdir.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([macse_status]).to_csv(mdir / "macse_status.tsv", sep="\t", index=False)
    elif not args.skip_macse:
        macse_status = {"status":"MACSE_NOT_FOUND", "reason":"MACSE not found on PATH; consensus inference will remain conservative until MACSE is available.", "schema":MACSE_SCHEMA_VERSION}
        mdir = outdir / "selection_and_timing" / "macse"; mdir.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([macse_status]).to_csv(mdir / "macse_status.tsv", sep="\t", index=False)

    # Formal inference uses consensus states. If MACSE failed, clear structural losses remain LOST
    # but structural INTACT calls are not upgraded merely from a reference-projected ORF.
    primary_states = build_consensus_inference_states(primary_structural_states, integrity_df, outdir)
    if primary_states.empty:
        primary_states = primary_structural_states.copy()
        primary_states["structural_gene_state"] = primary_states["gene_state"]
        primary_states["consensus_inference_state"] = primary_states["gene_state"]
        primary_states["consensus_state_reason"] = "Fallback to structural state because consensus construction was unavailable."
    primary_states.to_csv(tables / "primary_species_gene_state.tsv", sep="\t", index=False)

    # Sanity is still evaluated on the structural evidence because it diagnoses systematic raw
    # alignment artifacts. It may block PAML/Meredith, but it no longer prevents topology/state inference.
    sanity = gene_level_sanity_check(primary_structural_states, results)
    pd.DataFrame([sanity]).to_csv(tables / "gene_level_sanity.tsv", sep="\t", index=False)
    (tables / "gene_level_sanity.json").write_text(json.dumps(sanity, indent=2, default=str))

    # Irreversible/Dollo-like formal inference. This writes gene_loss_origin_branches.tsv with LOSS
    # events only; no orphan regain/reversion events are allowed.
    origins = _v37_irreversible_origin_table(primary_states, primary_tree_path, outdir)
    phylogeny_refined_states = build_phylogeny_refined_species_states(
        primary_states, integrity_df, origins, outdir,
        min_direct_lost_tips=args.integrated_loss_min_direct_tips,
        min_child_lineages=args.integrated_loss_min_child_lineages,
    )
    stem_info = infer_cetacean_stem_gene_loss(primary_states, primary_tree_path)
    stem_info["gene_level_sanity_status"] = sanity.get("status")
    stem_info["gene_level_sanity_reason"] = sanity.get("reason")
    stem_info["paml_blocked_by_sanity"] = bool(sanity.get("block_paml", False))
    stem_info["inference_panel"] = "PRIMARY consensus states only"
    stem_info["primary_species_count"] = len(primary_panel)
    stem_info["validation_species_count"] = len(validation_panel)
    stem_info["structural_state_file"] = "tables/primary_structural_gene_state.tsv"
    stem_info["consensus_state_file"] = "tables/primary_species_gene_state.tsv"
    pd.DataFrame([stem_info]).to_csv(tables / "cetacean_stem_loss_call.tsv", sep="\t", index=False)

    # Recompute the event phylogeny strictly on PRIMARY species, independent of validation genomes.
    primary_species = set(primary_panel["Species Key"].astype(str))
    primary_events = species_events[species_events.species_key.astype(str).isin(primary_species)].copy() if not species_events.empty else pd.DataFrame()
    primary_exons = species_exons[species_exons.species_key.astype(str).isin(primary_species)].copy() if not species_exons.empty else pd.DataFrame()
    primary_phy = phylogenetic_summary(primary_events, primary_exons, primary_tree_path)
    primary_phy.to_csv(tables / "primary_phylogenetic_event_summary.tsv", sep="\t", index=False)
    stem_events = cetacean_stem_shared_events(primary_phy, primary_events, primary_panel)
    stem_events.to_csv(tables / "cetacean_stem_shared_events.tsv", sep="\t", index=False)

    validation_summary = summarize_validation_gene_states(validation_states)
    validation_summary.to_csv(tables / "validation_gene_loss_support.tsv", sep="\t", index=False)
    validation_event_support = validation_support_for_primary_stem_events(
        stem_events, species_events, species_exons, validation_panel
    )
    validation_event_support.to_csv(tables / "validation_stem_event_support.tsv", sep="\t", index=False)

    chrono = pd.DataFrame([{
        "gene": args.gene,
        "inferred_loss_branch": "Whippomorpha_to_Cetacea" if stem_info["cetacean_stem_loss_supported"] else "not_stringently_mapped_to_cetacean_stem",
        "older_bound_node": "Whippomorpha", "older_bound_ma": args.whippomorpha_age_ma,
        "younger_bound_node": "crown Cetacea", "younger_bound_ma": args.cetacea_age_ma,
        "cetacean_stem_loss_supported": stem_info["cetacean_stem_loss_supported"],
        "inference_panel": "PRIMARY consensus states only",
        "validation_evidence_reported_separately": True,
        "interpretation": stem_info["decision"],
    }])
    chrono.to_csv(tables / "phylogenetic_gene_loss_timing.tsv", sep="\t", index=False)

    # v3.20 reason-specific rescue. Do not blindly download more assemblies for every UNKNOWN:
    # orthology conflicts need family/synteny evidence, single-lesion conflicts benefit from
    # independent assemblies/reads, and missing sequence benefits from another assembly.
    unknown_rescue_plan_df = build_reason_specific_rescue_plan(phylogeny_refined_states, integrity_df, results, outdir)
    unknown_rescue_df = pd.DataFrame()
    auto_read_validation_df = pd.DataFrame()
    late_evidence_changed = False
    if (not args.report_only) and not phylogeny_refined_states.empty:
        trigger_states = {x.strip().upper() for x in str(getattr(args, "unknown_rescue_trigger_states", "UNKNOWN,CONFLICT")).split(",") if x.strip()}
        plan = unknown_rescue_plan_df.copy()
        if not plan.empty:
            plan = plan[plan["final_state"].astype(str).str.upper().isin(trigger_states)]
        late_targets = set(plan.loc[plan.get("assembly_resampling_recommended", pd.Series(False,index=plan.index)).fillna(False).astype(bool), "species_key"].astype(str)) if not plan.empty else set()
        late_targets &= set(primary_panel["Species Key"].astype(str))
        raw_targets = set(plan.loc[plan.get("raw_read_validation_recommended", pd.Series(False,index=plan.index)).fillna(False).astype(bool), "species_key"].astype(str)) if not plan.empty else set()
        if raw_targets and bool(getattr(args, "auto_read_validation", False)):
            auto_read_validation_df = attempt_auto_short_read_validation(
                outdir, results, panel, sorted(raw_targets), cache_root, datasets_exe,
                max_runs=int(getattr(args, "auto_read_max_runs", 1)),
                max_spots=int(getattr(args, "auto_read_max_spots", 5000000)), enabled=True,
            )
            if not auto_read_validation_df.empty:
                decisive = auto_read_validation_df.get("status", pd.Series(dtype=str)).astype(str).isin(["ALT_CONFIRMED","REFERENCE_SUPPORTED"]).any()
                late_evidence_changed = bool(late_evidence_changed or decisive)
                logging.info("Automatic raw-read validation produced %s audit row(s); decisive=%s", len(auto_read_validation_df), bool(decisive))
        previously_tested = set()
        if not alt_validation_df.empty and "alternate_accession" in alt_validation_df.columns:
            previously_tested |= set(alt_validation_df["alternate_accession"].dropna().astype(str))
        if late_targets and int(getattr(args, "unknown_rescue_assemblies", 0)) > 0:
            logging.info("Reason-specific assembly rescue: %s target species; up to %s extra assembly(ies) each", len(late_targets), int(getattr(args, "unknown_rescue_assemblies", 0)))
            unknown_rescue_df = run_alternate_assembly_replication(
                outdir, sorted(late_targets), primary_panel, results, args, cache_root, datasets_exe,
                adict, refser, ref_cds, annotation_query_map,
                max_per_species=int(getattr(args, "unknown_rescue_assemblies", 0)),
                exclude_accessions=previously_tested, round_label="late_unknown_rescue",
            )
            if not unknown_rescue_df.empty:
                late_evidence_changed = True
                unknown_rescue_df.to_csv(tables / "unknown_state_resampling.tsv", sep="	", index=False)
                combined_alt = pd.concat([alt_validation_df, unknown_rescue_df], ignore_index=True, sort=False) if not alt_validation_df.empty else unknown_rescue_df.copy()
                combined_alt.to_csv(tables / "alternate_assembly_validation.tsv", sep="	", index=False)
        if late_evidence_changed:
                event_adjudication_df = apply_cross_species_event_polarization(results, annotation_concordance, panel)
                if not event_adjudication_df.empty:
                    event_adjudication_df.to_csv(tables / "event_adjudication.tsv", sep="	", index=False)
                if not args.skip_cross_species_reconciliation:
                    cross_species_reconciliation_df = reconcile_cross_species_lesions(
                        results, panel, ref_cds,
                        flank_nt=args.cross_species_flank_window,
                        min_flank_identity=args.cross_species_min_flank_identity,
                        min_informative_flank_bases=args.cross_species_min_flank_bases,
                    )
                    if not cross_species_reconciliation_df.empty:
                        cross_species_reconciliation_df.to_csv(tables / "cross_species_lesion_reconciliation.tsv", sep="	", index=False)
                gene_level_safeguard_df = apply_gene_level_indel_safeguards(results, panel, max_compensating_span_nt=args.compensating_indel_max_span)
                gene_level_safeguard_df.to_csv(tables / "gene_level_event_safeguards.tsv", sep="	", index=False)
                _ = compute_toga_style_reading_frame_metrics(
                    results, ref_exons, ref_cds, outdir,
                    central_fraction=args.toga_central_fraction,
                    lost_max_intact_frame=args.toga_lost_max_intact_frame,
                    sense_lost_threshold=args.toga_sense_lost_threshold,
                    sense_ul_threshold=args.toga_sense_ul_threshold,
                )
                confidence_score_df = compute_species_confidence_scores(results, outdir)
                event_alignment_df = synchronize_event_alignment_table(event_alignment_df, results, outdir)
                persist_result_updates(outdir, results)
                event_evidence_report = write_event_evidence_report(outdir, results, event_adjudication_df)

                all_states = species_gene_states(results, panel)
                primary_structural_states = species_gene_states(results, primary_panel)
                validation_states = species_gene_states(results, validation_panel) if not validation_panel.empty else pd.DataFrame()
                all_states.to_csv(tables / "species_gene_state.tsv", sep="	", index=False)
                primary_structural_states.to_csv(tables / "primary_structural_gene_state.tsv", sep="	", index=False)
                validation_states.to_csv(tables / "validation_species_gene_state.tsv", sep="	", index=False)

                if not macse_alignment_audit.empty:
                    integrity_df = build_toga_like_integrity(
                        outdir, primary_structural_states, macse_alignment_audit, results,
                        joint_intact_min_identity=args.joint_intact_min_locus_identity,
                        orthology_rescue_threshold=args.orthology_rescue_threshold,
                    )
                primary_states = build_consensus_inference_states(primary_structural_states, integrity_df, outdir)
                if primary_states.empty:
                    primary_states = primary_structural_states.copy()
                    primary_states["structural_gene_state"] = primary_states["gene_state"]
                    primary_states["consensus_inference_state"] = primary_states["gene_state"]
                    primary_states["consensus_state_reason"] = "Fallback to structural state because consensus construction was unavailable."
                primary_states.to_csv(tables / "primary_species_gene_state.tsv", sep="	", index=False)
                sanity = gene_level_sanity_check(primary_structural_states, results)
                pd.DataFrame([sanity]).to_csv(tables / "gene_level_sanity.tsv", sep="	", index=False)
                (tables / "gene_level_sanity.json").write_text(json.dumps(sanity, indent=2, default=str))
                origins = _v37_irreversible_origin_table(primary_states, primary_tree_path, outdir)
                phylogeny_refined_states = build_phylogeny_refined_species_states(
                    primary_states, integrity_df, origins, outdir,
                    min_direct_lost_tips=args.integrated_loss_min_direct_tips,
                    min_child_lineages=args.integrated_loss_min_child_lineages,
                )
                stem_info = infer_cetacean_stem_gene_loss(primary_states, primary_tree_path)
                stem_info["gene_level_sanity_status"] = sanity.get("status")
                stem_info["gene_level_sanity_reason"] = sanity.get("reason")
                stem_info["paml_blocked_by_sanity"] = bool(sanity.get("block_paml", False))
                stem_info["inference_panel"] = "PRIMARY consensus states only"
                stem_info["primary_species_count"] = len(primary_panel)
                stem_info["validation_species_count"] = len(validation_panel)
                stem_info["structural_state_file"] = "tables/primary_structural_gene_state.tsv"
                stem_info["consensus_state_file"] = "tables/primary_species_gene_state.tsv"
                pd.DataFrame([stem_info]).to_csv(tables / "cetacean_stem_loss_call.tsv", sep="	", index=False)

                primary_species = set(primary_panel["Species Key"].astype(str))
                species_events = _safe_read_tsv(tables / "species_events.tsv")
                species_exons = _safe_read_tsv(tables / "species_exon_summary.tsv")
                primary_events = species_events[species_events.species_key.astype(str).isin(primary_species)].copy() if not species_events.empty else pd.DataFrame()
                primary_exons = species_exons[species_exons.species_key.astype(str).isin(primary_species)].copy() if not species_exons.empty else pd.DataFrame()
                primary_phy = phylogenetic_summary(primary_events, primary_exons, primary_tree_path)
                primary_phy.to_csv(tables / "primary_phylogenetic_event_summary.tsv", sep="	", index=False)
                stem_events = cetacean_stem_shared_events(primary_phy, primary_events, primary_panel)
                stem_events.to_csv(tables / "cetacean_stem_shared_events.tsv", sep="	", index=False)
                validation_summary = summarize_validation_gene_states(validation_states)
                validation_summary.to_csv(tables / "validation_gene_loss_support.tsv", sep="	", index=False)
                validation_event_support = validation_support_for_primary_stem_events(stem_events, species_events, species_exons, validation_panel)
                validation_event_support.to_csv(tables / "validation_stem_event_support.tsv", sep="	", index=False)
                chrono = pd.DataFrame([{
                    "gene": args.gene,
                    "inferred_loss_branch": "Whippomorpha_to_Cetacea" if stem_info["cetacean_stem_loss_supported"] else "not_stringently_mapped_to_cetacean_stem",
                    "older_bound_node": "Whippomorpha", "older_bound_ma": args.whippomorpha_age_ma,
                    "younger_bound_node": "crown Cetacea", "younger_bound_ma": args.cetacea_age_ma,
                    "cetacean_stem_loss_supported": stem_info["cetacean_stem_loss_supported"],
                    "inference_panel": "PRIMARY consensus states only",
                    "validation_evidence_reported_separately": True,
                    "interpretation": stem_info["decision"],
                }])
                chrono.to_csv(tables / "phylogenetic_gene_loss_timing.tsv", sep="	", index=False)

    # PAML remains on the conservative reference-coordinate codon projection. A systematic raw-gap
    # sanity failure still blocks Meredith timing; this is intentionally separate from ancestry.
    pdir = outdir / "selection_and_timing" / "paml"; pdir.mkdir(parents=True, exist_ok=True)
    alignment_fasta = None; alignment_phy = None; alignment_audit = pd.DataFrame(); name_map = {}
    try:
        alignment_fasta, alignment_phy, alignment_audit, name_map = build_codon_alignment(outdir, ref_cds, results, primary_panel)
        if sanity.get("block_paml", False):
            paml_df = pd.DataFrame([{
                "codon_frequency_model":"NOT_RUN", "returncode":2,
                "parse_warning":"PAML/Meredith blocked by gene-level sanity gate: " + str(sanity.get("reason", ""))
            }])
            paml_df.to_csv(pdir / "paml_omega_summary.tsv", sep="\t", index=False)
            logging.warning("PAML/Meredith blocked by sanity gate: %s", sanity.get("reason", ""))
        elif codeml_exe:
            paml_df = run_paml_branch_models(outdir, alignment_phy, primary_tree_path, name_map, codeml_exe,
                                             bool(stem_info["cetacean_stem_loss_supported"]))
        else:
            paml_df = pd.DataFrame([{
                "codon_frequency_model":"NOT_RUN", "returncode":127,
                "parse_warning":"codeml not found on PATH. Install PAML and rerun with --report-only after analyses are complete."
            }])
            paml_df.to_csv(pdir / "paml_omega_summary.tsv", sep="\t", index=False)
            logging.warning("codeml not found. PAML/Meredith numerical timing cannot be completed until PAML is installed.")
    except Exception as e:
        logging.error("Codon alignment/PAML layer could not be completed: %s", e)
        paml_df = pd.DataFrame([{
            "codon_frequency_model":"NOT_RUN", "returncode":1,
            "parse_warning":f"Codon alignment/PAML unavailable: {type(e).__name__}: {e}"
        }])
        paml_df.to_csv(pdir / "paml_omega_summary.tsv", sep="\t", index=False)

    # HyPhy RELAX remains independent supporting evidence. By default it will not silently
    # fall back to the old projection alignment because that alignment was the source of the
    # poor-quality selection diagnostics that motivated v3.6; v3.8 also uses adjudicated consensus states.
    relax_input = None; relax_audit = pd.DataFrame(); relax_names = {}; relax_source = "NONE"
    if macse_alignment_fasta is not None and Path(macse_alignment_fasta).exists():
        relax_input = Path(macse_alignment_fasta); relax_audit = macse_alignment_audit; relax_names = macse_name_map; relax_source = "MACSE"
    elif args.allow_projection_relax_fallback and alignment_fasta is not None and Path(alignment_fasta).exists():
        logging.warning("Using explicit projection-alignment fallback for RELAX; this is less reliable than MACSE and should be treated as sensitivity analysis only.")
        relax_input = Path(alignment_fasta); relax_audit = alignment_audit.copy(); relax_names = name_map; relax_source = "REFERENCE_PROJECTION_FALLBACK"
        if not relax_audit.empty and "usable_codons" not in relax_audit.columns:
            relax_audit["usable_codons"] = ((pd.to_numeric(relax_audit.get("aligned_nt",0), errors="coerce").fillna(0) * (1-pd.to_numeric(relax_audit.get("N_fraction",0), errors="coerce").fillna(0))) / 3).astype(int)
            relax_audit["masked_codon_fraction"] = pd.to_numeric(relax_audit.get("N_fraction",0), errors="coerce").fillna(1.0)

    if relax_input is not None:
        try:
            relax_df, relax_refined_states, relax_shared_events, relax_note = run_hyphy_relax_layer(
                outdir, relax_input, primary_tree_path, relax_names, relax_audit, primary_states,
                hyphy_exe, alpha=args.relax_alpha, max_n_fraction=args.relax_max_n_fraction,
                min_reference_species=args.relax_min_reference_species,
                min_usable_codons=args.relax_min_usable_codons, alignment_source=relax_source
            )
        except Exception as e:
            logging.error("HyPhy RELAX layer failed: %s", e)
            relax_df = pd.DataFrame(); relax_refined_states = primary_states.copy(); relax_shared_events = pd.DataFrame()
            relax_note = {"status":"ERROR", "reason":f"{type(e).__name__}: {e}", "alignment_source":relax_source}
    else:
        relax_df = pd.DataFrame(); relax_refined_states = primary_states.copy(); relax_shared_events = pd.DataFrame()
        reason = "MACSE selection alignment unavailable; RELAX not run. Rerun --report-only after fixing MACSE."
        if args.skip_macse: reason = "MACSE explicitly skipped; RELAX not run unless --allow-projection-relax-fallback is also supplied."
        relax_note = {"status":"NO_MACSE_SELECTION_ALIGNMENT", "reason":reason, "alignment_source":"NONE"}

    timing_df = build_loss_timing_report(outdir, paml_df, stem_info,
                                         args.whippomorpha_age_ma, args.cetacea_age_ma)
    timing_df.to_csv(tables / "meredith_gene_loss_timing.tsv", sep="\t", index=False)
    vdir = write_short_read_verification_bundle(outdir, ref_cds, results, panel, stem_events,
                                                discover_sra=not args.skip_sra_discovery)
    timing_report = write_timing_html(outdir, args.gene, stem_info, stem_events, paml_df, timing_df,
                                      validation_states=validation_states,
                                      validation_event_support=validation_event_support,
                                      validation_summary=validation_summary)
    _inject_integrity_html(timing_report, integrity_df, macse_status)
    _inject_phylogeny_refined_html(timing_report, phylogeny_refined_states)
    _inject_relax_html(timing_report, relax_df, relax_refined_states, relax_shared_events, relax_note)

    # v3.17 exposes one user-facing report. The earlier HTMLs are temporary construction/audit
    # fragments and are removed unless explicitly requested. All machine-readable TSVs remain.
    master_report = write_integrated_master_report(
        outdir, args.gene, timing_report, Path(original_outputs["report"]),
        primary_structural_states, primary_states, integrity_df, phylogeny_refined_states,
        cross_species_reconciliation_df, ancestral_locus_info, event_alignment_df,
        keep_intermediate_html=args.keep_intermediate_html,
    )

    (outdir / "CETACEAN_TIMING_OUTPUTS.txt").write_text(
        f"Integrated master report: {master_report}\n"
        "PRIMARY inference tables:\n"
        "  tables/primary_species_gene_state.tsv\n"
        "  tables/primary_structural_gene_state.tsv\n"
        "  tables/primary_consensus_inference_state.tsv\n"
        "  tables/phylogeny_refined_species_state.tsv\n"
        "  tables/final_species_gene_state.tsv  # direct + integrated state + confidence/provenance\n"
        "  tables/msa_event_refinement.tsv\n"
        "  tables/event_alignment_quality.tsv\n"
        "  tables/gene_level_event_safeguards.tsv\n"
        "  selection_and_timing/ancestral_locus/multi_reference_ancestral_locus_alignment.fasta\n"
        "  selection_and_timing/ancestral_locus/multi_reference_ancestral_locus_reference_coords.fasta\n"
        "  selection_and_timing/ancestral_locus/ancestral_locus_alignment_columns.tsv\n"
        "  selection_and_timing/ancestral_locus/event_windows/\n"
        "  tables/primary_phylogenetic_event_summary.tsv\n"
        "  tables/cetacean_stem_loss_call.tsv\n"
        "  tables/cetacean_stem_shared_events.tsv\n"
        "  tables/phylogenetic_gene_loss_timing.tsv\n"
        "  tables/gene_loss_origin_branches.tsv\n"
        "  tables/gene_loss_origin_candidates.tsv\n"
        "  tables/dated_backbone_nodes.tsv\n"
        "  tables/event_catalog.tsv\n"
        "  tables/event_adjudication.tsv\n"
        "  tables/cross_species_lesion_reconciliation.tsv\n"
        "  tables/event_evidence_dossier.tsv\n"
        "  tables/alternate_assembly_validation.tsv\n"
        "  tables/unknown_state_resampling.tsv  # second-pass unresolved-species extra-assembly rescue, when triggered\n"
        "  tables/event_sharing_matrix.tsv\n"
        "  tables/event_phylogeny_map.tsv\n"
        "  tables/species_annotation_audit.tsv\n"
        "  tables/gene_level_sanity.tsv\n"
        "  tables/meredith_gene_loss_timing.tsv\n"
        "  tables/toga_like_gene_integrity.tsv\n"
        "v3.20 orthology / confidence / rescue diagnostics:\n"
        "  tables/species_confidence_scores.tsv\n"
        "  tables/unknown_rescue_plan.tsv\n"
        "  selection_and_timing/gene_family_orthology/species_summary.tsv\n"
        "  selection_and_timing/gene_family_orthology/copy_scores.tsv\n"
        "  selection_and_timing/gene_family_orthology/local_copy_tree.nwk\n"
        "  selection_and_timing/gene_family_orthology/family_orthology.tsv\n"
        "  short_read_verification/auto_validation/read_validation.tsv  # when --auto-read-validation is enabled\n"
        "  selection_and_timing/multireference_projection/projection_summary.tsv\n"
        "  selection_and_timing/multireference_projection/projection_details.tsv\n"
        "  selection_and_timing/spliceai/spliceai_splice_audit.tsv\n"
        "  tables/isoform_aware_gene_state.tsv\n"
        "  tables/paralog_copy_summary.tsv\n"
        "  tables/paralog_copy_audit.tsv\n"
        "  selection_and_timing/meredith_loss_timing_summary_by_origin.tsv\n"
        "MACSE gene-aware alignment/QC:\n"
        "  selection_and_timing/macse/macse_hyphy_codon_alignment.fasta\n"
        "  selection_and_timing/macse/macse_alignment_audit.tsv\n"
        "  selection_and_timing/macse/pairwise_gene_alignments/\n"
        "VALIDATION-only tables:\n"
        "  tables/validation_species_gene_state.tsv\n"
        "  tables/validation_gene_loss_support.tsv\n"
        "  tables/validation_stem_event_support.tsv\n"
        "PAML/alignment (PRIMARY only):\n"
        "  selection_and_timing/codon_alignment/\n"
        "  selection_and_timing/paml/\n"
        "HyPhy RELAX selection diagnostics (PRIMARY only):\n"
        "  selection_and_timing/hyphy_relax/relax_group_summary.tsv\n"
        "  selection_and_timing/hyphy_relax/relax_lineage_summary.tsv\n"
        "  tables/relax_refined_species_gene_state.tsv\n"
        "  tables/relax_shared_event_support.tsv\n"
        "  tables/relax_assisted_stem_loss_call.tsv\n"
        f"Short-read verification: {vdir}\n"
    )
    logging.info("Integrated master report: %s", master_report)
    print(master_report)


if __name__ == "__main__":
    cetacean_main()
