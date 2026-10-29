#!/usr/bin/env python3
"""
Iterative phylogenetic-breadth wrapper for cetacean_gene_loss_pipeline_v3.2.0.py

Purpose
-------
Run the same gene repeatedly with progressively broader cetacean/outgroup sampling while:
  * keeping a single shared compressed-genome cache across iterations and genes;
  * never re-downloading an assembly that is already cached;
  * freezing the gene reference coordinate system after iteration 1;
  * reusing completed per-assembly analyses from the previous iteration when possible;
  * adding lower-contiguity genomes only as validation evidence, not blindly to PAML;
  * optionally sampling independent alternate assemblies for within-species replication;
  * writing a completely separate result/report directory for every iteration; and
  * updating cumulative convergence tables and an HTML report after every iteration.

Required positional arguments
-----------------------------
  gene       Gene symbol, e.g. ENAM
  iteration  Positive integer iteration number (1, 2, 3, ...)

Typical use
-----------
  python cetacean_gene_loss_iterative_sampler.py ENAM 1
  python cetacean_gene_loss_iterative_sampler.py ENAM 2
  python cetacean_gene_loss_iterative_sampler.py ENAM 3
  python cetacean_gene_loss_iterative_sampler.py ENAM 4
  python cetacean_gene_loss_iterative_sampler.py ENAM 5

Output layout
-------------
  cetacean_gene_loss_iterative_results/
    iteration_01/ENAM/
    iteration_02/ENAM/
    ...
    convergence/ENAM/
      iteration_convergence.tsv
      loss_origin_convergence.tsv
      event_convergence.tsv
      convergence_report.html
      shared_reference/

Methodological guardrail
------------------------
Assembly-wide quality and gene-locus quality are not the same thing. This wrapper progressively
lowers the *inclusion* floor to improve phylogenetic breadth, but A/B assemblies remain the default
formal PRIMARY set used by the v3.2 ancestral-state/PAML/Meredith machinery. C/D/E genomes are
retained as VALIDATION evidence. Thus a fragmented but locally informative genome can corroborate
or contradict a lesion without silently degrading codon-model estimation.

The reliability index written by this wrapper is a transparent heuristic convergence diagnostic,
NOT a posterior probability, p-value, bootstrap support, or formal confidence interval.
"""

from __future__ import annotations

import argparse
import html
import importlib.util
import json
import logging
import math
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd

WRAPPER_VERSION = "1.0.0"
CATALOG_VERSION = "iterative-cetacean-catalog-v1"

CETACEAN_FAMILIES = [
    "Balaenidae", "Neobalaenidae", "Balaenopteridae", "Eschrichtiidae",
    "Physeteridae", "Kogiidae", "Platanistidae", "Ziphiidae", "Iniidae",
    "Pontoporiidae", "Lipotidae", "Monodontidae", "Phocoenidae", "Delphinidae",
]

OUTGROUP_GROUPS = [
    ("Hippopotamidae", "hippo"),
    ("Suidae", "land"),
    ("Tayassuidae", "land"),
    ("Camelidae", "land"),
    ("Bovidae", "land"),
    ("Cervidae", "land"),
    ("Giraffidae", "land"),
    ("Tragulidae", "land"),
]

PRESERVE_NODE_NAMES = [
    "Cetartiodactyla", "Whippomorpha", "Cetacea", "Mysticeti", "Odontoceti",
    "Physeteroidea", "Balaenopteroidea", "Delphinoidea", "Delphinidae",
]

TIER_RANK = {"A": 0, "B": 1, "C": 2, "D": 3, "E": 4, "REJECT": 9}
TIER_SCORE = {"A": 1.00, "B": 0.85, "C": 0.60, "D": 0.38, "E": 0.22}


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Progressively broaden species/genome sampling for the cetacean gene-loss v3.2 pipeline."
    )
    p.add_argument("gene", help="Gene symbol, e.g. ENAM")
    p.add_argument("iteration", type=int, help="Positive iteration number")
    p.add_argument(
        "--pipeline", type=Path,
        default=Path(__file__).resolve().with_name("cetacean_gene_loss_pipeline_v3.2.0.py"),
        help="Path to cetacean_gene_loss_pipeline_v3.2.0.py",
    )
    p.add_argument(
        "--out-root", type=Path, default=Path("cetacean_gene_loss_iterative_results"),
        help="Root directory for per-iteration results and convergence summaries",
    )
    p.add_argument(
        "--cache-root", type=Path,
        default=Path(os.environ.get("CETACEAN_GENELOSS_CACHE", Path.home() / ".cache" / "cetacean_gene_loss")),
        help="Shared genome cache. Use the same path as v3.2 to reuse existing genomes.",
    )
    p.add_argument("--refresh-catalog", action="store_true", help="Re-query current NCBI assembly metadata")
    p.add_argument("--refresh-panel", action="store_true", help="Rebuild this iteration's frozen panel")
    p.add_argument("--force", action="store_true", help="Allow rerunning an already completed iteration")
    p.add_argument("--skip-replicates", action="store_true", help="Skip alternate-assembly validation")
    p.add_argument("--with-sra-discovery", action="store_true", help="Enable v3.2 SRA discovery for each iteration")
    p.add_argument("--with-repeatmasker", action="store_true", help="Enable RepeatMasker in the v3.2 evidence report")
    p.add_argument("--blast-threads", type=int, default=4)
    p.add_argument("--repeat-threads", type=int, default=2)
    p.add_argument("--min-free-space-gb", type=float, default=8.0)
    p.add_argument(
        "--max-new-download-gb", type=float, default=0.0,
        help="Optional approximate cap for NEW validation/replicate genomes in this iteration. "
             "0 means no explicit cap. New PRIMARY genomes are never silently dropped by this cap.",
    )
    p.add_argument("--log-level", choices=["DEBUG", "INFO", "WARNING", "ERROR"], default="INFO")
    args = p.parse_args(argv)
    if args.iteration < 1:
        p.error("iteration must be >= 1")
    return args


def load_base(path: Path):
    path = path.expanduser().resolve()
    if not path.exists():
        raise FileNotFoundError(f"Base v3.2 pipeline not found: {path}")
    spec = importlib.util.spec_from_file_location("cetacean_gene_loss_v32", str(path))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not import base pipeline: {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def safe_gene(base, gene: str) -> str:
    return base.safe_name(str(gene).upper())


def iteration_config(i: int) -> Dict[str, Any]:
    """Cumulative breadth schedule.

    A/B always remain formal PRIMARY. Lower tiers enter VALIDATION only.
    Later iterations increase both species breadth and independent assembly replication.
    """
    if i == 1:
        return {
            "label": "strict_core_v32",
            "family_quota": 1,
            "outgroup_quota": 1,
            "validation_floor": "C",
            "replicates_per_species": 0,
            "max_replicate_genomes": 0,
            "selection_mode": "v3.2 fixed core panel",
        }
    if i == 2:
        return {
            "label": "family_breadth_high_quality",
            "family_quota": 2,
            "outgroup_quota": 2,
            "validation_floor": "C",
            "replicates_per_species": 0,
            "max_replicate_genomes": 0,
            "selection_mode": "up to 2 species/family; A/B primary, C validation",
        }
    if i == 3:
        return {
            "label": "broad_high_quality_plus_replication",
            "family_quota": 3,
            "outgroup_quota": 3,
            "validation_floor": "C",
            "replicates_per_species": 1,
            "max_replicate_genomes": 12,
            "selection_mode": "up to 3 species/family; one alternate assembly for selected species where useful",
        }
    if i == 4:
        return {
            "label": "relaxed_validation_breadth",
            "family_quota": 5,
            "outgroup_quota": 4,
            "validation_floor": "D",
            "replicates_per_species": 1,
            "max_replicate_genomes": 22,
            "selection_mode": "up to 5 species/family; D-grade fragmented genomes admitted for validation only",
        }
    if i == 5:
        return {
            "label": "deep_phylogenetic_validation",
            "family_quota": 8,
            "outgroup_quota": 5,
            "validation_floor": "E",
            "replicates_per_species": 2,
            "max_replicate_genomes": 38,
            "selection_mode": "up to 8 species/family; E-grade breadth-only genomes plus up to two alternate assemblies",
        }
    # Saturation mode. Every subsequent iteration increases family quota and replication,
    # but never relaxes below E or promotes C/D/E into PAML.
    return {
        "label": f"saturation_{i:02d}",
        "family_quota": min(20, 8 + 2 * (i - 5)),
        "outgroup_quota": min(10, 5 + (i - 5)),
        "validation_floor": "E",
        "replicates_per_species": min(4, 2 + (i - 5)),
        "max_replicate_genomes": 38 + 12 * (i - 5),
        "selection_mode": "saturation sampling: broader species quotas and additional independent assemblies",
    }


def all_tier(base, r: Dict[str, Any]) -> Tuple[str, str]:
    """Assign A-E. A-C mirror v3.2; D/E are explicitly validation-only."""
    tier, reason = base._panel_quality_tier(r)
    if tier:
        return str(tier), str(reason)
    if bool(r.get("Atypical")):
        return "REJECT", "atypical assembly"
    level = str(r.get("Assembly Level", "")).lower()
    contig = base._as_int(r.get("Contig N50"), 0) or 0
    scaffold = base._as_int(r.get("Scaffold N50"), 0) or 0
    size = base._as_int(r.get("Total Sequence Length"), 0) or 0
    if size and not (1_500_000_000 <= size <= 4_500_000_000):
        return "REJECT", f"implausible cetartiodactyl genome span ({size})"

    if "complete" in level or "chromosome" in level:
        if contig >= 5_000:
            return "D", "relaxed chromosome/complete validation tier; contig N50 >=5 kb"
        if contig >= 2_000:
            return "E", "breadth-only chromosome/complete validation tier; contig N50 >=2 kb"
    elif "scaffold" in level:
        if contig >= 5_000 and scaffold >= 200_000:
            return "D", "relaxed scaffold validation tier; contig N50 >=5 kb and scaffold N50 >=200 kb"
        if contig >= 2_000 and scaffold >= 50_000:
            return "E", "breadth-only scaffold validation tier; contig N50 >=2 kb and scaffold N50 >=50 kb"
    elif "contig" in level:
        # Contig-only assemblies are never formal inference genomes. A very high contig N50
        # can nevertheless make them useful for validating a local lesion.
        if contig >= 100_000:
            return "D", "contig-only but N50 >=100 kb; validation only"
        if contig >= 50_000:
            return "E", "contig-only N50 >=50 kb; breadth-only validation"
    return "REJECT", str(reason or "below E validation floor")


def assembly_sort_key(base, r: Dict[str, Any]) -> Tuple[Any, ...]:
    tier = str(r.get("Panel QC Tier", "REJECT"))
    published = 0 if str(r.get("Assembly Accession", "")) in getattr(base, "REFERENCE_GRADE_ACCESSIONS", set()) else 1
    level = str(r.get("Assembly Level", "")).lower()
    level_rank = 0 if ("complete" in level or "chromosome" in level) else 1 if "scaffold" in level else 2 if "contig" in level else 9
    contig = float(base._as_float(r.get("Contig N50"), 0.0) or 0.0)
    scaffold = float(base._as_float(r.get("Scaffold N50"), 0.0) or 0.0)
    refcat = str(r.get("RefSeq Category", "")).lower()
    cat_rank = 0 if "reference" in refcat else 1 if "representative" in refcat else 2
    gcf = 0 if str(r.get("Assembly Accession", "")).startswith("GCF_") else 1
    return (TIER_RANK.get(tier, 9), published, level_rank, -contig, -scaffold, cat_rank, gcf, str(r.get("Assembly Accession", "")))


def resolve_taxid(base, datasets_exe: str, name: str) -> Optional[int]:
    try:
        return int(base.resolve_taxon(name, datasets_exe)["tax_id"])
    except Exception as e:
        logging.debug("Could not resolve taxonomy label %s: %s", name, e)
        return None


def lineage_for(base, taxrec: Dict[str, Any]) -> List[int]:
    try:
        return [int(x) for x in base.taxonomy_lineage_from_record(taxrec) if x]
    except Exception:
        return []


def classify_cetacean_lineage(lineage: Sequence[int], taxids: Dict[str, Optional[int]]) -> Tuple[str, str]:
    lset = set(int(x) for x in lineage)
    suborder = ""
    for x in ["Mysticeti", "Odontoceti"]:
        if taxids.get(x) in lset:
            suborder = x
            break
    family = "OtherCetacea"
    for fam in CETACEAN_FAMILIES:
        if taxids.get(fam) in lset:
            family = fam
            break
    return suborder, family


def discover_catalog(base, datasets_exe: str, catalog_dir: Path, refresh: bool = False) -> pd.DataFrame:
    catalog_dir.mkdir(parents=True, exist_ok=True)
    path = catalog_dir / "assembly_catalog.tsv"
    meta_path = catalog_dir / "catalog_metadata.json"
    if path.exists() and not refresh:
        logging.info("Using frozen iterative assembly catalog: %s", path)
        return pd.read_csv(path, sep="\t", dtype=str).fillna("")

    taxon_labels = ["Mysticeti", "Odontoceti", *CETACEAN_FAMILIES, *[x[0] for x in OUTGROUP_GROUPS], "Cetacea"]
    taxids = {name: resolve_taxid(base, datasets_exe, name) for name in taxon_labels}

    rows: List[Dict[str, Any]] = []
    queries = [("Cetacea", "cetacean")]
    queries += [(name, role) for name, role in OUTGROUP_GROUPS]
    seen_query_acc: set = set()
    for query_taxon, role in queries:
        logging.info("Catalog discovery: %s", query_taxon)
        recs = base.datasets_json(
            datasets_exe,
            ["summary", "genome", "taxon", query_taxon, "--limit", "all", "--assembly-version", "current", "--exclude-atypical"],
            retries=4, backoff=3.0, allow_failure=True,
        )
        parsed = [base.parse_genome_report(x) for x in recs]
        for r in parsed:
            acc = str(r.get("Assembly Accession", ""))
            if not acc or not re.match(r"^GC[AF]_", acc):
                continue
            key = (query_taxon, acc)
            if key in seen_query_acc:
                continue
            seen_query_acc.add(key)
            rr = dict(r)
            rr["Catalog Query Taxon"] = query_taxon
            rr["Catalog Role"] = role
            tier, reason = all_tier(base, rr)
            rr["Panel QC Tier"] = tier
            rr["Panel QC Rationale"] = reason
            rr["Assembly QC Score"] = base.assembly_quality_score(rr)
            rows.append(rr)

    if not rows:
        raise RuntimeError("NCBI returned no usable assemblies while building iterative catalog")

    df = pd.DataFrame(rows)
    taxid_vals = []
    for x in df.get("Organism TaxID", pd.Series(dtype=object)).tolist():
        try:
            taxid_vals.append(int(float(x)))
        except Exception:
            pass
    taxrecs = base.fetch_taxonomy_records(sorted(set(taxid_vals)), datasets_exe)

    suborders, clades, lineages = [], [], []
    for _, r in df.iterrows():
        tid = base._as_int(r.get("Organism TaxID"))
        lin = lineage_for(base, taxrecs.get(tid, {})) if tid else []
        lineages.append(";".join(map(str, lin)))
        role = str(r.get("Catalog Role", ""))
        if role == "cetacean":
            sub, fam = classify_cetacean_lineage(lin, taxids)
            suborders.append(sub)
            clades.append(fam)
        else:
            suborders.append("")
            clades.append(str(r.get("Catalog Query Taxon", "")))
    df["Catalog Suborder"] = suborders
    df["Catalog Clade"] = clades
    df["Taxonomy Lineage TaxIDs"] = lineages

    # De-duplicate rows caused by overlapping taxon queries. Cetacea rows win for cetaceans;
    # otherwise the most specific query is retained.
    df["_role_rank"] = df["Catalog Role"].map({"cetacean": 0, "hippo": 1, "land": 2}).fillna(9)
    df = df.sort_values(["Assembly Accession", "_role_rank"]).drop_duplicates("Assembly Accession", keep="first").drop(columns="_role_rank")
    df.to_csv(path, sep="\t", index=False)
    meta_path.write_text(json.dumps({
        "catalog_version": CATALOG_VERSION,
        "created": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "assembly_rows": len(df),
        "species": int(df["Species Key"].nunique()),
        "taxon_ids": taxids,
        "quality_policy": {
            "A_B": "formal PRIMARY eligible",
            "C": "v3.2 validation tier",
            "D": "relaxed validation-only tier",
            "E": "breadth-only validation tier",
        },
    }, indent=2))
    return df.fillna("")


def floor_allows(tier: str, floor: str) -> bool:
    return TIER_RANK.get(str(tier), 99) <= TIER_RANK.get(str(floor), 99)


def representative_by_species(base, catalog: pd.DataFrame, floor: str) -> pd.DataFrame:
    d = catalog[catalog["Panel QC Tier"].map(lambda x: floor_allows(str(x), floor))].copy()
    if d.empty:
        return d
    rows = []
    for sp, g in d.groupby("Species Key", sort=False):
        recs = g.to_dict(orient="records")
        recs.sort(key=lambda r: assembly_sort_key(base, r))
        rows.append(recs[0])
    return pd.DataFrame(rows)


def normalize_panel_row(r: Dict[str, Any], iteration: int, reason: str, slot: Optional[str] = None) -> Dict[str, Any]:
    rr = dict(r)
    role = str(rr.get("Catalog Role", rr.get("Panel Role", "")))
    sub = str(rr.get("Catalog Suborder", rr.get("Panel Suborder", "")))
    clade = str(rr.get("Catalog Clade", rr.get("Panel Clade", "")))
    tier = str(rr.get("Panel QC Tier", "REJECT"))
    rr["Panel Role"] = role
    rr["Panel Suborder"] = sub
    rr["Panel Clade"] = clade
    rr["Panel Analysis Tier"] = "PRIMARY" if tier in {"A", "B"} else "VALIDATION"
    rr["Panel Slot"] = slot or str(rr.get("Panel Slot", "")) or f"iter{iteration:02d}_{base_slug(clade)}_{base_slug(rr.get('Species Key',''))}"
    rr["Iteration Added"] = int(rr.get("Iteration Added", iteration) or iteration)
    rr["Iteration Sampling Reason"] = reason
    rr["Panel Version"] = f"iterative-v1-iteration-{iteration:02d}"
    return rr


def base_slug(s: Any) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", str(s)).strip("_").lower() or "x"


def load_previous_panel(root: Path, gene: str, iteration: int) -> pd.DataFrame:
    if iteration <= 1:
        return pd.DataFrame()
    prev = root / f"iteration_{iteration-1:02d}" / gene / "inputs" / "selected_species_panel.tsv"
    if not prev.exists():
        raise RuntimeError(
            f"Iteration {iteration-1} has not been completed for {gene}. Run iterations sequentially so the reference, "
            f"analysis reuse, and convergence diagnostics remain comparable. Missing: {prev}"
        )
    return pd.read_csv(prev, sep="\t", dtype=str).fillna("")


def select_iteration_panel(base, catalog: pd.DataFrame, previous: pd.DataFrame,
                           config: Dict[str, Any], iteration: int,
                           core_panel: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    if iteration == 1:
        if core_panel is None or core_panel.empty:
            raise RuntimeError("Iteration 1 requires the v3.2 core panel")
        out = core_panel.copy()
        if "Iteration Added" not in out.columns:
            out["Iteration Added"] = 1
        out["Iteration Sampling Reason"] = "strict v3.2 core phylogenetic panel"
        out["Panel Version"] = "iterative-v1-iteration-01"
        return out.reset_index(drop=True)

    floor = str(config["validation_floor"])
    reps = representative_by_species(base, catalog, floor)
    if reps.empty:
        raise RuntimeError("No assemblies pass this iteration's inclusion floor")

    selected: Dict[str, Dict[str, Any]] = {}
    # Preserve every earlier representative exactly. The panel is cumulative by design.
    for _, r in previous.iterrows():
        selected[str(r["Species Key"])] = dict(r)

    def add_group(g: pd.DataFrame, quota: int, role: str, clade: str) -> None:
        if quota <= 0 or g.empty:
            return
        current = [x for x in selected.values() if str(x.get("Panel Role", "")) == role and str(x.get("Panel Clade", "")) == clade]
        need = max(0, quota - len(current))
        if need == 0:
            return
        candidates = g.to_dict(orient="records")
        candidates.sort(key=lambda r: assembly_sort_key(base, r))
        for r in candidates:
            sp = str(r.get("Species Key", ""))
            if not sp or sp in selected:
                continue
            tier = str(r.get("Panel QC Tier", "REJECT"))
            why = (
                f"iteration {iteration}: added {clade} species for phylogenetic breadth; {tier} is formal PRIMARY eligible"
                if tier in {"A", "B"} else
                f"iteration {iteration}: added {clade} species for phylogenetic breadth at relaxed {tier} validation tier"
            )
            selected[sp] = normalize_panel_row(r, iteration, why)
            need -= 1
            if need <= 0:
                break

    # Cetacean family breadth. Every family receives its own quota, preventing a large
    # Delphinidae assembly set from crowding out rare river-dolphin or ziphiid lineages.
    for fam in CETACEAN_FAMILIES + ["OtherCetacea"]:
        g = reps[(reps["Catalog Role"] == "cetacean") & (reps["Catalog Clade"] == fam)]
        add_group(g, int(config["family_quota"]), "cetacean", fam)

    # Terrestrial outgroups are also broadened gradually.
    for clade, role in OUTGROUP_GROUPS:
        g = reps[(reps["Catalog Role"] == role) & (reps["Catalog Clade"] == clade)]
        add_group(g, int(config["outgroup_quota"]), role, clade)

    out = pd.DataFrame(list(selected.values())).fillna("")
    # Normalize legacy iteration-1 rows against the catalog where possible so family labels
    # are consistent in convergence summaries.
    cbysp = {str(r["Species Key"]): r for _, r in reps.iterrows()}
    fixed = []
    for _, r in out.iterrows():
        rr = dict(r)
        sp = str(rr.get("Species Key", ""))
        cr = cbysp.get(sp)
        if cr is not None:
            rr["Panel Role"] = str(cr.get("Catalog Role", rr.get("Panel Role", "")))
            rr["Panel Suborder"] = str(cr.get("Catalog Suborder", rr.get("Panel Suborder", "")))
            rr["Panel Clade"] = str(cr.get("Catalog Clade", rr.get("Panel Clade", "")))
            if not rr.get("Panel QC Tier"):
                rr["Panel QC Tier"] = cr.get("Panel QC Tier", "")
        if str(rr.get("Panel QC Tier", "")) in {"A", "B"}:
            rr["Panel Analysis Tier"] = "PRIMARY"
        else:
            rr["Panel Analysis Tier"] = "VALIDATION"
        fixed.append(rr)
    out = pd.DataFrame(fixed).fillna("")
    out["_tier"] = out["Panel Analysis Tier"].map({"PRIMARY": 0, "VALIDATION": 1}).fillna(9)
    out["_role"] = out["Panel Role"].map({"hippo": 0, "land": 1, "cetacean": 2}).fillna(9)
    out = out.sort_values(["_role", "Panel Clade", "_tier", "Species Key"]).drop(columns=["_tier", "_role"]).reset_index(drop=True)
    return out


def select_replicate_assemblies(base, catalog: pd.DataFrame, panel: pd.DataFrame,
                                 config: Dict[str, Any], iteration: int) -> pd.DataFrame:
    nper = int(config.get("replicates_per_species", 0))
    max_total = int(config.get("max_replicate_genomes", 0))
    if nper <= 0 or max_total <= 0:
        return pd.DataFrame()
    floor = str(config["validation_floor"])
    out = []
    # Prioritize cetacean, hippo, then other land species. Within a species, require a
    # genuinely independent assembly rather than the paired GCA/GCF mirror.
    prow = panel.copy()
    prow["_role"] = prow["Panel Role"].map({"cetacean": 0, "hippo": 1, "land": 2}).fillna(9)
    prow = prow.sort_values(["_role", "Panel Clade", "Species Key"])
    for _, p in prow.iterrows():
        sp = str(p["Species Key"])
        repacc = str(p["Assembly Accession"])
        pair = str(p.get("Assembly Paired Assembly Accession", ""))
        g = catalog[(catalog["Species Key"] == sp) & catalog["Panel QC Tier"].map(lambda x: floor_allows(str(x), floor))].copy()
        candidates = []
        for r in g.to_dict(orient="records"):
            acc = str(r.get("Assembly Accession", ""))
            rpair = str(r.get("Assembly Paired Assembly Accession", ""))
            if not acc or acc == repacc:
                continue
            if pair and acc == pair:
                continue
            if rpair and rpair == repacc:
                continue
            candidates.append(r)
        candidates.sort(key=lambda r: assembly_sort_key(base, r))
        for r in candidates[:nper]:
            rr = normalize_panel_row(r, iteration, "independent within-species assembly replicate", slot=f"replicate_{base_slug(sp)}")
            rr["Panel Analysis Tier"] = "REPLICATE"
            rr["Representative Assembly Accession"] = repacc
            out.append(rr)
            if len(out) >= max_total:
                return pd.DataFrame(out)
    return pd.DataFrame(out)


def cache_path(base, cache_root: Path, accession: str) -> Path:
    return cache_root / "genomes" / base.safe_name(accession) / f"{base.safe_name(accession)}.genomic.fna.gz"


def annotate_cache_status(base, df: pd.DataFrame, cache_root: Path) -> pd.DataFrame:
    if df is None or df.empty:
        return pd.DataFrame() if df is None else df.copy()
    d = df.copy()
    present, est = [], []
    for _, r in d.iterrows():
        acc = str(r.get("Assembly Accession", ""))
        present.append(cache_path(base, cache_root, acc).exists())
        try:
            bases = float(r.get("Total Sequence Length", 0) or 0)
        except Exception:
            bases = 0.0
        est.append(bases * 0.35 / (1024 ** 3))
    d["Genome Already Cached"] = present
    d["Estimated Compressed GiB If New"] = est
    return d


def apply_validation_download_cap(base, panel: pd.DataFrame, replicates: pd.DataFrame,
                                  cache_root: Path, cap_gb: float) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Optional cap. Never removes PRIMARY. Removes newest validation/replicate rows first."""
    if cap_gb <= 0:
        return panel, replicates, pd.DataFrame()
    p = annotate_cache_status(base, panel, cache_root)
    r = annotate_cache_status(base, replicates, cache_root)
    primary_new = p[(p["Panel Analysis Tier"] == "PRIMARY") & (~p["Genome Already Cached"])]["Estimated Compressed GiB If New"].sum()
    budget_remaining = max(0.0, cap_gb - float(primary_new))
    skipped = []

    def trim(d: pd.DataFrame, tier_col: str) -> pd.DataFrame:
        nonlocal budget_remaining, skipped
        if d.empty:
            return d
        keep_idx = []
        # Cached entries cost no new download budget. For new validation rows, prioritize
        # better tier and greater phylogenetic breadth (one per clade before extras).
        seen_clade = Counter()
        candidates = []
        for idx, row in d.iterrows():
            if tier_col == "Panel Analysis Tier" and row.get(tier_col) == "PRIMARY":
                keep_idx.append(idx)
                continue
            if bool(row.get("Genome Already Cached")):
                keep_idx.append(idx)
                seen_clade[str(row.get("Panel Clade", ""))] += 1
                continue
            candidates.append((idx, row))
        candidates.sort(key=lambda x: (
            seen_clade[str(x[1].get("Panel Clade", ""))],
            TIER_RANK.get(str(x[1].get("Panel QC Tier", "REJECT")), 9),
            float(x[1].get("Estimated Compressed GiB If New", 999) or 999),
        ))
        for idx, row in candidates:
            need = float(row.get("Estimated Compressed GiB If New", 0) or 0)
            if need <= budget_remaining + 1e-9:
                keep_idx.append(idx)
                budget_remaining -= need
                seen_clade[str(row.get("Panel Clade", ""))] += 1
            else:
                s = dict(row)
                s["Skip Reason"] = f"new-download cap {cap_gb:.2f} GiB; validation/replicate pruned before PRIMARY"
                skipped.append(s)
        return d.loc[sorted(keep_idx)].copy() if keep_idx else d.iloc[0:0].copy()

    p2 = trim(p, "Panel Analysis Tier")
    r2 = trim(r, "Panel Analysis Tier")
    return p2.drop(columns=[c for c in ["Genome Already Cached", "Estimated Compressed GiB If New"] if c in p2.columns]), \
           r2.drop(columns=[c for c in ["Genome Already Cached", "Estimated Compressed GiB If New"] if c in r2.columns]), \
           pd.DataFrame(skipped)


def deepest_common_lineage(lineages: Sequence[Sequence[int]]) -> Optional[int]:
    ls = [list(x) for x in lineages if x]
    if not ls:
        return None
    common = set(ls[0])
    for x in ls[1:]:
        common &= set(x)
    if not common:
        return None
    # choose the common taxid deepest in the first lineage
    return max(common, key=lambda x: ls[0].index(x) if x in ls[0] else -1)


def build_dynamic_taxonomy_tree(base, panel: pd.DataFrame, datasets_exe: str, outpath: Path) -> Path:
    """Build a taxonomy-backed tree for an arbitrary number of sampled species.

    Major molecular-dating nodes are explicitly aliased where possible so the v3.2 age
    dictionary and branch-specific Meredith machinery remain usable.
    """
    if panel.empty:
        raise RuntimeError("Cannot build a tree from an empty panel")
    pairs = []
    for _, r in panel.drop_duplicates("Species Key").iterrows():
        tid = base._as_int(r.get("Organism TaxID"))
        sp = str(r.get("Species Key", ""))
        if tid and sp:
            pairs.append((sp, int(tid), str(r.get("Panel Role", "")), str(r.get("Panel Suborder", "")), str(r.get("Panel Clade", ""))))
    if len(pairs) < 2:
        raise RuntimeError("Too few taxonomy-resolved species to build the iterative tree")
    recs = base.fetch_taxonomy_records([x[1] for x in pairs], datasets_exe)
    lineages: Dict[str, List[int]] = {}
    for sp, tid, *_ in pairs:
        lin = lineage_for(base, recs.get(tid, {}))
        if tid and (not lin or lin[-1] != tid):
            lin = list(lin) + [tid]
        lineages[sp] = lin
    root = deepest_common_lineage(list(lineages.values()))
    if root is None:
        raise RuntimeError("Could not identify a common taxonomy root for the selected panel")

    used_taxids = set()
    for lin in lineages.values():
        if root in lin:
            used_taxids.update(lin[lin.index(root):])
    allrecs = base.fetch_taxonomy_records(sorted(used_taxids), datasets_exe)
    names = {tid: base.taxonomy_record_name(rec) or f"taxid_{tid}" for tid, rec in allrecs.items()}

    children: Dict[int, set] = defaultdict(set)
    tip_name: Dict[int, str] = {}
    for sp, tid, *_ in pairs:
        lin = lineages.get(sp, [])
        if root not in lin:
            continue
        path = lin[lin.index(root):]
        for a, b in zip(path, path[1:]):
            children[int(a)].add(int(b))
        tip_name[int(path[-1])] = sp

    # Build canonical aliases for the eight dated v3.2 nodes from the sampled taxa themselves.
    alias: Dict[int, str] = {}
    rowmeta = {str(r["Species Key"]): r for _, r in panel.drop_duplicates("Species Key").iterrows()}

    def lca_for_species(species: Iterable[str]) -> Optional[int]:
        lins = [lineages[s] for s in species if s in lineages]
        return deepest_common_lineage(lins)

    all_cet = [sp for sp in lineages if str(rowmeta.get(sp, {}).get("Panel Role", "")) == "cetacean"]
    mys = [sp for sp in all_cet if str(rowmeta.get(sp, {}).get("Panel Suborder", "")) == "Mysticeti"]
    odo = [sp for sp in all_cet if str(rowmeta.get(sp, {}).get("Panel Suborder", "")) == "Odontoceti"]
    hip = [sp for sp in lineages if str(rowmeta.get(sp, {}).get("Panel Role", "")) == "hippo"]
    groups = {
        "Cetacea": all_cet,
        "Mysticeti": mys,
        "Odontoceti": odo,
        "Delphinidae": [sp for sp in all_cet if str(rowmeta.get(sp, {}).get("Panel Clade", "")) == "Delphinidae"],
        "Physeteroidea": [sp for sp in all_cet if str(rowmeta.get(sp, {}).get("Panel Clade", "")) in {"Physeteridae", "Kogiidae"}],
        "Balaenopteroidea": [sp for sp in all_cet if str(rowmeta.get(sp, {}).get("Panel Clade", "")) in {"Balaenopteridae", "Eschrichtiidae"}],
        "Delphinoidea": [sp for sp in all_cet if str(rowmeta.get(sp, {}).get("Panel Clade", "")) in {"Monodontidae", "Phocoenidae", "Delphinidae"}],
        "Whippomorpha": hip + all_cet,
    }
    for label, spp in groups.items():
        if len(set(spp)) >= 2:
            node = lca_for_species(spp)
            if node is not None:
                alias[int(node)] = label
    alias[int(root)] = alias.get(int(root), "Cetartiodactyla")

    def q(s: str) -> str:
        return "'" + str(s).replace("'", "''") + "'"

    def internal_label(tid: int) -> str:
        if tid in alias:
            return alias[tid]
        nm = names.get(tid, f"taxid_{tid}")
        return re.sub(r"[^A-Za-z0-9_.-]+", "_", nm).strip("_") or f"taxid_{tid}"

    preserve_ids = set(alias)

    def render(tid: int) -> str:
        kids = sorted(children.get(tid, []), key=lambda x: names.get(x, str(x)))
        if not kids:
            return q(tip_name.get(tid, names.get(tid, f"taxid_{tid}")))
        rendered = [render(k) for k in kids]
        if tid in tip_name:
            rendered.append(q(tip_name[tid]))
        if len(rendered) == 1 and tid not in preserve_ids:
            return rendered[0]
        return "(" + ",".join(rendered) + ")" + internal_label(tid)

    newick = render(int(root)) + ";\n"
    outpath.parent.mkdir(parents=True, exist_ok=True)
    outpath.write_text(newick)
    return outpath


def copytree_hardlink(src: Path, dst: Path) -> None:
    """Hard-link immutable completed analysis files when possible; fall back to copy2."""
    if dst.exists():
        return
    for root, dirs, files in os.walk(src):
        rel = Path(root).relative_to(src)
        dstd = dst / rel
        dstd.mkdir(parents=True, exist_ok=True)
        for fn in files:
            s = Path(root) / fn
            d = dstd / fn
            try:
                os.link(s, d)
            except OSError:
                shutil.copy2(s, d)


def reusable_analysis_dir(adir: Path) -> bool:
    p = adir / "analysis.json"
    if not p.exists():
        return False
    try:
        x = json.loads(p.read_text())
        return x.get("status") in {"ok", "no_primary_reference_hit", "no_blast_hit"} and bool(x.get("target_cds_reference_projection", ""))
    except Exception:
        return False


def seed_previous_analyses(base, previous_out: Path, current_out: Path, panel: pd.DataFrame) -> int:
    if not previous_out.exists():
        return 0
    n = 0
    for _, r in panel.iterrows():
        acc = str(r.get("Assembly Accession", ""))
        if not acc:
            continue
        src = previous_out / "assemblies" / base.safe_name(acc)
        dst = current_out / "assemblies" / base.safe_name(acc)
        if reusable_analysis_dir(src) and not dst.exists():
            copytree_hardlink(src, dst)
            n += 1
    if n:
        logging.info("Seeded %d completed assembly analyses from the previous iteration", n)
    return n


def snapshot_shared_reference(iter_out: Path, shared_ref: Path) -> None:
    shared_ref.mkdir(parents=True, exist_ok=True)
    for fn in ["reference_exons.fa", "reference_cds.fa"]:
        src = iter_out / fn
        if src.exists():
            shutil.copy2(src, shared_ref / fn)
    srcdir = iter_out / "references"
    dstdir = shared_ref / "references"
    if srcdir.exists():
        if dstdir.exists():
            shutil.rmtree(dstdir)
        shutil.copytree(srcdir, dstdir)
    (shared_ref / "REFERENCE_FROZEN.txt").write_text(
        "Reference coordinate system frozen from iteration 1. All later iterations reuse these exact reference exon/CDS coordinates so event positions remain directly comparable.\n"
    )


def reusable_reference_selector(base, shared_ref: Path):
    def selector(gene: str, taxon_info: Dict[str, Any], targets: pd.DataFrame,
                 datasets_exe: str, outdir: Path, **kwargs) -> Dict[str, Any]:
        if not (shared_ref / "reference_exons.fa").exists() or not (shared_ref / "references" / "discovery_queries.fa").exists():
            raise RuntimeError("Shared iteration-1 reference is missing; rerun iteration 1")
        shutil.copy2(shared_ref / "reference_exons.fa", outdir / "reference_exons.fa")
        if (shared_ref / "reference_cds.fa").exists():
            shutil.copy2(shared_ref / "reference_cds.fa", outdir / "reference_cds.fa")
        dstrefs = outdir / "references"
        if not dstrefs.exists():
            shutil.copytree(shared_ref / "references", dstrefs)
        manifest_path = dstrefs / "reference_manifest.tsv"
        manifest = []
        if manifest_path.exists():
            try:
                manifest = pd.read_csv(manifest_path, sep="\t").fillna("").to_dict(orient="records")
            except Exception:
                manifest = []
        primary = manifest[0] if manifest else {"taxname": "frozen iteration-1 reference", "transcript_accession": ""}
        return {
            "manifest": manifest,
            "primary": primary,
            "primary_exons": outdir / "reference_exons.fa",
            "primary_cds": outdir / "reference_cds.fa",
            "discovery_queries": dstrefs / "discovery_queries.fa",
        }
    return selector


def analysis_state(result: Dict[str, Any]) -> Tuple[str, float, List[Dict[str, Any]]]:
    if not result or result.get("status") != "ok":
        return "UNKNOWN", float("nan"), []
    ex = result.get("exons", []) or []
    n = len(ex)
    callable_n = sum(1 for x in ex if x.get("confidence") in {"HIGH", "MEDIUM"} and float(x.get("coverage", 0) or 0) >= 0.70)
    cf = callable_n / n if n else 0.0
    disruptive = [e for e in result.get("events", []) if e.get("gene_disrupting") and e.get("confidence") in {"HIGH", "MEDIUM"}]
    provisional = [e for e in disruptive if str(e.get("event_type", "")).startswith("potential_splice_") or str(e.get("event_type", "")).startswith("candidate_")]
    derived = [e for e in disruptive if str(e.get("event_type", "")) == "frameshift_induced_stop"]
    strong = [e for e in disruptive if e not in provisional and e not in derived]
    if strong:
        return "LOST", cf, strong
    if provisional:
        return "UNKNOWN", cf, provisional
    if cf >= 0.80:
        return "INTACT", cf, []
    return "UNKNOWN", cf, []


def event_signature(e: Dict[str, Any]) -> str:
    vals = [
        str(e.get("event_type", "")), str(e.get("exon_index", e.get("exon", ""))),
        str(e.get("cds_pos", "")), str(e.get("exon_pos", "")), str(e.get("length", "")),
        str(e.get("reference_codon", "")), str(e.get("motif", "")),
    ]
    return "|".join(vals)


def run_replicate_validation(base, args: argparse.Namespace, iter_out: Path,
                             replicates: pd.DataFrame, cache_root: Path,
                             previous_out: Optional[Path]) -> pd.DataFrame:
    if replicates is None or replicates.empty or args.skip_replicates:
        return pd.DataFrame()
    datasets_exe = base.require_exe("datasets", required=True)
    blastn_exe = base.require_exe("blastn", required=True)
    rep_root = iter_out / "replicate_validation"
    rep_root.mkdir(parents=True, exist_ok=True)
    reps_path = rep_root / "selected_replicate_assemblies.tsv"
    replicates.to_csv(reps_path, sep="\t", index=False)

    if previous_out:
        prev_rep = previous_out / "replicate_validation"
        if prev_rep.exists():
            seed_previous_analyses(base, prev_rep, rep_root, replicates)

    refs = {
        "primary_exons": iter_out / "reference_exons.fa",
        "discovery_queries": iter_out / "references" / "discovery_queries.fa",
    }
    ref_exons, ref_cds = base.load_reference_exons(Path(refs["primary_exons"]))
    ns = SimpleNamespace(
        gene=args.gene, resume=True, min_free_space_gb=args.min_free_space_gb,
        blast_threads=args.blast_threads,
    )
    adict = base._analysis_namespace_for_cetacean(ns, rep_root, refs, blastn_exe, datasets_exe)
    refser = [base.asdict(e) for e in ref_exons]
    scratch = cache_root / "scratch"
    for i, row in enumerate(replicates.to_dict(orient="records"), 1):
        acc = str(row["Assembly Accession"])
        analysis_json = rep_root / "assemblies" / base.safe_name(acc) / "analysis.json"
        if reusable_analysis_dir(analysis_json.parent):
            logging.info("[replicate %d/%d] resume %s", i, len(replicates), acc)
            continue
        logging.info("[replicate %d/%d] %s | %s", i, len(replicates), acc, row.get("Species Key", ""))
        base.ensure_disk_headroom(cache_root, base._as_int(row.get("Total Sequence Length")), args.min_free_space_gb)
        gz = base.ensure_shared_compressed_genome(row, cache_root, datasets_exe)
        fna = base.materialize_genome(gz, scratch, acc)
        try:
            base.analyze_assembly(row, adict, refser, ref_cds, {acc: str(fna)})
        finally:
            fna.unlink(missing_ok=True)
            for suffix in [".fai", ".nhr", ".nin", ".nsq"]:
                Path(str(fna) + suffix).unlink(missing_ok=True)

    primary_states = base._safe_read_tsv(iter_out / "tables" / "species_gene_state.tsv")
    state_by_sp = {str(r.species_key): str(r.gene_state) for _, r in primary_states.iterrows()} if not primary_states.empty else {}
    representative_results = {}
    for p in (iter_out / "assemblies").glob("*/analysis.json"):
        try:
            x = json.loads(p.read_text())
            representative_results[str(x.get("species_key", ""))] = x
        except Exception:
            pass
    rows = []
    for _, rr in replicates.iterrows():
        acc = str(rr["Assembly Accession"])
        p = rep_root / "assemblies" / base.safe_name(acc) / "analysis.json"
        try:
            rx = json.loads(p.read_text()) if p.exists() else {}
        except Exception:
            rx = {}
        sp = str(rr.get("Species Key", ""))
        rstate, rcall, rev = analysis_state(rx)
        pstate = state_by_sp.get(sp, "UNKNOWN")
        px = representative_results.get(sp, {})
        _, pcall, pev = analysis_state(px)
        psig = {event_signature(e) for e in pev}
        rsig = {event_signature(e) for e in rev}
        union = psig | rsig
        jac = len(psig & rsig) / len(union) if union else 1.0
        callable_agreement = pstate in {"LOST", "INTACT"} and rstate in {"LOST", "INTACT"}
        rows.append({
            "species_key": sp,
            "representative_assembly": rr.get("Representative Assembly Accession", ""),
            "replicate_assembly": acc,
            "replicate_qc_tier": rr.get("Panel QC Tier", ""),
            "representative_state": pstate,
            "replicate_state": rstate,
            "representative_callable_exon_fraction": pcall,
            "replicate_callable_exon_fraction": rcall,
            "state_comparison_callable": callable_agreement,
            "state_agreement": (pstate == rstate) if callable_agreement else None,
            "strong_event_jaccard": jac,
            "representative_strong_event_count": len(psig),
            "replicate_strong_event_count": len(rsig),
            "interpretation": (
                "concordant independent assembly" if callable_agreement and pstate == rstate and jac >= 0.5 else
                "state concordant but exact lesion set differs" if callable_agreement and pstate == rstate else
                "ASSEMBLY CONFLICT: callable state differs" if callable_agreement else
                "one or both assemblies not confidently callable"
            ),
        })
    df = pd.DataFrame(rows)
    (iter_out / "tables").mkdir(parents=True, exist_ok=True)
    df.to_csv(iter_out / "tables" / "within_species_replication.tsv", sep="\t", index=False)
    return df


def read_iteration_metrics(base, root: Path, gene: str, iteration: int) -> Optional[Dict[str, Any]]:
    out = root / f"iteration_{iteration:02d}" / gene
    states = base._safe_read_tsv(out / "tables" / "primary_species_gene_state.tsv")
    if states.empty:
        return None
    panel = base._safe_read_tsv(out / "inputs" / "selected_species_panel.tsv")
    validation = base._safe_read_tsv(out / "tables" / "validation_species_gene_state.tsv")
    origins = base._safe_read_tsv(out / "tables" / "gene_loss_origin_branches.tsv")
    events = base._safe_read_tsv(out / "tables" / "event_catalog.tsv")
    timing_summary = base._safe_read_tsv(out / "selection_and_timing" / "meredith_loss_timing_summary_by_origin.tsv")
    repl = base._safe_read_tsv(out / "tables" / "within_species_replication.tsv")

    primary = panel[panel.get("Panel Analysis Tier", pd.Series(index=panel.index, dtype=str)).astype(str) == "PRIMARY"] if not panel.empty else pd.DataFrame()
    valpanel = panel[panel.get("Panel Analysis Tier", pd.Series(index=panel.index, dtype=str)).astype(str) == "VALIDATION"] if not panel.empty else pd.DataFrame()
    callable_n = int(states.gene_state.isin(["LOST", "INTACT"]).sum())
    callability = callable_n / len(states) if len(states) else float("nan")
    cet = panel[panel.get("Panel Role", pd.Series(index=panel.index, dtype=str)).astype(str) == "cetacean"] if not panel.empty else pd.DataFrame()
    fams = set(str(x) for x in cet.get("Panel Clade", pd.Series(dtype=str)).tolist() if str(x))
    family_coverage = min(1.0, len(fams & set(CETACEAN_FAMILIES)) / max(1, len(CETACEAN_FAMILIES)))
    outgroups = set(str(x) for x in panel.get("Panel Clade", pd.Series(dtype=str)).tolist() if str(x) in {g[0] for g in OUTGROUP_GROUPS})
    outgroup_coverage = min(1.0, len(outgroups) / max(1, len(OUTGROUP_GROUPS)))
    breadth = 0.75 * family_coverage + 0.25 * outgroup_coverage
    qvals = [TIER_SCORE.get(str(x), 0.0) for x in primary.get("Panel QC Tier", pd.Series(dtype=str)).tolist()]
    assembly_quality = sum(qvals) / len(qvals) if qvals else float("nan")

    disruptive = events[events.get("gene_disrupting", pd.Series(index=events.index, dtype=bool)).astype(str).str.lower().isin(["true", "1"])] if not events.empty else pd.DataFrame()
    if not disruptive.empty:
        corroborated = []
        for _, r in disruptive.iterrows():
            pp = float(r.get("primary_positive_species", 0) or 0)
            vp = float(r.get("validation_positive_species", 0) or 0)
            corroborated.append(min(1.0, (pp + 0.5 * vp) / 2.0))
        event_corroboration = sum(corroborated) / len(corroborated)
    else:
        event_corroboration = float("nan")

    if not repl.empty and "state_comparison_callable" in repl.columns:
        rr = repl[repl.state_comparison_callable.astype(str).str.lower().isin(["true", "1"])]
        replicate_agreement = float(rr.state_agreement.astype(str).str.lower().isin(["true", "1"]).mean()) if len(rr) else float("nan")
    else:
        replicate_agreement = float("nan")

    cet_losses = origins[(origins.get("transition_type", pd.Series(index=origins.index, dtype=str)) == "LOSS") &
                         (origins.get("scope", pd.Series(index=origins.index, dtype=str)) == "CETACEAN")] if not origins.empty else pd.DataFrame()
    loss_origins = set(str(x) for x in cet_losses.get("child_node", pd.Series(dtype=str)).tolist() if str(x))
    if len(cet_losses):
        valid_ids = set()
        if not timing_summary.empty:
            for _, r in timing_summary.iterrows():
                if str(r.get("scope", "")) == "CETACEAN" and float(r.get("canonical_valid_estimates", 0) or 0) > 0:
                    valid_ids.add(str(r.get("loss_origin", "")))
        timing_validity = len(valid_ids & loss_origins) / len(loss_origins) if loss_origins else float("nan")
    else:
        timing_validity = float("nan")

    return {
        "iteration": iteration,
        "iteration_dir": str(out),
        "panel_species": int(panel["Species Key"].nunique()) if not panel.empty else 0,
        "primary_species": int(primary["Species Key"].nunique()) if not primary.empty else 0,
        "validation_species": int(valpanel["Species Key"].nunique()) if not valpanel.empty else 0,
        "primary_lost": int((states.gene_state == "LOST").sum()),
        "primary_intact": int((states.gene_state == "INTACT").sum()),
        "primary_unknown": int((states.gene_state == "UNKNOWN").sum()),
        "primary_callable_fraction": callability,
        "cetacean_families_represented": len(fams & set(CETACEAN_FAMILIES)),
        "cetacean_family_coverage_score": family_coverage,
        "outgroup_groups_represented": len(outgroups),
        "phylogenetic_breadth_score": breadth,
        "primary_assembly_quality_score": assembly_quality,
        "disruptive_event_groups": len(disruptive),
        "event_corroboration_score": event_corroboration,
        "replicate_comparisons": len(repl),
        "replicate_state_agreement_score": replicate_agreement,
        "cetacean_loss_origin_count": len(loss_origins),
        "cetacean_loss_origins": " | ".join(sorted(loss_origins)),
        "meredith_validity_score": timing_validity,
        "canonical_timed_origins": int((timing_summary.get("canonical_valid_estimates", pd.Series(dtype=float)).fillna(0).astype(float) > 0).sum()) if not timing_summary.empty else 0,
    }


def jaccard_strings(a: str, b: str) -> float:
    sa = {x.strip() for x in str(a).split("|") if x.strip()}
    sb = {x.strip() for x in str(b).split("|") if x.strip()}
    if not sa and not sb:
        return 1.0
    if not sa or not sb:
        return 0.0
    return len(sa & sb) / len(sa | sb)


def weighted_reliability(m: Dict[str, Any], origin_stability: float) -> Tuple[float, str]:
    components = {
        "callability": (m.get("primary_callable_fraction"), 0.22),
        "phylogenetic_breadth": (m.get("phylogenetic_breadth_score"), 0.20),
        "primary_assembly_quality": (m.get("primary_assembly_quality_score"), 0.15),
        "event_corroboration": (m.get("event_corroboration_score"), 0.15),
        "within_species_replication": (m.get("replicate_state_agreement_score"), 0.10),
        "loss_origin_stability": (origin_stability, 0.10),
        "meredith_model_validity": (m.get("meredith_validity_score"), 0.08),
    }
    num = den = 0.0
    used = []
    for name, (v, w) in components.items():
        try:
            vf = float(v)
        except Exception:
            continue
        if not math.isfinite(vf):
            continue
        vf = max(0.0, min(1.0, vf))
        num += vf * w
        den += w
        used.append(f"{name}={vf:.3f}")
    return (100.0 * num / den if den else float("nan"), "; ".join(used))


def update_convergence(base, root: Path, gene: str, upto: int) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Path]:
    conv = root / "convergence" / gene
    conv.mkdir(parents=True, exist_ok=True)
    metrics = []
    prev = None
    for i in range(1, upto + 1):
        m = read_iteration_metrics(base, root, gene, i)
        if m is None:
            continue
        if prev is None:
            stability = float("nan")
            age_shift = float("nan")
        else:
            stability = jaccard_strings(prev.get("cetacean_loss_origins", ""), m.get("cetacean_loss_origins", ""))
            # branch-specific timing shifts are represented in the long table; this scalar
            # is filled below from matching origins.
            age_shift = float("nan")
        rel, detail = weighted_reliability(m, stability)
        m["loss_origin_jaccard_vs_previous"] = stability
        m["reliability_index_0_100"] = rel
        m["reliability_components"] = detail
        metrics.append(m)
        prev = m
    mdf = pd.DataFrame(metrics)

    # Long-form timing convergence.
    timing_rows = []
    for i in range(1, upto + 1):
        out = root / f"iteration_{i:02d}" / gene
        summ = base._safe_read_tsv(out / "selection_and_timing" / "meredith_loss_timing_summary_by_origin.tsv")
        origins = base._safe_read_tsv(out / "tables" / "gene_loss_origin_branches.tsv")
        if summ.empty and origins.empty:
            continue
        if not origins.empty:
            ometa = {str(r.get("transition_id", "")): r for _, r in origins.iterrows()}
        else:
            ometa = {}
        if summ.empty:
            for oid, r in ometa.items():
                timing_rows.append({"iteration": i, "loss_id": oid, "loss_origin": r.get("child_node", ""), "scope": r.get("scope", ""),
                                    "canonical_valid_estimates": 0, "canonical_meredith_median_age_ma": None})
        else:
            for _, r in summ.iterrows():
                x = dict(r)
                x["iteration"] = i
                timing_rows.append(x)
    tdf = pd.DataFrame(timing_rows)
    if not tdf.empty:
        tdf = tdf.sort_values(["loss_origin", "iteration"])
        tdf["canonical_median_age_shift_ma_vs_previous_same_origin"] = float("nan")
        for origin, g in tdf.groupby("loss_origin"):
            prev_age = None
            for idx in g.sort_values("iteration").index:
                age = pd.to_numeric(pd.Series([tdf.at[idx, "canonical_meredith_median_age_ma"]]), errors="coerce").iloc[0] if "canonical_meredith_median_age_ma" in tdf.columns else float("nan")
                if prev_age is not None and pd.notna(age):
                    tdf.at[idx, "canonical_median_age_shift_ma_vs_previous_same_origin"] = abs(float(age) - float(prev_age))
                if pd.notna(age):
                    prev_age = float(age)

    # Long-form event convergence, keyed by stable event_key rather than iteration-local EVT id.
    event_rows = []
    for i in range(1, upto + 1):
        out = root / f"iteration_{i:02d}" / gene
        ev = base._safe_read_tsv(out / "tables" / "event_catalog.tsv")
        if ev.empty:
            continue
        for _, r in ev.iterrows():
            event_rows.append({
                "iteration": i, "event_key": r.get("event_key", ""), "event_id": r.get("event_id", ""),
                "event_type": r.get("event_type", ""), "gene_disrupting": r.get("gene_disrupting", ""),
                "primary_positive_species": r.get("primary_positive_species", ""),
                "validation_positive_species": r.get("validation_positive_species", ""),
                "primary_inferred_origins": r.get("primary_inferred_origins", ""),
                "positive_species": r.get("positive_species", ""),
            })
    edf = pd.DataFrame(event_rows)

    mdf.to_csv(conv / "iteration_convergence.tsv", sep="\t", index=False)
    tdf.to_csv(conv / "loss_origin_convergence.tsv", sep="\t", index=False)
    edf.to_csv(conv / "event_convergence.tsv", sep="\t", index=False)
    report = write_convergence_html(gene, mdf, tdf, edf, conv)
    return mdf, tdf, edf, report


def svg_line(values: List[Tuple[int, float]], title: str, y_label: str, width: int = 760, height: int = 220) -> str:
    vals = [(int(x), float(y)) for x, y in values if y is not None and math.isfinite(float(y))]
    if len(vals) < 1:
        return f"<p class='muted'>No numeric values available for {html.escape(title)}.</p>"
    xs = [x for x, _ in vals]; ys = [y for _, y in vals]
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)
    if ymin == ymax:
        ymin -= 0.5; ymax += 0.5
    pad = 42
    def X(x): return pad + (x - xmin) / max(1, xmax - xmin) * (width - 2 * pad)
    def Y(y): return height - pad - (y - ymin) / (ymax - ymin) * (height - 2 * pad)
    pts = " ".join(f"{X(x):.1f},{Y(y):.1f}" for x, y in vals)
    circles = "".join(f"<circle cx='{X(x):.1f}' cy='{Y(y):.1f}' r='4'><title>iteration {x}: {y:.3f}</title></circle>" for x, y in vals)
    labels = "".join(f"<text x='{X(x):.1f}' y='{height-12}' text-anchor='middle'>{x}</text>" for x in sorted(set(xs)))
    return f"""<svg viewBox='0 0 {width} {height}' width='100%' role='img' aria-label='{html.escape(title)}'>
    <rect x='0' y='0' width='{width}' height='{height}' fill='white'/>
    <line x1='{pad}' y1='{height-pad}' x2='{width-pad}' y2='{height-pad}' stroke='#98a2b3'/>
    <line x1='{pad}' y1='{pad}' x2='{pad}' y2='{height-pad}' stroke='#98a2b3'/>
    <polyline points='{pts}' fill='none' stroke='#175cd3' stroke-width='2.5'/>{circles}{labels}
    <text x='{width/2}' y='18' text-anchor='middle' font-weight='700'>{html.escape(title)}</text>
    <text x='12' y='{height/2}' transform='rotate(-90 12,{height/2})' text-anchor='middle'>{html.escape(y_label)}</text>
    </svg>"""


def df_html(df: pd.DataFrame, cols: Optional[List[str]] = None, max_rows: int = 200) -> str:
    if df is None or df.empty:
        return "<p class='muted'>No rows.</p>"
    d = df.copy()
    if cols:
        d = d[[c for c in cols if c in d.columns]]
    if len(d) > max_rows:
        d = d.head(max_rows)
    return d.to_html(index=False, escape=True, border=0, classes="tbl")


def write_convergence_html(gene: str, mdf: pd.DataFrame, tdf: pd.DataFrame, edf: pd.DataFrame, conv: Path) -> Path:
    p = conv / "convergence_report.html"
    css = """
    body{font-family:system-ui,Arial;max-width:1500px;margin:20px auto;padding:0 18px;color:#101828;background:#f7f8fa}
    h1,h2{color:#0b2239}.card{background:white;border:1px solid #d0d5dd;border-radius:10px;padding:16px;margin:14px 0}
    .grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:10px}.metric{border:1px solid #eaecf0;border-radius:8px;padding:12px}.metric b{font-size:22px;display:block}
    .muted{color:#667085}.warn{border-left:5px solid #f79009;background:#fffaeb;padding:10px 14px}.tbl{border-collapse:collapse;width:100%;font-size:12px}.tbl th,.tbl td{border:1px solid #eaecf0;padding:5px;vertical-align:top}.tbl th{background:#f2f4f7}.scroll{overflow:auto;max-height:700px}
    a{color:#175cd3}.note{font-size:12px;color:#667085}
    """
    latest = mdf.iloc[-1] if mdf is not None and not mdf.empty else None
    b = [f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(gene)} iterative convergence</title><style>{css}</style></head><body>"]
    b.append(f"<h1>{html.escape(gene)}: iterative sampling convergence</h1>")
    b.append("<div class='warn'><b>Reliability index:</b> a heuristic convergence diagnostic combining callability, phylogenetic breadth, assembly quality, event corroboration, within-species replication, loss-origin stability, and Meredith-model validity. It is not a probability or formal statistical confidence measure.</div>")
    if latest is not None:
        b.append("<section class='card'><h2>Latest iteration</h2><div class='grid'>")
        for label, col, fmt in [
            ("Iteration", "iteration", "{}"), ("PRIMARY species", "primary_species", "{}"),
            ("VALIDATION species", "validation_species", "{}"), ("Callable PRIMARY", "primary_callable_fraction", "{:.1%}"),
            ("Cetacean loss origins", "cetacean_loss_origin_count", "{}"), ("Reliability index", "reliability_index_0_100", "{:.1f}/100"),
        ]:
            val = latest.get(col, "")
            try: text = fmt.format(val)
            except Exception: text = str(val)
            b.append(f"<div class='metric'><b>{html.escape(text)}</b>{html.escape(label)}</div>")
        b.append("</div></section>")

    if mdf is not None and not mdf.empty:
        b.append("<section class='card'><h2>Convergence trajectories</h2>")
        b.append(svg_line([(int(r.iteration), float(r.reliability_index_0_100)) for _, r in mdf.iterrows()], "Heuristic reliability across iterations", "score / 100"))
        b.append(svg_line([(int(r.iteration), float(r.primary_callable_fraction)) for _, r in mdf.iterrows()], "PRIMARY callability across iterations", "fraction"))
        b.append(svg_line([(int(r.iteration), float(r.primary_species)) for _, r in mdf.iterrows()], "Formal PRIMARY sampling depth", "species"))
        b.append("</section>")
        b.append("<section class='card'><h2>Iteration summary</h2><div class='scroll'>" + df_html(mdf) + "</div><p><a href='iteration_convergence.tsv'>Download TSV</a></p></section>")

    b.append("<section class='card'><h2>Loss timing across iterations</h2>")
    if tdf is None or tdf.empty:
        b.append("<p class='muted'>No reconstructed/timed loss origins yet.</p>")
    else:
        # One mini trajectory per recurring loss origin with numeric canonical median ages.
        for origin, g in tdf.groupby("loss_origin"):
            vals = []
            if "canonical_meredith_median_age_ma" in g.columns:
                for _, r in g.iterrows():
                    try:
                        age = float(r.get("canonical_meredith_median_age_ma"))
                    except Exception:
                        continue
                    if math.isfinite(age):
                        vals.append((int(r.iteration), age))
            if vals:
                b.append(svg_line(vals, f"{origin}: canonical Meredith median", "Ma"))
        b.append("<div class='scroll'>" + df_html(tdf) + "</div><p><a href='loss_origin_convergence.tsv'>Download TSV</a></p>")
    b.append("</section>")

    b.append("<section class='card'><h2>Event stability across iterations</h2>")
    if edf is None or edf.empty:
        b.append("<p class='muted'>No event catalog rows yet.</p>")
    else:
        b.append("<p class='note'>Rows are keyed by the stable event_key, not the iteration-local EVT### label. This lets you see whether a lesion gains or loses species support as the phylogeny expands.</p>")
        b.append("<div class='scroll'>" + df_html(edf, max_rows=500) + "</div><p><a href='event_convergence.tsv'>Download TSV</a></p>")
    b.append("</section>")
    b.append("</body></html>")
    p.write_text("".join(b), encoding="utf-8")
    return p


def write_iteration_report(base, args: argparse.Namespace, config: Dict[str, Any], iter_out: Path,
                           panel: pd.DataFrame, replicates: pd.DataFrame,
                           skipped: pd.DataFrame, convergence_report: Path) -> Path:
    report = iter_out / "iteration_sampling_report.html"
    cache_inv = annotate_cache_status(base, pd.concat([panel, replicates], ignore_index=True) if not replicates.empty else panel, args.cache_root)
    new = cache_inv[~cache_inv["Genome Already Cached"]] if not cache_inv.empty else pd.DataFrame()
    states = base._safe_read_tsv(iter_out / "tables" / "primary_species_gene_state.tsv")
    origins = base._safe_read_tsv(iter_out / "tables" / "gene_loss_origin_branches.tsv")
    timing = base._safe_read_tsv(iter_out / "selection_and_timing" / "meredith_loss_timing_summary_by_origin.tsv")
    repl = base._safe_read_tsv(iter_out / "tables" / "within_species_replication.tsv")
    css = """
    body{font-family:system-ui,Arial;max-width:1450px;margin:20px auto;padding:0 18px;color:#101828;background:#f7f8fa}.card{background:#fff;border:1px solid #d0d5dd;border-radius:9px;padding:16px;margin:14px 0}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:10px}.m{padding:12px;border:1px solid #eaecf0;border-radius:8px}.m b{display:block;font-size:22px}.tbl{border-collapse:collapse;width:100%;font-size:12px}.tbl th,.tbl td{border:1px solid #eaecf0;padding:5px}.tbl th{background:#f2f4f7}.scroll{overflow:auto;max-height:700px}.muted{color:#667085}.warn{background:#fffaeb;border-left:5px solid #f79009;padding:10px 14px}a{color:#175cd3}
    """
    prim = int((panel["Panel Analysis Tier"] == "PRIMARY").sum())
    val = int((panel["Panel Analysis Tier"] == "VALIDATION").sum())
    callable_fraction = float(states.gene_state.isin(["LOST", "INTACT"]).mean()) if not states.empty else float("nan")
    b = [f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(args.gene)} iteration {args.iteration}</title><style>{css}</style></head><body>"]
    b.append(f"<h1>{html.escape(args.gene)}: iterative sampling, iteration {args.iteration}</h1>")
    b.append(f"<section class='card'><h2>Sampling design</h2><p><b>{html.escape(config['label'])}</b>: {html.escape(config['selection_mode'])}</p><div class='grid'>")
    for label, valx in [("Representative species", len(panel)), ("PRIMARY A/B", prim), ("VALIDATION", val), ("Alternate assemblies", len(replicates)), ("New genomes not yet cached", len(new)), ("PRIMARY callable fraction", f"{callable_fraction:.1%}" if math.isfinite(callable_fraction) else "NA")]:
        b.append(f"<div class='m'><b>{html.escape(str(valx))}</b>{html.escape(label)}</div>")
    b.append("</div><div class='warn'><b>Guardrail:</b> C/D/E genomes increase phylogenetic and lesion-validation breadth but remain outside the formal PAML panel. Alternate assemblies test assembly reproducibility and are not extra phylogenetic tips.</div></section>")
    b.append("<section class='card'><h2>Reports</h2><ul><li><a href='gene_loss_timing_report.html'>Detailed v3.2 phylogenetic/timing report</a></li><li><a href='report.html'>Original comparative evidence report</a> (name may vary if the base report uses a different filename)</li><li><a href='../../convergence/" + html.escape(safe_gene(base,args.gene)) + "/convergence_report.html'>Cross-iteration convergence report</a></li></ul></section>")
    b.append("<section class='card'><h2>Representative panel</h2><div class='scroll'>" + df_html(panel, ["Species Key","Assembly Accession","Panel Role","Panel Suborder","Panel Clade","Panel Analysis Tier","Panel QC Tier","Contig N50","Scaffold N50","Iteration Added","Iteration Sampling Reason"]) + "</div></section>")
    if not replicates.empty:
        b.append("<section class='card'><h2>Alternate assembly validation</h2><div class='scroll'>" + df_html(repl if not repl.empty else replicates) + "</div></section>")
    if not skipped.empty:
        b.append("<section class='card'><h2>Sampling candidates skipped by download cap</h2><div class='scroll'>" + df_html(skipped) + "</div></section>")
    b.append("<section class='card'><h2>Loss origins in this iteration</h2><div class='scroll'>" + df_html(origins) + "</div></section>")
    b.append("<section class='card'><h2>Meredith timing summary in this iteration</h2><div class='scroll'>" + df_html(timing) + "</div></section>")
    b.append("</body></html>")
    report.write_text("".join(b), encoding="utf-8")
    return report


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    base = load_base(args.pipeline)
    gene = safe_gene(base, args.gene)
    args.gene = gene
    args.out_root = args.out_root.expanduser().resolve()
    args.cache_root = args.cache_root.expanduser().resolve()
    args.out_root.mkdir(parents=True, exist_ok=True)
    args.cache_root.mkdir(parents=True, exist_ok=True)
    iter_root = args.out_root / f"iteration_{args.iteration:02d}"
    iter_out = iter_root / gene
    conv_dir = args.out_root / "convergence" / gene
    conv_dir.mkdir(parents=True, exist_ok=True)
    log = conv_dir / f"iteration_{args.iteration:02d}_wrapper.log"
    logging.basicConfig(
        level=getattr(logging, args.log_level), format="%(asctime)s %(levelname)s %(message)s",
        handlers=[logging.StreamHandler(sys.stderr), logging.FileHandler(log)], force=True,
    )
    logging.info("Iterative cetacean sampler v%s | base=%s | gene=%s | iteration=%d", WRAPPER_VERSION, getattr(base, "VERSION", "?"), gene, args.iteration)
    config = iteration_config(args.iteration)
    logging.info("Iteration design: %s", config)

    if iter_out.exists() and (iter_out / "ITERATION_COMPLETE.json").exists() and not args.force:
        logging.info("Iteration already completed; refreshing cumulative convergence report only: %s", iter_out)
        _, _, _, crep = update_convergence(base, args.out_root, gene, args.iteration)
        print(crep)
        return 0

    # Sequential execution is intentional. It guarantees a frozen reference and makes reuse
    # of completed analyses deterministic.
    previous = load_previous_panel(args.out_root, gene, args.iteration)
    previous_out = args.out_root / f"iteration_{args.iteration-1:02d}" / gene if args.iteration > 1 else None

    datasets_exe = base.require_exe("datasets", required=True)
    base.require_exe("blastn", required=True)
    # codeml remains optional in v3.2; the report will say why molecular timing is unavailable.

    catalog_dir = args.cache_root / "panel" / CATALOG_VERSION
    catalog = discover_catalog(base, datasets_exe, catalog_dir, refresh=args.refresh_catalog)

    # Freeze an iteration-specific panel. Re-running the same iteration uses exactly the same
    # species/accessions unless --refresh-panel is explicitly requested.
    frozen_panel_path = conv_dir / "panels" / f"iteration_{args.iteration:02d}.tsv"
    frozen_repl_path = conv_dir / "panels" / f"iteration_{args.iteration:02d}_replicates.tsv"
    frozen_panel_path.parent.mkdir(parents=True, exist_ok=True)
    if frozen_panel_path.exists() and not args.refresh_panel:
        panel = pd.read_csv(frozen_panel_path, sep="\t", dtype=str).fillna("")
        replicates = pd.read_csv(frozen_repl_path, sep="\t", dtype=str).fillna("") if frozen_repl_path.exists() else pd.DataFrame()
        skipped = pd.DataFrame()
        logging.info("Using frozen iteration panel: %s", frozen_panel_path)
    else:
        if args.iteration == 1:
            # Use the exact v3.2 core selector as the baseline.
            core = base.select_or_load_cetacean_panel(args.cache_root, datasets_exe, refresh=False)
            panel = select_iteration_panel(base, catalog, previous, config, args.iteration, core_panel=core)
        else:
            panel = select_iteration_panel(base, catalog, previous, config, args.iteration)
        replicates = select_replicate_assemblies(base, catalog, panel, config, args.iteration)
        panel, replicates, skipped = apply_validation_download_cap(base, panel, replicates, args.cache_root, args.max_new_download_gb)
        panel.to_csv(frozen_panel_path, sep="\t", index=False)
        replicates.to_csv(frozen_repl_path, sep="\t", index=False)
        if not skipped.empty:
            skipped.to_csv(conv_dir / "panels" / f"iteration_{args.iteration:02d}_skipped_by_download_cap.tsv", sep="\t", index=False)

    # Show projected incremental disk use before the biological run.
    all_to_use = pd.concat([panel, replicates], ignore_index=True) if not replicates.empty else panel.copy()
    cstat = annotate_cache_status(base, all_to_use, args.cache_root)
    new_est = float(cstat.loc[~cstat["Genome Already Cached"], "Estimated Compressed GiB If New"].sum()) if not cstat.empty else 0.0
    cached_n = int(cstat["Genome Already Cached"].sum()) if not cstat.empty else 0
    logging.info("Iteration sampling: representatives=%d (PRIMARY=%d VALIDATION=%d), replicates=%d, already cached=%d, estimated new compressed data=%.2f GiB",
                 len(panel), int((panel["Panel Analysis Tier"] == "PRIMARY").sum()), int((panel["Panel Analysis Tier"] == "VALIDATION").sum()),
                 len(replicates), cached_n, new_est)

    iter_out.mkdir(parents=True, exist_ok=True)
    if previous_out:
        seed_previous_analyses(base, previous_out, iter_out, panel)

    shared_ref = conv_dir / "shared_reference"
    # Optional node-age overrides are kept once at convergence level and copied into each
    # iteration, which lets users date additional internal nodes without editing the wrapper.
    age_override = conv_dir / "node_ages.tsv"
    if age_override.exists():
        (iter_out / "inputs").mkdir(parents=True, exist_ok=True)
        shutil.copy2(age_override, iter_out / "inputs" / "node_ages.tsv")

    # Monkey-patch only the panel/tree/reference-selection seams. The mature v3.2 evidence,
    # event, PAML, Meredith, and detailed-report engines remain untouched.
    original_selector = base.select_or_load_cetacean_panel
    original_tree = base.build_cetacean_analysis_tree
    original_reference = base.select_reference_panel
    original_panel_version = base.CETACEAN_PANEL_VERSION
    base.CETACEAN_PANEL_VERSION = f"iterative-v1-{args.iteration:02d}"
    base.select_or_load_cetacean_panel = lambda cache_root, datasets_exe, refresh=False: panel.copy()
    base.build_cetacean_analysis_tree = lambda selected_panel, outpath: build_dynamic_taxonomy_tree(base, selected_panel, datasets_exe, Path(outpath))
    if args.iteration > 1:
        if not (shared_ref / "reference_exons.fa").exists():
            raise RuntimeError("Iteration 1 reference snapshot is missing. Run iteration 1 before later iterations.")
        base.select_reference_panel = reusable_reference_selector(base, shared_ref)

    base_args = [
        gene,
        "--out-root", str(iter_root),
        "--cache-root", str(args.cache_root),
        "--blast-threads", str(args.blast_threads),
        "--repeat-threads", str(args.repeat_threads),
        "--min-free-space-gb", str(args.min_free_space_gb),
        "--log-level", args.log_level,
    ]
    if not args.with_sra_discovery:
        base_args.append("--skip-sra-discovery")
    if not args.with_repeatmasker:
        base_args.append("--no-repeatmasker")

    try:
        base.cetacean_main(base_args)
    finally:
        base.select_or_load_cetacean_panel = original_selector
        base.build_cetacean_analysis_tree = original_tree
        base.select_reference_panel = original_reference
        base.CETACEAN_PANEL_VERSION = original_panel_version

    if args.iteration == 1:
        snapshot_shared_reference(iter_out, shared_ref)

    # Run independent alternate assemblies after the formal v3.2 report, using the same
    # frozen gene reference and the same shared compressed-genome cache.
    repl_df = run_replicate_validation(base, args, iter_out, replicates, args.cache_root, previous_out)

    # Store wrapper-specific manifests next to the base inputs.
    (iter_out / "inputs").mkdir(parents=True, exist_ok=True)
    panel.to_csv(iter_out / "inputs" / "iteration_sampling_panel.tsv", sep="\t", index=False)
    replicates.to_csv(iter_out / "inputs" / "iteration_replicate_assemblies.tsv", sep="\t", index=False)
    cstat.to_csv(iter_out / "inputs" / "iteration_cache_status_before_run.tsv", sep="\t", index=False)
    (iter_out / "inputs" / "iteration_design.json").write_text(json.dumps({
        "wrapper_version": WRAPPER_VERSION,
        "iteration": args.iteration,
        "configuration": config,
        "estimated_new_compressed_gib_before_run": new_est,
        "policy": {
            "PRIMARY": "A/B assemblies; formal v3.2 ancestral-state/PAML/Meredith set",
            "VALIDATION": "C/D/E assemblies; phylogenetic/event corroboration, excluded from formal PAML",
            "REPLICATE": "independent alternate assembly for same species; assembly-artifact validation only",
            "reference": "frozen from iteration 1 for event-coordinate comparability",
            "genome_cache": "one gzip FASTA per accession shared across all iterations and genes",
        },
    }, indent=2))

    mdf, tdf, edf, convergence_report = update_convergence(base, args.out_root, gene, args.iteration)
    iteration_report = write_iteration_report(base, args, config, iter_out, panel, replicates, skipped, convergence_report)
    complete = {
        "gene": gene, "iteration": args.iteration, "wrapper_version": WRAPPER_VERSION,
        "base_pipeline_version": getattr(base, "VERSION", ""),
        "completed": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "representative_species": len(panel), "replicate_genomes": len(replicates),
        "iteration_report": str(iteration_report), "convergence_report": str(convergence_report),
    }
    (iter_out / "ITERATION_COMPLETE.json").write_text(json.dumps(complete, indent=2))
    logging.info("Iteration report: %s", iteration_report)
    logging.info("Convergence report: %s", convergence_report)
    print(iteration_report)
    print(convergence_report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
