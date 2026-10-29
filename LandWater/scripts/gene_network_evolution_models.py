#!/usr/bin/env python3
"""
Gene-network evolution analysis downstream of cetacean gene-loss pipelines.

Consumes folders produced by cetacean_gene_loss_pipeline_v3.2.0.py and/or
cetacean_gene_loss_iterative_sampler.py, combines loss timing/reliability with
human STRING v12.0 network position, tests explicit biological hypotheses, fits
predictive models, discovers empirical evolutionary regimes, and writes clean
TSV outputs plus a self-contained HTML report.

Typical use
-----------
python gene_network_evolution_models.py /path/to/cetacean_gene_loss_results

For iterative results:
python gene_network_evolution_models.py /path/to/cetacean_gene_loss_iterative_results

Custom network edge list (source, target, optional score 0-1 or 0-1000):
python gene_network_evolution_models.py RESULTS --network-tsv my_network.tsv

The script never modifies upstream gene-loss results.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import html
import io
import json
import logging
import math
import os
import re
import shutil
import statistics
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

try:
    import networkx as nx
except ImportError as e:
    raise SystemExit("networkx is required: pip install networkx") from e
try:
    from scipy import stats
except ImportError as e:
    raise SystemExit("scipy is required: pip install scipy") from e
try:
    import statsmodels.api as sm
except ImportError as e:
    raise SystemExit("statsmodels is required: pip install statsmodels") from e
try:
    from sklearn.base import clone
    from sklearn.cluster import KMeans
    from sklearn.compose import ColumnTransformer
    from sklearn.dummy import DummyClassifier, DummyRegressor
    from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor, HistGradientBoostingClassifier, HistGradientBoostingRegressor
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import ElasticNet, LogisticRegression, Ridge
    from sklearn.metrics import (average_precision_score, balanced_accuracy_score,
                                 mean_absolute_error, r2_score, roc_auc_score)
    from sklearn.mixture import GaussianMixture
    from sklearn.model_selection import KFold, StratifiedKFold
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler
except ImportError as e:
    raise SystemExit("scikit-learn is required: pip install scikit-learn") from e

VERSION = "1.0.0"
STRING_VERSION = "12.0"
STRING_SPECIES = 9606
STRING_BASE = f"https://version-{STRING_VERSION.replace('.', '-')}.string-db.org/api"
STRING_DOWNLOAD_BASE = "https://stringdb-downloads.org/download"

# The high-confidence functional network is the default. STRING scores are 0..1000.
DEFAULT_STRING_SCORE = 700

# Network features used by the statistical / predictive layer when available.
NETWORK_FEATURES = [
    "log1p_degree_full",
    "degree_percentile_full",
    "log1p_weighted_degree_full",
    "context_betweenness",
    "context_pagerank",
    "context_eigenvector",
    "context_clustering",
    "context_kcore",
    "within_module_degree_z",
    "participation_coefficient",
    "topological_redundancy",
    "context_harmonic_centrality",
]


def safe_name(s: Any) -> str:
    x = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(s)).strip("_")
    return x or "unnamed"


def ensure_dir(p: Path) -> Path:
    p.mkdir(parents=True, exist_ok=True)
    return p


def read_tsv(path: Path) -> pd.DataFrame:
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except Exception:
        try:
            return pd.read_csv(path, sep="\t")
        except Exception as e:
            logging.warning("Cannot read TSV %s: %s", path, e)
            return pd.DataFrame()


def num(v: Any, default: float = float("nan")) -> float:
    try:
        if v is None or str(v).strip() == "":
            return default
        return float(v)
    except (TypeError, ValueError):
        return default


def integer(v: Any, default: int = 0) -> int:
    x = num(v, float("nan"))
    return int(x) if np.isfinite(x) else default


def truthy(v: Any) -> bool:
    return str(v).strip().lower() in {"1", "true", "yes", "y", "t"}


def finite(v: Any) -> bool:
    try:
        return np.isfinite(float(v))
    except Exception:
        return False


def bh_fdr(pvals: Sequence[float]) -> List[float]:
    arr = np.asarray([float(x) if finite(x) else np.nan for x in pvals], dtype=float)
    out = np.full(len(arr), np.nan)
    idx = np.where(np.isfinite(arr))[0]
    if len(idx) == 0:
        return out.tolist()
    order = idx[np.argsort(arr[idx])]
    m = len(order)
    q = np.empty(m, dtype=float)
    prev = 1.0
    for rev_i in range(m - 1, -1, -1):
        rank = rev_i + 1
        val = arr[order[rev_i]] * m / rank
        prev = min(prev, val)
        q[rev_i] = min(1.0, prev)
    for i, oi in enumerate(order):
        out[oi] = q[i]
    return out.tolist()


def robust_z(s: pd.Series) -> pd.Series:
    x = pd.to_numeric(s, errors="coerce")
    med = x.median()
    mad = (x - med).abs().median()
    if finite(mad) and mad > 0:
        return 0.67448975 * (x - med) / mad
    sd = x.std(ddof=0)
    return (x - x.mean()) / sd if finite(sd) and sd > 0 else pd.Series(0.0, index=s.index)


def percentile_rank(value: float, values: np.ndarray) -> float:
    vals = values[np.isfinite(values)]
    if not finite(value) or len(vals) == 0:
        return float("nan")
    return float(np.mean(vals <= float(value)))


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    ensure_dir(path.parent)
    if df is None:
        df = pd.DataFrame()
    df.to_csv(path, sep="\t", index=False)


def json_dump(obj: Any, path: Path) -> None:
    ensure_dir(path.parent)
    path.write_text(json.dumps(obj, indent=2, default=str))


def relpath(path: Path, base: Path) -> str:
    try:
        return os.path.relpath(path, base)
    except Exception:
        return str(path)


@dataclass
class ResultLocation:
    gene: str
    path: Path
    iteration: Optional[int]
    source_kind: str


def infer_iteration_from_path(path: Path) -> Optional[int]:
    for p in [path, *path.parents]:
        m = re.fullmatch(r"iteration_(\d+)", p.name)
        if m:
            return int(m.group(1))
    return None


def discover_gene_result_dirs(root: Path) -> List[ResultLocation]:
    """Discover v3.2 result directories without assuming one exact folder layout."""
    candidates: Dict[Tuple[str, Optional[int], str], ResultLocation] = {}
    marker_names = [
        "gene_loss_origin_branches.tsv",
        "primary_species_gene_state.tsv",
        "species_gene_state.tsv",
        "meredith_gene_loss_timing.tsv",
    ]
    seen_dirs: set[Path] = set()
    for marker in marker_names:
        for p in root.rglob(marker):
            if p.parent.name != "tables":
                continue
            gd = p.parent.parent.resolve()
            if gd in seen_dirs:
                continue
            seen_dirs.add(gd)
            gene = gd.name
            if gene.startswith("_") or gene in {"convergence", "panel", "shared_reference"}:
                continue
            it = infer_iteration_from_path(gd)
            kind = "iterative" if it is not None else "direct"
            key = (gene.upper(), it, kind)
            candidates[key] = ResultLocation(gene=gene, path=gd, iteration=it, source_kind=kind)
    return sorted(candidates.values(), key=lambda x: (x.gene.upper(), x.iteration or 0, str(x.path)))


def choose_final_results(locations: List[ResultLocation]) -> Tuple[List[ResultLocation], pd.DataFrame]:
    """Use latest iteration per gene when iterative results are present, else direct result."""
    by_gene: Dict[str, List[ResultLocation]] = defaultdict(list)
    for x in locations:
        by_gene[x.gene.upper()].append(x)
    selected: List[ResultLocation] = []
    audit = []
    for gene, xs in sorted(by_gene.items()):
        iterative = [x for x in xs if x.iteration is not None]
        if iterative:
            chosen = max(iterative, key=lambda x: (x.iteration or -1, x.path.stat().st_mtime if x.path.exists() else 0))
        else:
            chosen = max(xs, key=lambda x: x.path.stat().st_mtime if x.path.exists() else 0)
        selected.append(chosen)
        for x in xs:
            audit.append({
                "gene": gene,
                "candidate_path": str(x.path),
                "iteration": x.iteration,
                "source_kind": x.source_kind,
                "selected_for_primary_analysis": x.path == chosen.path,
            })
    return selected, pd.DataFrame(audit)


def find_convergence_table(root: Path, gene: str, name: str) -> Optional[Path]:
    direct = root / "convergence" / gene / name
    if direct.exists():
        return direct
    hits = list(root.rglob(f"convergence/{gene}/{name}"))
    return hits[0] if hits else None


def derive_reliability(gene_dir: Path, states: pd.DataFrame, origins: pd.DataFrame,
                       timing_summary: pd.DataFrame, events: pd.DataFrame,
                       convergence_row: Optional[pd.Series]) -> Dict[str, float]:
    """Use iterative reliability when available; otherwise compute a transparent heuristic."""
    if convergence_row is not None and finite(convergence_row.get("reliability_index_0_100", np.nan)):
        return {
            "reliability_index_0_100": num(convergence_row.get("reliability_index_0_100")),
            "primary_callable_fraction": num(convergence_row.get("primary_callable_fraction")),
            "timing_validity_fraction": num(convergence_row.get("meredith_validity_score")),
            "event_corroboration_score": num(convergence_row.get("event_corroboration_score")),
            "assembly_replication_agreement": num(convergence_row.get("replicate_agreement_score")),
            "reliability_source": "iterative_convergence",
        }

    if states.empty:
        callability = float("nan")
    else:
        col = states.get("gene_state", pd.Series(dtype=str)).astype(str)
        callability = float(col.isin(["LOST", "INTACT"]).mean()) if len(col) else float("nan")
    cet_losses = origins[(origins.get("transition_type", pd.Series(index=origins.index, dtype=str)).astype(str) == "LOSS") &
                         (origins.get("scope", pd.Series(index=origins.index, dtype=str)).astype(str) == "CETACEAN")] if not origins.empty else pd.DataFrame()
    valid = 0
    if len(cet_losses) and not timing_summary.empty:
        valid_origins = set()
        for _, r in timing_summary.iterrows():
            if integer(r.get("canonical_valid_estimates", 0)) > 0:
                valid_origins.add(str(r.get("loss_origin", "")))
        target_origins = set(cet_losses.get("child_node", pd.Series(dtype=str)).astype(str))
        valid = len(valid_origins & target_origins) / max(1, len(target_origins))
    elif len(cet_losses) == 0:
        valid = 1.0
    event_score = float("nan")
    if not events.empty:
        gd = events[events.get("gene_disrupting", pd.Series(index=events.index, dtype=str)).astype(str).str.lower().isin(["true", "1"])]
        vals = []
        for _, r in gd.iterrows():
            pp = num(r.get("primary_positive_species", np.nan))
            vp = num(r.get("validation_positive_species", np.nan))
            if finite(pp):
                vals.append(min(1.0, (pp + (0.5 * vp if finite(vp) else 0.0)) / 2.0))
        if vals:
            event_score = float(np.mean(vals))
    components = []
    for val, weight in [(callability, 0.50), (valid, 0.30), (event_score, 0.20)]:
        if finite(val):
            components.append((float(val), weight))
    reliability = 100.0 * sum(v * w for v, w in components) / sum(w for _, w in components) if components else float("nan")
    return {
        "reliability_index_0_100": reliability,
        "primary_callable_fraction": callability,
        "timing_validity_fraction": valid,
        "event_corroboration_score": event_score,
        "assembly_replication_agreement": float("nan"),
        "reliability_source": "derived_from_final_result",
    }

def load_timing_summary(gene_dir: Path) -> pd.DataFrame:
    paths = [
        gene_dir / "selection_and_timing" / "meredith_loss_timing_summary_by_origin.tsv",
        gene_dir / "tables" / "meredith_gene_loss_timing.tsv",
    ]
    for p in paths:
        d = read_tsv(p)
        if not d.empty:
            return d
    return pd.DataFrame()


def load_timing_full(gene_dir: Path) -> pd.DataFrame:
    paths = [
        gene_dir / "selection_and_timing" / "meredith_loss_timing_estimates.tsv",
        gene_dir / "tables" / "meredith_gene_loss_timing.tsv",
    ]
    for p in paths:
        d = read_tsv(p)
        if not d.empty:
            return d
    return pd.DataFrame()


def convergence_final_row(root: Path, gene: str) -> Optional[pd.Series]:
    p = find_convergence_table(root, gene, "iteration_convergence.tsv")
    if not p:
        return None
    d = read_tsv(p)
    if d.empty:
        return None
    if "iteration" in d.columns:
        ii = pd.to_numeric(d["iteration"], errors="coerce")
        return d.loc[ii.idxmax()] if ii.notna().any() else d.iloc[-1]
    return d.iloc[-1]


def match_timing_for_origin(summary: pd.DataFrame, full: pd.DataFrame,
                            loss_id: str, origin: str) -> Dict[str, Any]:
    rowset = pd.DataFrame()
    if not summary.empty:
        if "loss_id" in summary.columns:
            rowset = summary[summary["loss_id"].astype(str) == str(loss_id)]
        if rowset.empty and "loss_origin" in summary.columns:
            rowset = summary[summary["loss_origin"].astype(str) == str(origin)]
    if not rowset.empty:
        r = rowset.iloc[0]
        med = num(r.get("canonical_meredith_median_age_ma", np.nan))
        lo = num(r.get("canonical_meredith_min_age_ma", np.nan))
        hi = num(r.get("canonical_meredith_max_age_ma", np.nan))
        nvalid = integer(r.get("canonical_valid_estimates", 0))
        return {"meredith_age_ma": med, "meredith_min_age_ma": lo,
                "meredith_max_age_ma": hi, "canonical_valid_estimates": nvalid,
                "timing_summary_interpretation": str(r.get("interpretation", ""))}
    # fallback from full calculations
    if not full.empty:
        x = full.copy()
        if "loss_id" in x.columns:
            x = x[x["loss_id"].astype(str) == str(loss_id)]
        elif "loss_origin" in x.columns:
            x = x[x["loss_origin"].astype(str) == str(origin)]
        if "calculation_status" in x.columns:
            x = x[x["calculation_status"].astype(str) == "VALID"]
        if "canonical_meredith_model" in x.columns:
            x = x[x["canonical_meredith_model"].astype(str).str.lower().isin(["true", "1"])]
        vals = pd.to_numeric(x.get("estimated_loss_age_ma", pd.Series(dtype=float)), errors="coerce").dropna()
        if len(vals):
            return {"meredith_age_ma": float(vals.median()), "meredith_min_age_ma": float(vals.min()),
                    "meredith_max_age_ma": float(vals.max()), "canonical_valid_estimates": len(vals),
                    "timing_summary_interpretation": "derived from canonical full Meredith calculations"}
    return {"meredith_age_ma": float("nan"), "meredith_min_age_ma": float("nan"),
            "meredith_max_age_ma": float("nan"), "canonical_valid_estimates": 0,
            "timing_summary_interpretation": "no valid canonical Meredith estimate"}


def extract_gene_records(root: Path, loc: ResultLocation) -> Tuple[Dict[str, Any], List[Dict[str, Any]]]:
    gd = loc.path
    states = read_tsv(gd / "tables" / "primary_species_gene_state.tsv")
    if states.empty:
        states = read_tsv(gd / "tables" / "species_gene_state.tsv")
    origins = read_tsv(gd / "tables" / "gene_loss_origin_branches.tsv")
    events = read_tsv(gd / "tables" / "event_catalog.tsv")
    timing_summary = load_timing_summary(gd)
    timing_full = load_timing_full(gd)
    conv = convergence_final_row(root, loc.gene)
    rel = derive_reliability(gd, states, origins, timing_summary, events, conv)

    cet_loss = pd.DataFrame()
    if not origins.empty:
        cet_loss = origins[(origins.get("transition_type", pd.Series(index=origins.index, dtype=str)).astype(str) == "LOSS") &
                           (origins.get("scope", pd.Series(index=origins.index, dtype=str)).astype(str) == "CETACEAN")].copy()
    event_rows: List[Dict[str, Any]] = []
    for _, r in cet_loss.iterrows():
        lid = str(r.get("transition_id", r.get("loss_id", "")))
        origin = str(r.get("child_node", r.get("loss_origin", "")))
        t = match_timing_for_origin(timing_summary, timing_full, lid, origin)
        older = num(r.get("older_bound_ma", np.nan))
        younger = num(r.get("younger_bound_ma", np.nan))
        midpoint = (older + younger) / 2.0 if finite(older) and finite(younger) else float("nan")
        best_age = t["meredith_age_ma"] if finite(t["meredith_age_ma"]) else midpoint
        method = "Meredith_canonical" if finite(t["meredith_age_ma"]) else "phylogenetic_bracket_midpoint" if finite(midpoint) else "undated"
        uncertainty = (t["meredith_max_age_ma"] - t["meredith_min_age_ma"]) if finite(t["meredith_max_age_ma"]) and finite(t["meredith_min_age_ma"]) else (older - younger if finite(older) and finite(younger) else np.nan)
        base_rel = num(rel.get("reliability_index_0_100"))
        timing_bonus = 1.0 if method == "Meredith_canonical" else 0.75 if method == "phylogenetic_bracket_midpoint" else 0.4
        event_rel = base_rel * timing_bonus if finite(base_rel) else float("nan")
        event_rows.append({
            "gene": loc.gene.upper(), "gene_result_dir": str(gd), "iteration": loc.iteration,
            "loss_id": lid, "loss_origin": origin, "parent_node": str(r.get("parent_node", "")),
            "scope": str(r.get("scope", "")), "older_bound_ma": older, "younger_bound_ma": younger,
            "branch_duration_myr": num(r.get("branch_duration_myr", np.nan)),
            "lost_descendants": integer(r.get("lost_descendants", 0)),
            "callable_descendants": integer(r.get("callable_descendants", 0)),
            "lost_fraction_of_callable_descendants": num(r.get("lost_fraction_of_callable_descendants", np.nan)),
            **t,
            "best_loss_age_ma": best_age, "best_timing_method": method,
            "timing_uncertainty_width_ma": uncertainty,
            "event_reliability_0_100": event_rel,
        })

    state_counts = Counter(states.get("gene_state", pd.Series(dtype=str)).astype(str)) if not states.empty else Counter()
    cet_states = states[states.get("panel_role", pd.Series(index=states.index, dtype=str)).astype(str) == "cetacean"] if not states.empty and "panel_role" in states.columns else states
    cet_state_counts = Counter(cet_states.get("gene_state", pd.Series(dtype=str)).astype(str)) if not cet_states.empty else Counter()
    ages = [num(x["best_loss_age_ma"]) for x in event_rows if finite(x["best_loss_age_ma"])]
    meredith_ages = [num(x["meredith_age_ma"]) for x in event_rows if finite(x["meredith_age_ma"])]
    earliest = max(ages) if ages else float("nan")  # Ma before present: larger means earlier
    latest = min(ages) if ages else float("nan")
    nloss = len(event_rows)
    callability = num(rel.get("primary_callable_fraction"))
    if nloss > 0:
        status = "CONFIDENT_CETACEAN_LOSS" if num(rel.get("reliability_index_0_100"), 0) >= 50 else "LOW_RELIABILITY_CETACEAN_LOSS"
    elif finite(callability) and callability >= 0.75:
        status = "NO_INFERRED_CETACEAN_LOSS"
    else:
        status = "UNRESOLVED"
    gene_row = {
        "gene": loc.gene.upper(), "gene_result_dir": str(gd), "iteration": loc.iteration,
        "source_kind": loc.source_kind, "analysis_status": status,
        "cetacean_loss_present": int(nloss > 0), "cetacean_loss_origin_count": nloss,
        "cetacean_loss_origins": " | ".join(sorted({x["loss_origin"] for x in event_rows})),
        "earliest_cetacean_loss_age_ma": earliest, "latest_cetacean_loss_age_ma": latest,
        "median_cetacean_loss_age_ma": float(np.median(ages)) if ages else float("nan"),
        "median_meredith_age_ma": float(np.median(meredith_ages)) if meredith_ages else float("nan"),
        "valid_meredith_loss_origin_count": len(meredith_ages),
        "primary_lost_species": cet_state_counts.get("LOST", 0),
        "primary_intact_species": cet_state_counts.get("INTACT", 0),
        "primary_unknown_species": cet_state_counts.get("UNKNOWN", 0),
        "all_primary_lost_species": state_counts.get("LOST", 0),
        "all_primary_intact_species": state_counts.get("INTACT", 0),
        "all_primary_unknown_species": state_counts.get("UNKNOWN", 0),
        **rel,
    }
    return gene_row, event_rows


def build_gene_loss_dataset(root: Path, selected: List[ResultLocation]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    genes, events = [], []
    for i, loc in enumerate(selected, 1):
        try:
            g, ev = extract_gene_records(root, loc)
            genes.append(g); events.extend(ev)
        except Exception as e:
            logging.exception("Failed to extract %s: %s", loc.gene, e)
            genes.append({"gene": loc.gene.upper(), "gene_result_dir": str(loc.path),
                          "analysis_status": "EXTRACTION_FAILED", "extraction_error": str(e)})
    return pd.DataFrame(genes), pd.DataFrame(events)

# -----------------------------------------------------------------------------
# STRING / network construction
# -----------------------------------------------------------------------------

def download_file(url: str, path: Path, *, retries: int = 3) -> Path:
    if path.exists() and path.stat().st_size > 1024:
        return path
    ensure_dir(path.parent)
    tmp = path.with_suffix(path.suffix + ".part")
    last = None
    for attempt in range(1, retries + 1):
        try:
            logging.info("Downloading %s", url)
            req = urllib.request.Request(url, headers={"User-Agent": "cetacean-network-evolution/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r, open(tmp, "wb") as out:
                shutil.copyfileobj(r, out, length=1024 * 1024)
            tmp.replace(path)
            return path
        except Exception as e:
            last = e
            tmp.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to download {url}: {last}")


def ensure_string_files(cache: Path, species: int = STRING_SPECIES, version: str = STRING_VERSION) -> Tuple[Path, Path]:
    links = cache / f"{species}.protein.links.v{version}.txt.gz"
    info = cache / f"{species}.protein.info.v{version}.txt.gz"
    links_url = f"{STRING_DOWNLOAD_BASE}/protein.links.v{version}/{species}.protein.links.v{version}.txt.gz"
    info_url = f"{STRING_DOWNLOAD_BASE}/protein.info.v{version}/{species}.protein.info.v{version}.txt.gz"
    download_file(info_url, info)
    download_file(links_url, links)
    return links, info


def parse_string_info(info_gz: Path) -> Tuple[Dict[str, str], Dict[str, List[str]]]:
    id_to_name: Dict[str, str] = {}
    name_to_ids: Dict[str, List[str]] = defaultdict(list)
    with gzip.open(info_gz, "rt", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        # Usually: #string_protein_id, preferred_name, protein_size, annotation
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            sid, name = parts[0].strip(), parts[1].strip()
            id_to_name[sid] = name
            if name:
                name_to_ids[name.upper()].append(sid)
    return id_to_name, name_to_ids


def string_api_map_genes(genes: Sequence[str], species: int = STRING_SPECIES) -> Dict[str, List[str]]:
    """Map unresolved symbols through version-pinned STRING API. Failure is nonfatal."""
    try:
        import requests
    except Exception:
        return {}
    out: Dict[str, List[str]] = defaultdict(list)
    endpoint = f"{STRING_BASE}/tsv/get_string_ids"
    for i in range(0, len(genes), 100):
        chunk = list(genes[i:i + 100])
        try:
            r = requests.post(endpoint, data={
                "identifiers": "\r".join(chunk), "species": species,
                "limit": 5, "echo_query": 1,
                "caller_identity": "cetacean_gene_network_evolution",
            }, timeout=60)
            if r.status_code >= 400:
                logging.warning("STRING mapping API returned HTTP %s", r.status_code)
                continue
            d = pd.read_csv(io.StringIO(r.text), sep="\t") if r.text.strip() else pd.DataFrame()
            if d.empty:
                continue
            for _, row in d.iterrows():
                query = str(row.get("queryItem", row.get("queryIndex", ""))).strip()
                sid = str(row.get("stringId", "")).strip()
                preferred = str(row.get("preferredName", "")).strip()
                # echo_query returns queryItem on current STRING versions.
                if query and not query.isdigit() and sid:
                    out[query.upper()].append(sid)
                elif preferred and sid:
                    # Fall back to matching preferred name.
                    for g in chunk:
                        if preferred.upper() == g.upper():
                            out[g.upper()].append(sid)
        except Exception as e:
            logging.warning("STRING identifier mapping failed for one chunk: %s", e)
    return {k: list(dict.fromkeys(v)) for k, v in out.items()}


def iter_string_links(path: Path) -> Iterable[Tuple[str, str, int]]:
    with gzip.open(path, "rt", errors="replace") as f:
        header = f.readline()
        for line in f:
            p = line.strip().split()
            if len(p) < 3:
                continue
            try:
                yield p[0], p[1], int(float(p[2]))
            except ValueError:
                continue


def network_metrics_from_graph(G: nx.Graph, target_genes: Sequence[str],
                               *, seed: int = 1, betweenness_samples: int = 300) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Compute context/global metrics for a gene-name graph."""
    if G.number_of_nodes() == 0:
        return pd.DataFrame(), pd.DataFrame()
    # Normalize weights and distances.
    for u, v, d in G.edges(data=True):
        w = num(d.get("weight", d.get("score", 1.0)), 1.0)
        if w > 1.0:
            w = w / 1000.0
        w = max(1e-6, min(1.0, w))
        d["weight"] = w
        d["distance"] = 1.0 / w

    nodes = list(G.nodes())
    targets = [g.upper() for g in target_genes if g.upper() in G]
    degree = dict(G.degree())
    strength = dict(G.degree(weight="weight"))
    deg_values = np.asarray(list(degree.values()), dtype=float)
    str_values = np.asarray(list(strength.values()), dtype=float)
    try:
        pagerank = nx.pagerank(G, alpha=0.85, weight="weight", max_iter=300)
    except Exception:
        pagerank = {n: np.nan for n in nodes}
    try:
        eigen = nx.eigenvector_centrality(G, max_iter=1000, tol=1e-6, weight="weight")
    except Exception:
        eigen = {n: np.nan for n in nodes}
    try:
        core = nx.core_number(G)
    except Exception:
        core = {n: 0 for n in nodes}
    clustering = nx.clustering(G, nodes=targets, weight="weight") if targets else {}
    # Approximate betweenness on large graphs, exact on small ones.
    try:
        k = None if len(nodes) <= betweenness_samples else min(betweenness_samples, len(nodes))
        btw = nx.betweenness_centrality(G, k=k, normalized=True, weight="distance", seed=seed)
    except Exception:
        btw = {n: np.nan for n in nodes}
    try:
        harmonic = nx.harmonic_centrality(G, nbunch=targets, distance="distance") if targets else {}
    except Exception:
        harmonic = {n: np.nan for n in targets}
    try:
        eff = nx.effective_size(G, nodes=targets, weight="weight") if targets else {}
    except Exception:
        eff = {n: np.nan for n in targets}
    try:
        arts = set(nx.articulation_points(G))
    except Exception:
        arts = set()

    # Louvain is available in modern NetworkX. Fall back to greedy modularity.
    try:
        communities = nx.community.louvain_communities(G, weight="weight", seed=seed)
    except Exception:
        try:
            communities = list(nx.community.greedy_modularity_communities(G, weight="weight"))
        except Exception:
            communities = [set(nodes)]
    module_of: Dict[str, int] = {}
    for i, c in enumerate(communities):
        for n in c:
            module_of[n] = i
    module_degrees: Dict[int, List[float]] = defaultdict(list)
    within_k: Dict[str, float] = {}
    for n in nodes:
        mi = module_of.get(n, -1)
        k_in = sum(1 for nb in G.neighbors(n) if module_of.get(nb, -2) == mi)
        within_k[n] = float(k_in)
        module_degrees[mi].append(float(k_in))

    rows = []
    for g in target_genes:
        node = g.upper()
        if node not in G:
            rows.append({"gene": node, "network_mapped": False})
            continue
        k = float(degree.get(node, 0)); s = float(strength.get(node, 0.0))
        mi = module_of.get(node, -1)
        vals = np.asarray(module_degrees.get(mi, [within_k.get(node, 0.0)]), dtype=float)
        z = (within_k[node] - vals.mean()) / vals.std(ddof=0) if len(vals) > 1 and vals.std(ddof=0) > 0 else 0.0
        if k > 0:
            by_mod = Counter(module_of.get(nb, -1) for nb in G.neighbors(node))
            participation = 1.0 - sum((c / k) ** 2 for c in by_mod.values())
        else:
            participation = 0.0
        es = num(eff.get(node, np.nan))
        redundancy = 1.0 - es / k if k > 1 and finite(es) else 0.0 if k <= 1 else np.nan
        rows.append({
            "gene": node, "network_mapped": True,
            "context_degree": k, "context_weighted_degree": s,
            "context_degree_percentile": percentile_rank(k, deg_values),
            "context_strength_percentile": percentile_rank(s, str_values),
            "context_betweenness": num(btw.get(node, np.nan)),
            "context_pagerank": num(pagerank.get(node, np.nan)),
            "context_eigenvector": num(eigen.get(node, np.nan)),
            "context_clustering": num(clustering.get(node, np.nan)),
            "context_kcore": num(core.get(node, np.nan)),
            "context_harmonic_centrality": num(harmonic.get(node, np.nan)),
            "within_module_degree_z": z,
            "participation_coefficient": participation,
            "topological_redundancy": redundancy,
            "is_articulation_point_context": node in arts,
            "community_id": mi,
            "community_size": len(communities[mi]) if 0 <= mi < len(communities) else 0,
        })
    comm_rows = []
    for i, c in enumerate(communities):
        sg = G.subgraph(c)
        comm_rows.append({
            "community_id": i, "community_size": len(c), "edge_count": sg.number_of_edges(),
            "mean_degree": float(np.mean([degree[n] for n in c])) if c else np.nan,
            "target_genes": ";".join(sorted(set(targets) & set(c))),
            "target_gene_count": len(set(targets) & set(c)),
        })
    return pd.DataFrame(rows), pd.DataFrame(comm_rows)


def build_string_network_metrics(genes: Sequence[str], cache: Path, *, species: int,
                                 score_threshold: int, context_neighbors: int,
                                 seed: int, betweenness_samples: int) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    links, info = ensure_string_files(cache, species=species, version=STRING_VERSION)
    id_to_name, name_to_ids = parse_string_info(info)
    genes_u = [str(g).upper() for g in genes]
    ids_by_gene: Dict[str, List[str]] = {g: list(name_to_ids.get(g, [])) for g in genes_u}
    unmapped = [g for g, ids in ids_by_gene.items() if not ids]
    if unmapped:
        api = string_api_map_genes(unmapped, species=species)
        for g in unmapped:
            if api.get(g):
                ids_by_gene[g] = api[g]
    target_id_to_gene = {}
    for g, ids in ids_by_gene.items():
        for sid in ids:
            target_id_to_gene[sid] = g

    all_degree = Counter(); all_strength = defaultdict(float)
    neighbor_best: Dict[str, Dict[str, float]] = defaultdict(dict)
    n_edges_threshold = 0
    logging.info("Streaming STRING network pass 1 for exact degree and target neighborhoods")
    for p1, p2, score in iter_string_links(links):
        if score < score_threshold:
            continue
        n_edges_threshold += 1
        w = score / 1000.0
        all_degree[p1] += 1; all_degree[p2] += 1
        all_strength[p1] += w; all_strength[p2] += w
        if p1 in target_id_to_gene:
            g = target_id_to_gene[p1]
            if p2 not in set(ids_by_gene[g]):
                neighbor_best[g][p2] = max(neighbor_best[g].get(p2, 0.0), w)
        if p2 in target_id_to_gene:
            g = target_id_to_gene[p2]
            if p1 not in set(ids_by_gene[g]):
                neighbor_best[g][p1] = max(neighbor_best[g].get(p1, 0.0), w)

    # Build bounded context using the strongest neighbors of each study gene.
    context_ids = set(target_id_to_gene)
    for g, nb in neighbor_best.items():
        top = sorted(nb.items(), key=lambda x: (-x[1], x[0]))[:max(0, context_neighbors)]
        context_ids.update(x[0] for x in top)

    G = nx.Graph()
    for g in genes_u:
        G.add_node(g)
    logging.info("Streaming STRING network pass 2 to extract context graph (%d protein IDs)", len(context_ids))
    for p1, p2, score in iter_string_links(links):
        if score < score_threshold or p1 not in context_ids or p2 not in context_ids:
            continue
        n1 = target_id_to_gene.get(p1, id_to_name.get(p1, p1)).upper()
        n2 = target_id_to_gene.get(p2, id_to_name.get(p2, p2)).upper()
        if n1 == n2:
            continue
        w = score / 1000.0
        if G.has_edge(n1, n2):
            if w > G[n1][n2].get("weight", 0.0):
                G[n1][n2]["weight"] = w
        else:
            G.add_edge(n1, n2, weight=w)

    context_metrics, communities = network_metrics_from_graph(
        G, genes_u, seed=seed, betweenness_samples=betweenness_samples)
    deg_arr = np.asarray(list(all_degree.values()), dtype=float)
    str_arr = np.asarray(list(all_strength.values()), dtype=float)
    global_rows = []
    for g in genes_u:
        ids = ids_by_gene.get(g, [])
        exact_neighbors = neighbor_best.get(g, {})
        max_degree = max([all_degree.get(x, 0) for x in ids], default=0)
        max_strength = max([all_strength.get(x, 0.0) for x in ids], default=0.0)
        union_degree = len(exact_neighbors)
        union_strength = sum(exact_neighbors.values())
        global_rows.append({
            "gene": g, "string_ids": ";".join(ids), "string_mapped": bool(ids),
            "degree_full": union_degree,
            "weighted_degree_full": union_strength,
            "max_protein_degree_full": max_degree,
            "max_protein_weighted_degree_full": max_strength,
            "degree_percentile_full": percentile_rank(max_degree, deg_arr),
            "strength_percentile_full": percentile_rank(max_strength, str_arr),
            "log1p_degree_full": math.log1p(union_degree),
            "log1p_weighted_degree_full": math.log1p(union_strength),
        })
    global_df = pd.DataFrame(global_rows)
    metrics = global_df.merge(context_metrics, on="gene", how="left")
    edge_rows = [{"source": u, "target": v, "score": d.get("weight", np.nan)} for u, v, d in G.edges(data=True)]
    meta = {
        "network_source": "STRING", "string_version": STRING_VERSION, "species": species,
        "required_score": score_threshold, "context_neighbors_per_gene": context_neighbors,
        "full_network_threshold_edges": n_edges_threshold,
        "context_nodes": G.number_of_nodes(), "context_edges": G.number_of_edges(),
        "links_file": str(links), "info_file": str(info),
        "mapping_fraction": float(metrics["string_mapped"].fillna(False).mean()) if len(metrics) else 0.0,
    }
    return metrics, pd.DataFrame(edge_rows), communities, meta


def load_custom_network(path: Path, genes: Sequence[str], *, score_threshold: float,
                        seed: int, betweenness_samples: int) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    d = pd.read_csv(path, sep=None, engine="python")
    if d.shape[1] < 2:
        raise ValueError("Custom network requires at least two columns: source and target")
    lower = {c.lower(): c for c in d.columns}
    src = next((lower[x] for x in ["source", "protein1", "gene1", "node1", "a"] if x in lower), d.columns[0])
    dst = next((lower[x] for x in ["target", "protein2", "gene2", "node2", "b"] if x in lower), d.columns[1])
    score_col = next((lower[x] for x in ["score", "combined_score", "weight", "confidence"] if x in lower), None)
    G = nx.Graph()
    for _, r in d.iterrows():
        a, b = str(r[src]).upper().strip(), str(r[dst]).upper().strip()
        if not a or not b or a == b:
            continue
        w = num(r[score_col], 1.0) if score_col else 1.0
        if w > 1:
            w = w / 1000.0
        if w < score_threshold:
            continue
        if G.has_edge(a, b):
            G[a][b]["weight"] = max(G[a][b].get("weight", 0.0), w)
        else:
            G.add_edge(a, b, weight=w)
    metrics, comm = network_metrics_from_graph(G, [g.upper() for g in genes], seed=seed, betweenness_samples=betweenness_samples)
    # In a custom full network, context metrics are also global. Mirror the exact fields.
    if not metrics.empty:
        metrics["degree_full"] = metrics["context_degree"]
        metrics["weighted_degree_full"] = metrics["context_weighted_degree"]
        metrics["degree_percentile_full"] = metrics["context_degree_percentile"]
        metrics["strength_percentile_full"] = metrics["context_strength_percentile"]
        metrics["log1p_degree_full"] = np.log1p(pd.to_numeric(metrics["degree_full"], errors="coerce"))
        metrics["log1p_weighted_degree_full"] = np.log1p(pd.to_numeric(metrics["weighted_degree_full"], errors="coerce"))
        metrics["string_mapped"] = metrics["network_mapped"]
    edge_rows = [{"source": u, "target": v, "score": dd.get("weight", np.nan)} for u, v, dd in G.edges(data=True)]
    meta = {"network_source": "custom", "network_file": str(path), "nodes": G.number_of_nodes(), "edges": G.number_of_edges()}
    return metrics, pd.DataFrame(edge_rows), comm, meta

# -----------------------------------------------------------------------------
# Feature construction and hypothesis tests
# -----------------------------------------------------------------------------

def add_composite_network_features(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for c in NETWORK_FEATURES:
        if c not in out.columns:
            out[c] = np.nan
        out[c] = pd.to_numeric(out[c], errors="coerce")
    central = ["log1p_degree_full", "context_betweenness", "context_pagerank", "context_eigenvector", "context_kcore"]
    bridge = ["context_betweenness", "participation_coefficient"]
    redund = ["context_clustering", "topological_redundancy"]
    for c in set(central + bridge + redund):
        out[f"z_{c}"] = robust_z(out[c])
    out["centrality_constraint_score"] = out[[f"z_{c}" for c in central]].mean(axis=1, skipna=True)
    out["peripheral_score"] = -out["centrality_constraint_score"]
    out["bridge_constraint_score"] = out[[f"z_{c}" for c in bridge]].mean(axis=1, skipna=True)
    out["redundancy_buffering_score"] = out[[f"z_{c}" for c in redund]].mean(axis=1, skipna=True)
    c = out["centrality_constraint_score"]
    b = out["bridge_constraint_score"]
    if c.notna().sum() >= 4:
        q25, q75 = c.quantile([0.25, 0.75])
        b75 = b.quantile(0.75) if b.notna().any() else np.nan
        labels = []
        for _, r in out.iterrows():
            cv, bv = r.get("centrality_constraint_score"), r.get("bridge_constraint_score")
            if finite(cv) and cv >= q75:
                labels.append("BRIDGE_HUB" if finite(bv) and finite(b75) and bv >= b75 else "HUB_CORE")
            elif finite(cv) and cv <= q25:
                labels.append("PERIPHERAL")
            else:
                labels.append("INTERMEDIATE")
        out["network_position_class"] = labels
    else:
        out["network_position_class"] = "UNCLASSIFIED"
    return out


def spearman_row(hid: str, hypothesis: str, prediction: str, df: pd.DataFrame,
                 x: str, y: str, expected_sign: Optional[int], subset: str) -> Dict[str, Any]:
    d = df[[x, y]].apply(pd.to_numeric, errors="coerce").dropna()
    if len(d) < 5 or d[x].nunique() < 2 or d[y].nunique() < 2:
        return {"hypothesis_id": hid, "hypothesis": hypothesis, "prediction": prediction,
                "test": f"Spearman {x} vs {y}", "subset": subset, "n": len(d),
                "effect": np.nan, "effect_metric": "Spearman_rho", "p_value": np.nan,
                "supports_prediction": "INSUFFICIENT_DATA"}
    rho, p = stats.spearmanr(d[x], d[y])
    support = expected_sign is None or (rho > 0 if expected_sign > 0 else rho < 0)
    return {"hypothesis_id": hid, "hypothesis": hypothesis, "prediction": prediction,
            "test": f"Spearman {x} vs {y}", "subset": subset, "n": len(d),
            "effect": rho, "effect_metric": "Spearman_rho", "p_value": p,
            "observed_direction": "positive" if rho > 0 else "negative" if rho < 0 else "zero",
            "supports_prediction": bool(support)}


def logistic_univariate_row(hid: str, hypothesis: str, prediction: str, df: pd.DataFrame,
                            x: str, y: str, expected_sign: Optional[int], subset: str,
                            weight_col: Optional[str] = None) -> Dict[str, Any]:
    cols = [x, y] + ([weight_col] if weight_col and weight_col in df.columns else [])
    d = df[cols].copy()
    d[x] = pd.to_numeric(d[x], errors="coerce"); d[y] = pd.to_numeric(d[y], errors="coerce")
    d = d.dropna(subset=[x, y])
    if len(d) < 10 or d[y].nunique() < 2 or d[y].value_counts().min() < 3:
        return {"hypothesis_id": hid, "hypothesis": hypothesis, "prediction": prediction,
                "test": f"logistic {y} ~ {x}", "subset": subset, "n": len(d),
                "effect": np.nan, "effect_metric": "log_odds_per_SD", "p_value": np.nan,
                "supports_prediction": "INSUFFICIENT_DATA"}
    z = (d[x] - d[x].mean()) / (d[x].std(ddof=0) or 1.0)
    X = sm.add_constant(z.rename(x))
    try:
        if weight_col and weight_col in d.columns:
            w = pd.to_numeric(d[weight_col], errors="coerce").fillna(50).clip(1, 100) / 100.0
            model = sm.GLM(d[y].astype(float), X, family=sm.families.Binomial(), freq_weights=w).fit(cov_type="HC3")
        else:
            model = sm.GLM(d[y].astype(float), X, family=sm.families.Binomial()).fit(cov_type="HC3")
        beta, p = float(model.params[x]), float(model.pvalues[x])
        support = expected_sign is None or (beta > 0 if expected_sign > 0 else beta < 0)
        return {"hypothesis_id": hid, "hypothesis": hypothesis, "prediction": prediction,
                "test": f"logistic {y} ~ {x}", "subset": subset, "n": len(d),
                "effect": beta, "effect_metric": "log_odds_per_SD", "odds_ratio_per_SD": math.exp(beta),
                "p_value": p, "supports_prediction": bool(support),
                "observed_direction": "positive" if beta > 0 else "negative" if beta < 0 else "zero"}
    except Exception as e:
        return {"hypothesis_id": hid, "hypothesis": hypothesis, "prediction": prediction,
                "test": f"logistic {y} ~ {x}", "subset": subset, "n": len(d),
                "effect": np.nan, "effect_metric": "log_odds_per_SD", "p_value": np.nan,
                "supports_prediction": "MODEL_FAILED", "note": str(e)}


def wls_univariate_row(hid: str, hypothesis: str, prediction: str, df: pd.DataFrame,
                       x: str, y: str, expected_sign: Optional[int], subset: str,
                       weight_col: Optional[str] = None) -> Dict[str, Any]:
    cols = [x, y] + ([weight_col] if weight_col and weight_col in df.columns else [])
    d = df[cols].copy()
    d[x] = pd.to_numeric(d[x], errors="coerce"); d[y] = pd.to_numeric(d[y], errors="coerce")
    d = d.dropna(subset=[x, y])
    if len(d) < 7 or d[x].nunique() < 2:
        return {"hypothesis_id": hid, "hypothesis": hypothesis, "prediction": prediction,
                "test": f"WLS {y} ~ {x}", "subset": subset, "n": len(d),
                "effect": np.nan, "effect_metric": "Ma_per_SD", "p_value": np.nan,
                "supports_prediction": "INSUFFICIENT_DATA"}
    z = (d[x] - d[x].mean()) / (d[x].std(ddof=0) or 1.0)
    X = sm.add_constant(z.rename(x))
    try:
        if weight_col and weight_col in d.columns:
            w = pd.to_numeric(d[weight_col], errors="coerce").fillna(50).clip(1, 100) / 100.0
        else:
            w = pd.Series(1.0, index=d.index)
        model = sm.WLS(d[y].astype(float), X, weights=w).fit(cov_type="HC3")
        beta, p = float(model.params[x]), float(model.pvalues[x])
        support = expected_sign is None or (beta > 0 if expected_sign > 0 else beta < 0)
        return {"hypothesis_id": hid, "hypothesis": hypothesis, "prediction": prediction,
                "test": f"WLS {y} ~ {x}", "subset": subset, "n": len(d),
                "effect": beta, "effect_metric": "Ma_per_SD", "p_value": p,
                "supports_prediction": bool(support),
                "observed_direction": "positive" if beta > 0 else "negative" if beta < 0 else "zero",
                "r_squared": float(model.rsquared)}
    except Exception as e:
        return {"hypothesis_id": hid, "hypothesis": hypothesis, "prediction": prediction,
                "test": f"WLS {y} ~ {x}", "subset": subset, "n": len(d),
                "effect": np.nan, "effect_metric": "Ma_per_SD", "p_value": np.nan,
                "supports_prediction": "MODEL_FAILED", "note": str(e)}


def study_gene_edges(edges: pd.DataFrame, genes: Sequence[str]) -> pd.DataFrame:
    if edges.empty:
        return pd.DataFrame(columns=["source", "target", "score"])
    gs = set(str(g).upper() for g in genes)
    d = edges.copy()
    d["source"] = d["source"].astype(str).str.upper(); d["target"] = d["target"].astype(str).str.upper()
    return d[d["source"].isin(gs) & d["target"].isin(gs)].copy()


def temporal_edge_clustering_test(gene_df: pd.DataFrame, edges: pd.DataFrame,
                                  permutations: int, rng: np.random.Generator) -> Dict[str, Any]:
    age = {str(r.gene): num(r.earliest_cetacean_loss_age_ma) for _, r in gene_df.iterrows()
           if finite(r.get("earliest_cetacean_loss_age_ma", np.nan))}
    e = study_gene_edges(edges, age.keys())
    pairs = [(r.source, r.target, num(r.score, 1.0)) for _, r in e.iterrows() if r.source in age and r.target in age]
    if len(pairs) < 3:
        return {"hypothesis_id": "H5", "hypothesis": "Temporal co-loss clustering",
                "prediction": "interacting lost genes should have more similar loss ages than expected by chance",
                "test": "edge age-difference permutation", "n": len(pairs), "effect": np.nan,
                "effect_metric": "observed_minus_null_mean_abs_age_difference", "p_value": np.nan,
                "supports_prediction": "INSUFFICIENT_DATA"}
    obs = np.average([abs(age[a] - age[b]) for a, b, w in pairs], weights=[w for a, b, w in pairs])
    genes = sorted(age); vals = np.array([age[g] for g in genes], dtype=float)
    null = []
    for _ in range(permutations):
        perm = rng.permutation(vals); pa = dict(zip(genes, perm))
        null.append(np.average([abs(pa[a] - pa[b]) for a, b, w in pairs], weights=[w for a, b, w in pairs]))
    null = np.asarray(null)
    p = (1 + np.sum(null <= obs)) / (len(null) + 1)
    return {"hypothesis_id": "H5", "hypothesis": "Temporal co-loss clustering",
            "prediction": "interacting lost genes should have more similar loss ages than expected by chance",
            "test": "edge age-difference permutation", "subset": "genes with dated cetacean losses",
            "n": len(pairs), "effect": float(obs - null.mean()),
            "effect_metric": "observed_minus_null_mean_abs_age_difference_Ma", "observed_statistic": obs,
            "null_mean": float(null.mean()), "p_value": p, "supports_prediction": bool(obs < null.mean())}


def morans_i_test(gene_df: pd.DataFrame, edges: pd.DataFrame, permutations: int,
                  rng: np.random.Generator) -> Dict[str, Any]:
    age = {str(r.gene): num(r.earliest_cetacean_loss_age_ma) for _, r in gene_df.iterrows()
           if finite(r.get("earliest_cetacean_loss_age_ma", np.nan))}
    genes = sorted(age)
    if len(genes) < 5:
        return {"hypothesis_id": "H6", "hypothesis": "Network autocorrelation of loss timing",
                "prediction": "neighboring genes should have positively autocorrelated loss ages",
                "test": "Moran's I permutation", "n": len(genes), "effect": np.nan,
                "effect_metric": "Morans_I", "p_value": np.nan, "supports_prediction": "INSUFFICIENT_DATA"}
    idx = {g: i for i, g in enumerate(genes)}
    W = np.zeros((len(genes), len(genes)), dtype=float)
    for _, r in study_gene_edges(edges, genes).iterrows():
        a, b = str(r.source), str(r.target)
        if a in idx and b in idx:
            w = num(r.score, 1.0)
            W[idx[a], idx[b]] = max(W[idx[a], idx[b]], w)
            W[idx[b], idx[a]] = max(W[idx[b], idx[a]], w)
    S0 = W.sum()
    if S0 <= 0:
        return {"hypothesis_id": "H6", "hypothesis": "Network autocorrelation of loss timing",
                "prediction": "neighboring genes should have positively autocorrelated loss ages",
                "test": "Moran's I permutation", "n": len(genes), "effect": np.nan,
                "effect_metric": "Morans_I", "p_value": np.nan, "supports_prediction": "NO_STUDY_GENE_EDGES"}
    x = np.array([age[g] for g in genes], dtype=float)
    def calc(v: np.ndarray) -> float:
        z = v - v.mean(); den = np.sum(z * z)
        return len(v) / S0 * float(np.sum(W * np.outer(z, z))) / den if den > 0 else np.nan
    obs = calc(x)
    null = np.array([calc(rng.permutation(x)) for _ in range(permutations)], dtype=float)
    p = (1 + np.sum(null >= obs)) / (len(null) + 1)
    return {"hypothesis_id": "H6", "hypothesis": "Network autocorrelation of loss timing",
            "prediction": "neighboring genes should have positively autocorrelated loss ages",
            "test": "Moran's I permutation", "subset": "dated loss genes", "n": len(genes),
            "effect": obs, "effect_metric": "Morans_I", "null_mean": float(np.nanmean(null)),
            "p_value": p, "supports_prediction": bool(obs > np.nanmean(null))}


def module_permutation_tests(gene_df: pd.DataFrame, permutations: int,
                             rng: np.random.Generator) -> List[Dict[str, Any]]:
    rows = []
    d = gene_df.copy()
    if "community_id" not in d.columns:
        return rows
    d["community_id"] = pd.to_numeric(d["community_id"], errors="coerce")
    d = d[d["community_id"].notna() & d["cetacean_loss_present"].isin([0, 1])]
    # Keep modules represented by >=2 study genes.
    counts = d["community_id"].value_counts()
    d = d[d["community_id"].isin(counts[counts >= 2].index)]
    if len(d) >= 12 and d["cetacean_loss_present"].nunique() == 2 and d["community_id"].nunique() >= 2:
        tab = pd.crosstab(d["community_id"], d["cetacean_loss_present"])
        obs = stats.chi2_contingency(tab, correction=False)[0]
        vals = d["cetacean_loss_present"].to_numpy()
        null = []
        for _ in range(permutations):
            dd = d.copy(); dd["perm"] = rng.permutation(vals)
            tt = pd.crosstab(dd["community_id"], dd["perm"])
            try: null.append(stats.chi2_contingency(tt, correction=False)[0])
            except Exception: null.append(0.0)
        p = (1 + np.sum(np.asarray(null) >= obs)) / (len(null) + 1)
        rows.append({"hypothesis_id": "H7a", "hypothesis": "Module-specific loss susceptibility",
                     "prediction": "loss probability differs among network communities",
                     "test": "community x loss permutation chi-square", "subset": "callable analyzed genes",
                     "n": len(d), "effect": obs, "effect_metric": "chi_square", "p_value": p,
                     "supports_prediction": bool(obs > np.mean(null))})
    a = gene_df[["community_id", "earliest_cetacean_loss_age_ma"]].copy()
    a["community_id"] = pd.to_numeric(a["community_id"], errors="coerce")
    a["earliest_cetacean_loss_age_ma"] = pd.to_numeric(a["earliest_cetacean_loss_age_ma"], errors="coerce")
    a = a.dropna()
    cc = a["community_id"].value_counts(); a = a[a["community_id"].isin(cc[cc >= 2].index)]
    if len(a) >= 10 and a["community_id"].nunique() >= 2:
        groups = [g["earliest_cetacean_loss_age_ma"].to_numpy() for _, g in a.groupby("community_id")]
        obs = stats.kruskal(*groups).statistic
        vals = a["earliest_cetacean_loss_age_ma"].to_numpy()
        null = []
        for _ in range(permutations):
            aa = a.copy(); aa["perm"] = rng.permutation(vals)
            gg = [g["perm"].to_numpy() for _, g in aa.groupby("community_id")]
            null.append(stats.kruskal(*gg).statistic)
        p = (1 + np.sum(np.asarray(null) >= obs)) / (len(null) + 1)
        rows.append({"hypothesis_id": "H7b", "hypothesis": "Module-specific loss timing",
                     "prediction": "loss timing differs among network communities",
                     "test": "community timing permutation Kruskal-Wallis", "subset": "dated loss genes",
                     "n": len(a), "effect": obs, "effect_metric": "Kruskal_H", "p_value": p,
                     "supports_prediction": bool(obs > np.mean(null))})
    return rows


def cox_proxy_tests(gene_df: pd.DataFrame, start_age_ma: float = 53.92) -> List[Dict[str, Any]]:
    """Exploratory first-loss survival proxy. This is not a branch-aware phylogenetic hazard model."""
    rows = []
    for feat, expected in [("centrality_constraint_score", -1), ("peripheral_score", 1),
                           ("redundancy_buffering_score", 1), ("bridge_constraint_score", -1)]:
        if feat not in gene_df.columns:
            continue
        d = gene_df[[feat, "cetacean_loss_present", "earliest_cetacean_loss_age_ma"]].copy()
        d[feat] = pd.to_numeric(d[feat], errors="coerce")
        d["cetacean_loss_present"] = pd.to_numeric(d["cetacean_loss_present"], errors="coerce")
        age = pd.to_numeric(d["earliest_cetacean_loss_age_ma"], errors="coerce")
        d["duration"] = np.where(d["cetacean_loss_present"] == 1, start_age_ma - age, start_age_ma)
        d = d.dropna(subset=[feat, "cetacean_loss_present", "duration"])
        d = d[(d["duration"] >= 0) & (d["duration"] <= start_age_ma + 1e-6)]
        if len(d) < 15 or d["cetacean_loss_present"].sum() < 4 or (d["cetacean_loss_present"] == 0).sum() < 4:
            continue
        z = (d[feat] - d[feat].mean()) / (d[feat].std(ddof=0) or 1.0)
        try:
            model = sm.duration.PHReg(d["duration"].astype(float), z.to_frame(feat), status=d["cetacean_loss_present"].astype(int)).fit(disp=False)
            beta = float(model.params[0]); p = float(model.pvalues[0]); hr = math.exp(beta)
            # Expected sign is on hazard: centrality/bridge should reduce hazard, peripheral/redundancy increase it.
            rows.append({"hypothesis_id": "H8", "hypothesis": "First-loss survival proxy",
                         "prediction": "network position changes the hazard of the first inferred cetacean loss",
                         "test": f"Cox PH proxy: hazard ~ {feat}", "subset": "analyzed genes; exploratory first-loss proxy",
                         "n": len(d), "effect": beta, "effect_metric": "log_hazard_per_SD",
                         "hazard_ratio_per_SD": hr, "p_value": p,
                         "supports_prediction": bool(beta < 0 if expected < 0 else beta > 0),
                         "note": "First inferred loss anywhere in Cetacea is treated as the event; independent lineage opportunity is not modeled."})
        except Exception as e:
            rows.append({"hypothesis_id": "H8", "hypothesis": "First-loss survival proxy",
                         "prediction": "network position changes the hazard of the first inferred cetacean loss",
                         "test": f"Cox PH proxy: hazard ~ {feat}", "subset": "analyzed genes",
                         "n": len(d), "effect": np.nan, "effect_metric": "log_hazard_per_SD",
                         "p_value": np.nan, "supports_prediction": "MODEL_FAILED", "note": str(e)})
    return rows


def run_hypothesis_tests(gene_df: pd.DataFrame, edges: pd.DataFrame,
                         *, permutations: int, seed: int) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows: List[Dict[str, Any]] = []
    callable_df = gene_df[gene_df["analysis_status"].isin(["CONFIDENT_CETACEAN_LOSS", "LOW_RELIABILITY_CETACEAN_LOSS", "NO_INFERRED_CETACEAN_LOSS"])].copy()
    highrel = callable_df[pd.to_numeric(callable_df.get("reliability_index_0_100", np.nan), errors="coerce") >= 60].copy()
    loss_df = gene_df[pd.to_numeric(gene_df.get("cetacean_loss_present", 0), errors="coerce") == 1].copy()
    highrel_loss = loss_df[pd.to_numeric(loss_df.get("reliability_index_0_100", np.nan), errors="coerce") >= 60].copy()

    # H1: peripheral genes are easier to lose.
    rows.append(logistic_univariate_row("H1", "Peripheral-loss susceptibility",
        "more peripheral genes are more likely to show a cetacean loss", callable_df,
        "peripheral_score", "cetacean_loss_present", +1, "all callable genes", "reliability_index_0_100"))
    rows.append(logistic_univariate_row("H1", "Peripheral-loss susceptibility",
        "more peripheral genes are more likely to show a cetacean loss", highrel,
        "peripheral_score", "cetacean_loss_present", +1, "reliability >=60", None))

    # H2: hubs are retained longer. Larger Ma means earlier loss, so predicted centrality-age sign is negative.
    rows.append(spearman_row("H2", "Hub-conservation timing",
        "high-centrality genes should be lost later, giving a negative centrality vs loss-age association",
        loss_df, "centrality_constraint_score", "earliest_cetacean_loss_age_ma", -1, "all dated losses"))
    rows.append(wls_univariate_row("H2", "Hub-conservation timing",
        "high-centrality genes should be lost later", loss_df,
        "centrality_constraint_score", "earliest_cetacean_loss_age_ma", -1,
        "all dated losses", "reliability_index_0_100"))
    rows.append(spearman_row("H2", "Hub-conservation timing",
        "high-centrality genes should be lost later", highrel_loss,
        "centrality_constraint_score", "earliest_cetacean_loss_age_ma", -1, "reliability >=60"))

    # H3: structurally redundant neighborhoods can buffer node loss.
    rows.append(logistic_univariate_row("H3", "Topological buffering",
        "genes with more redundant local neighborhoods are more loss-tolerant and therefore more likely to be lost",
        callable_df, "redundancy_buffering_score", "cetacean_loss_present", +1, "all callable genes", "reliability_index_0_100"))
    rows.append(spearman_row("H3", "Topological buffering",
        "greater redundancy should permit earlier loss", loss_df,
        "redundancy_buffering_score", "earliest_cetacean_loss_age_ma", +1, "dated losses"))

    # H4: bridges / cross-module connectors are constrained.
    rows.append(logistic_univariate_row("H4", "Bridge and module constraint",
        "cross-module bridge genes should be less likely to be lost", callable_df,
        "bridge_constraint_score", "cetacean_loss_present", -1, "all callable genes", "reliability_index_0_100"))
    rows.append(spearman_row("H4", "Bridge and module constraint",
        "bridge genes should be lost later", loss_df,
        "bridge_constraint_score", "earliest_cetacean_loss_age_ma", -1, "dated losses"))

    rows.append(temporal_edge_clustering_test(gene_df, edges, permutations, rng))
    rows.append(morans_i_test(gene_df, edges, permutations, rng))
    rows.extend(module_permutation_tests(gene_df, permutations, rng))

    # H8: repeated independent losses as a tolerance signal.
    rows.append(spearman_row("H9", "Repeated-loss tolerance",
        "genes with topologically redundant neighborhoods should tolerate more independent loss events",
        loss_df, "redundancy_buffering_score", "cetacean_loss_origin_count", +1, "genes with inferred losses"))
    rows.append(spearman_row("H9", "Repeated-loss tolerance",
        "highly central genes should show fewer independent losses", loss_df,
        "centrality_constraint_score", "cetacean_loss_origin_count", -1, "genes with inferred losses"))

    rows.extend(cox_proxy_tests(callable_df))
    out = pd.DataFrame(rows)
    if not out.empty:
        out["q_value_BH"] = bh_fdr(pd.to_numeric(out.get("p_value", np.nan), errors="coerce"))
        out["significant_FDR_0.05"] = pd.to_numeric(out["q_value_BH"], errors="coerce") < 0.05
    return out

# -----------------------------------------------------------------------------
# Predictive and data-driven models
# -----------------------------------------------------------------------------

def usable_feature_columns(df: pd.DataFrame, features: Sequence[str] = NETWORK_FEATURES) -> List[str]:
    out = []
    for c in features:
        if c in df.columns:
            x = pd.to_numeric(df[c], errors="coerce")
            if x.notna().sum() >= 5 and x.nunique(dropna=True) >= 2:
                out.append(c)
    return out


def make_numeric_pipeline(estimator) -> Pipeline:
    return Pipeline([
        ("impute", SimpleImputer(strategy="median")),
        ("scale", StandardScaler()),
        ("model", estimator),
    ])


def classifier_cv_predictions(df: pd.DataFrame, features: List[str], estimator,
                              seed: int) -> Tuple[np.ndarray, np.ndarray, List[Tuple[np.ndarray, np.ndarray]]]:
    X = df[features].apply(pd.to_numeric, errors="coerce")
    y = pd.to_numeric(df["cetacean_loss_present"], errors="coerce").astype(int).to_numpy()
    counts = Counter(y); folds = min(5, min(counts.values()))
    if folds < 2:
        raise ValueError("insufficient class counts")
    cv = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed)
    pred = np.full(len(df), np.nan); cls = np.full(len(df), -1)
    splits = []
    for tr, te in cv.split(X, y):
        m = clone(estimator); m.fit(X.iloc[tr], y[tr])
        if hasattr(m, "predict_proba"):
            pp = m.predict_proba(X.iloc[te])[:, 1]
        elif hasattr(m, "decision_function"):
            s = m.decision_function(X.iloc[te]); pp = 1 / (1 + np.exp(-s))
        else:
            pp = m.predict(X.iloc[te]).astype(float)
        pred[te] = pp; cls[te] = (pp >= 0.5).astype(int)
        splits.append((tr, te))
    return pred, cls, splits


def regressor_cv_predictions(df: pd.DataFrame, features: List[str], estimator,
                             seed: int) -> Tuple[np.ndarray, List[Tuple[np.ndarray, np.ndarray]]]:
    X = df[features].apply(pd.to_numeric, errors="coerce")
    y = pd.to_numeric(df["earliest_cetacean_loss_age_ma"], errors="coerce").to_numpy()
    folds = min(5, max(2, len(df) // 4))
    if len(df) < 8 or folds < 2:
        raise ValueError("insufficient timing observations")
    cv = KFold(n_splits=folds, shuffle=True, random_state=seed)
    pred = np.full(len(df), np.nan); splits = []
    for tr, te in cv.split(X):
        m = clone(estimator); m.fit(X.iloc[tr], y[tr]); pred[te] = m.predict(X.iloc[te]); splits.append((tr, te))
    return pred, splits


def classification_metrics(y: np.ndarray, pred: np.ndarray) -> Dict[str, float]:
    good = np.isfinite(pred)
    yy, pp = y[good], pred[good]
    if len(np.unique(yy)) < 2:
        return {"roc_auc": np.nan, "average_precision": np.nan, "balanced_accuracy": np.nan}
    return {
        "roc_auc": float(roc_auc_score(yy, pp)),
        "average_precision": float(average_precision_score(yy, pp)),
        "balanced_accuracy": float(balanced_accuracy_score(yy, (pp >= 0.5).astype(int))),
    }


def regression_metrics(y: np.ndarray, pred: np.ndarray) -> Dict[str, float]:
    good = np.isfinite(y) & np.isfinite(pred); yy, pp = y[good], pred[good]
    rho = stats.spearmanr(yy, pp).statistic if len(yy) >= 3 and len(np.unique(pp)) > 1 else np.nan
    return {
        "mae_ma": float(mean_absolute_error(yy, pp)) if len(yy) else np.nan,
        "r2": float(r2_score(yy, pp)) if len(yy) >= 2 else np.nan,
        "spearman_predicted_vs_observed": float(rho) if finite(rho) else np.nan,
    }


def network_diffusion_predictions(df: pd.DataFrame, edges: pd.DataFrame, seed: int) -> np.ndarray:
    genes = df["gene"].astype(str).tolist()
    y = pd.to_numeric(df["earliest_cetacean_loss_age_ma"], errors="coerce").to_numpy()
    idx = {g: i for i, g in enumerate(genes)}
    adj: Dict[str, List[Tuple[str, float]]] = defaultdict(list)
    for _, r in study_gene_edges(edges, genes).iterrows():
        a, b, w = str(r.source), str(r.target), num(r.score, 1.0)
        adj[a].append((b, w)); adj[b].append((a, w))
    folds = min(5, max(2, len(df) // 4))
    if len(df) < 8:
        return np.full(len(df), np.nan)
    cv = KFold(n_splits=folds, shuffle=True, random_state=seed)
    pred = np.full(len(df), np.nan)
    for tr, te in cv.split(np.arange(len(df))):
        train = set(tr); mean = float(np.mean(y[tr]))
        for j in te:
            vals, ws = [], []
            for ng, w in adj.get(genes[j], []):
                if ng in idx and idx[ng] in train and finite(y[idx[ng]]):
                    vals.append(y[idx[ng]]); ws.append(max(1e-6, w))
            pred[j] = float(np.average(vals, weights=ws)) if vals else mean
    return pred


def permutation_p_classifier(df: pd.DataFrame, features: List[str], estimator, observed_auc: float,
                             nperm: int, seed: int) -> float:
    if not finite(observed_auc) or nperm <= 0:
        return np.nan
    rng = np.random.default_rng(seed); y0 = df["cetacean_loss_present"].to_numpy().copy(); vals = []
    for i in range(nperm):
        dd = df.copy(); dd["cetacean_loss_present"] = rng.permutation(y0)
        try:
            p, _, _ = classifier_cv_predictions(dd, features, estimator, seed + i + 11)
            vals.append(classification_metrics(dd["cetacean_loss_present"].to_numpy().astype(int), p)["roc_auc"])
        except Exception:
            continue
    arr = np.asarray([x for x in vals if finite(x)])
    return float((1 + np.sum(arr >= observed_auc)) / (len(arr) + 1)) if len(arr) else np.nan


def permutation_p_regressor(df: pd.DataFrame, features: List[str], estimator, observed_mae: float,
                            nperm: int, seed: int) -> float:
    if not finite(observed_mae) or nperm <= 0:
        return np.nan
    rng = np.random.default_rng(seed); y0 = df["earliest_cetacean_loss_age_ma"].to_numpy().copy(); vals = []
    for i in range(nperm):
        dd = df.copy(); dd["earliest_cetacean_loss_age_ma"] = rng.permutation(y0)
        try:
            p, _ = regressor_cv_predictions(dd, features, estimator, seed + i + 17)
            vals.append(regression_metrics(dd["earliest_cetacean_loss_age_ma"].to_numpy(float), p)["mae_ma"])
        except Exception:
            continue
    arr = np.asarray([x for x in vals if finite(x)])
    return float((1 + np.sum(arr <= observed_mae)) / (len(arr) + 1)) if len(arr) else np.nan


def extract_linear_coefficients(pipe: Pipeline, features: List[str], model_name: str,
                                outcome: str) -> pd.DataFrame:
    model = pipe.named_steps.get("model")
    coef = getattr(model, "coef_", None)
    if coef is None:
        return pd.DataFrame()
    c = np.asarray(coef).reshape(-1)
    rows = []
    for f, v in zip(features, c):
        rows.append({"model": model_name, "outcome": outcome, "feature": f,
                     "standardized_coefficient": float(v), "absolute_coefficient": abs(float(v))})
    intercept = getattr(model, "intercept_", [np.nan])
    rows.append({"model": model_name, "outcome": outcome, "feature": "INTERCEPT",
                 "standardized_coefficient": float(np.asarray(intercept).reshape(-1)[0]),
                 "absolute_coefficient": np.nan})
    return pd.DataFrame(rows)


def extract_tree_importances(pipe: Pipeline, features: List[str], model_name: str,
                             outcome: str) -> pd.DataFrame:
    model = pipe.named_steps.get("model")
    imp = getattr(model, "feature_importances_", None)
    if imp is None:
        return pd.DataFrame()
    return pd.DataFrame({"model": model_name, "outcome": outcome, "feature": features,
                         "feature_importance": np.asarray(imp, dtype=float)})


def evaluate_models(gene_df: pd.DataFrame, edges: pd.DataFrame, *, seed: int,
                    model_permutations: int) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    perf, preds, coeffs, importances = [], [], [], []
    features = usable_feature_columns(gene_df)
    if not features:
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame()

    # Loss susceptibility models. Include only callable status, not unresolved genes.
    cls = gene_df[gene_df["analysis_status"].isin(["CONFIDENT_CETACEAN_LOSS", "LOW_RELIABILITY_CETACEAN_LOSS", "NO_INFERRED_CETACEAN_LOSS"])].copy()
    cls = cls[pd.to_numeric(cls["cetacean_loss_present"], errors="coerce").isin([0, 1])]
    classifiers = {
        "baseline_prevalence": Pipeline([("impute", SimpleImputer(strategy="median")), ("model", DummyClassifier(strategy="prior"))]),
        "logistic_L2": make_numeric_pipeline(LogisticRegression(max_iter=5000, C=1.0, class_weight="balanced", random_state=seed)),
        "logistic_elasticnet": make_numeric_pipeline(LogisticRegression(max_iter=5000, penalty="elasticnet", solver="saga", l1_ratio=0.5, C=1.0, class_weight="balanced", random_state=seed)),
        "random_forest": Pipeline([("impute", SimpleImputer(strategy="median")), ("model", RandomForestClassifier(n_estimators=600, min_samples_leaf=2, class_weight="balanced", random_state=seed, n_jobs=-1))]),
        "hist_gradient_boosting": Pipeline([("impute", SimpleImputer(strategy="median")), ("model", HistGradientBoostingClassifier(max_iter=250, l2_regularization=1.0, random_state=seed))]),
    }
    cls_estimators = {}
    if len(cls) >= 12 and cls["cetacean_loss_present"].nunique() == 2 and cls["cetacean_loss_present"].value_counts().min() >= 3:
        y = cls["cetacean_loss_present"].astype(int).to_numpy()
        for name, est in classifiers.items():
            try:
                pp, cc, _ = classifier_cv_predictions(cls, features, est, seed)
                met = classification_metrics(y, pp)
                perf.append({"task": "loss_susceptibility", "model": name, "n": len(cls), "feature_count": len(features), **met})
                for g, yy, p in zip(cls["gene"], y, pp):
                    preds.append({"task": "loss_susceptibility", "model": name, "gene": g, "observed": yy, "predicted": p})
                cls_estimators[name] = est
            except Exception as e:
                perf.append({"task": "loss_susceptibility", "model": name, "n": len(cls), "feature_count": len(features), "error": str(e)})
        # Permutation significance for best non-baseline classifier.
        candidates = [r for r in perf if r.get("task") == "loss_susceptibility" and r.get("model") != "baseline_prevalence" and finite(r.get("roc_auc", np.nan))]
        if candidates:
            best = max(candidates, key=lambda r: r["roc_auc"]); est = cls_estimators.get(best["model"])
            if est is not None:
                pperm = permutation_p_classifier(cls, features, est, best["roc_auc"], model_permutations, seed + 101)
                best["permutation_p_value_vs_label_null"] = pperm
        # Fit interpretable and tree models on all data.
        for name in ["logistic_elasticnet", "logistic_L2", "random_forest"]:
            est = cls_estimators.get(name, classifiers.get(name))
            try:
                fit = clone(est).fit(cls[features].apply(pd.to_numeric, errors="coerce"), y)
                c = extract_linear_coefficients(fit, features, name, "cetacean_loss_present")
                if not c.empty: coeffs.append(c)
                z = extract_tree_importances(fit, features, name, "cetacean_loss_present")
                if not z.empty: importances.append(z)
            except Exception:
                pass

    # Timing models among genes with a dated first loss.
    reg = gene_df[pd.to_numeric(gene_df.get("cetacean_loss_present", 0), errors="coerce") == 1].copy()
    reg["earliest_cetacean_loss_age_ma"] = pd.to_numeric(reg["earliest_cetacean_loss_age_ma"], errors="coerce")
    reg = reg[reg["earliest_cetacean_loss_age_ma"].notna()].copy()
    regressors = {
        "baseline_median": Pipeline([("impute", SimpleImputer(strategy="median")), ("model", DummyRegressor(strategy="median"))]),
        "ridge": make_numeric_pipeline(Ridge(alpha=1.0)),
        "elastic_net": make_numeric_pipeline(ElasticNet(alpha=0.05, l1_ratio=0.5, max_iter=10000, random_state=seed)),
        "random_forest": Pipeline([("impute", SimpleImputer(strategy="median")), ("model", RandomForestRegressor(n_estimators=700, min_samples_leaf=2, random_state=seed, n_jobs=-1))]),
        "hist_gradient_boosting": Pipeline([("impute", SimpleImputer(strategy="median")), ("model", HistGradientBoostingRegressor(max_iter=250, l2_regularization=1.0, random_state=seed))]),
    }
    reg_estimators = {}
    if len(reg) >= 8:
        y = reg["earliest_cetacean_loss_age_ma"].astype(float).to_numpy()
        for name, est in regressors.items():
            try:
                pp, _ = regressor_cv_predictions(reg, features, est, seed)
                met = regression_metrics(y, pp)
                perf.append({"task": "loss_timing", "model": name, "n": len(reg), "feature_count": len(features), **met})
                for g, yy, p in zip(reg["gene"], y, pp):
                    preds.append({"task": "loss_timing", "model": name, "gene": g, "observed": yy, "predicted": p})
                reg_estimators[name] = est
            except Exception as e:
                perf.append({"task": "loss_timing", "model": name, "n": len(reg), "feature_count": len(features), "error": str(e)})
        # Network diffusion model provides a mechanistically distinct neighbor model.
        dp = network_diffusion_predictions(reg, edges, seed)
        dm = regression_metrics(y, dp)
        perf.append({"task": "loss_timing", "model": "network_neighbor_diffusion", "n": len(reg), "feature_count": 0, **dm})
        for g, yy, p in zip(reg["gene"], y, dp):
            preds.append({"task": "loss_timing", "model": "network_neighbor_diffusion", "gene": g, "observed": yy, "predicted": p})

        candidates = [r for r in perf if r.get("task") == "loss_timing" and r.get("model") not in {"baseline_median", "network_neighbor_diffusion"} and finite(r.get("mae_ma", np.nan))]
        if candidates:
            best = min(candidates, key=lambda r: r["mae_ma"]); est = reg_estimators.get(best["model"])
            if est is not None:
                best["permutation_p_value_vs_label_null"] = permutation_p_regressor(reg, features, est, best["mae_ma"], model_permutations, seed + 303)
        for name in ["elastic_net", "ridge", "random_forest"]:
            est = reg_estimators.get(name, regressors.get(name))
            try:
                fit = clone(est).fit(reg[features].apply(pd.to_numeric, errors="coerce"), y)
                c = extract_linear_coefficients(fit, features, name, "earliest_cetacean_loss_age_ma")
                if not c.empty: coeffs.append(c)
                z = extract_tree_importances(fit, features, name, "earliest_cetacean_loss_age_ma")
                if not z.empty: importances.append(z)
            except Exception:
                pass

    return pd.DataFrame(perf), pd.DataFrame(preds), (pd.concat(coeffs, ignore_index=True) if coeffs else pd.DataFrame()), (pd.concat(importances, ignore_index=True) if importances else pd.DataFrame())


def discover_empirical_regimes(gene_df: pd.DataFrame, seed: int) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Discover reproducible multivariate evolutionary regimes without claiming a new mechanism a priori."""
    loss = gene_df[pd.to_numeric(gene_df.get("cetacean_loss_present", 0), errors="coerce") == 1].copy()
    features = [c for c in ["centrality_constraint_score", "redundancy_buffering_score", "bridge_constraint_score",
                            "context_clustering", "participation_coefficient", "earliest_cetacean_loss_age_ma",
                            "cetacean_loss_origin_count"] if c in loss.columns]
    if len(loss) < 10 or len(features) < 3:
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    X = loss[features].apply(pd.to_numeric, errors="coerce")
    imp = SimpleImputer(strategy="median"); sc = StandardScaler()
    Z = sc.fit_transform(imp.fit_transform(X))
    max_k = min(5, max(2, len(loss) // 5))
    fits = []
    for k in range(1, max_k + 1):
        try:
            gm = GaussianMixture(n_components=k, covariance_type="full", random_state=seed, n_init=10).fit(Z)
            fits.append((k, gm.bic(Z), gm))
        except Exception:
            pass
    if not fits:
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    best_k, best_bic, best = min(fits, key=lambda x: x[1])
    labels = best.predict(Z)
    assign = loss[["gene"]].copy(); assign["empirical_regime"] = [f"R{x + 1}" for x in labels]
    assign["gmm_posterior_max"] = best.predict_proba(Z).max(axis=1)
    for c in features:
        assign[c] = pd.to_numeric(loss[c], errors="coerce").to_numpy()
    cent = assign.groupby("empirical_regime")[features].median(numeric_only=True).reset_index()
    cent["gene_count"] = assign.groupby("empirical_regime").size().reindex(cent["empirical_regime"]).values
    bic = pd.DataFrame([{"components": k, "BIC": b, "selected": k == best_k} for k, b, _ in fits])
    return assign, cent, bic


def empirical_equations(coeff_df: pd.DataFrame) -> pd.DataFrame:
    if coeff_df.empty:
        return pd.DataFrame()
    rows = []
    for (model, outcome), g in coeff_df.groupby(["model", "outcome"]):
        inter = g[g["feature"] == "INTERCEPT"]
        terms = g[g["feature"] != "INTERCEPT"].copy()
        terms = terms.sort_values("absolute_coefficient", ascending=False)
        ic = num(inter["standardized_coefficient"].iloc[0]) if len(inter) else 0.0
        expr = f"{outcome} = {ic:.4g}"
        for _, r in terms.iterrows():
            b = num(r["standardized_coefficient"])
            expr += f" {'+' if b >= 0 else '-'} {abs(b):.4g}*z({r['feature']})"
        rows.append({"model": model, "outcome": outcome, "equation_standardized_features": expr,
                     "interpretation": "Empirical fitted relation, not a mechanistic evolutionary law; validate on independent genes/species."})
    return pd.DataFrame(rows)

# -----------------------------------------------------------------------------
# Additional biological interpretation: enrichment, iteration robustness, models
# -----------------------------------------------------------------------------

def string_enrichment_group(genes: Sequence[str], label: str, species: int) -> pd.DataFrame:
    genes = [str(g) for g in genes if str(g)]
    if len(genes) < 2:
        return pd.DataFrame()
    try:
        import requests
        endpoint = f"{STRING_BASE}/tsv/enrichment"
        r = requests.post(endpoint, data={"identifiers": "\r".join(genes), "species": species,
                                          "caller_identity": "cetacean_gene_network_evolution"}, timeout=90)
        if r.status_code >= 400 or not r.text.strip():
            return pd.DataFrame()
        d = pd.read_csv(io.StringIO(r.text), sep="\t")
        d.insert(0, "gene_group", label)
        d.insert(1, "input_gene_count", len(genes))
        return d
    except Exception as e:
        logging.warning("STRING enrichment failed for %s: %s", label, e)
        return pd.DataFrame()


def run_functional_enrichment(gene_df: pd.DataFrame, regime_assign: pd.DataFrame,
                              species: int) -> pd.DataFrame:
    groups: Dict[str, List[str]] = {}
    loss = gene_df[pd.to_numeric(gene_df.get("cetacean_loss_present", 0), errors="coerce") == 1].copy()
    age = pd.to_numeric(loss.get("earliest_cetacean_loss_age_ma", np.nan), errors="coerce")
    if age.notna().sum() >= 6:
        q1, q2 = age.quantile([1/3, 2/3])
        groups["early_loss_oldest_third"] = loss.loc[age >= q2, "gene"].astype(str).tolist()
        groups["late_loss_youngest_third"] = loss.loc[age <= q1, "gene"].astype(str).tolist()
    if "network_position_class" in loss.columns:
        for cls in ["PERIPHERAL", "HUB_CORE", "BRIDGE_HUB"]:
            gg = loss.loc[loss["network_position_class"] == cls, "gene"].astype(str).tolist()
            if len(gg) >= 2:
                groups[f"lost_{cls.lower()}"] = gg
    if not regime_assign.empty:
        for reg, g in regime_assign.groupby("empirical_regime"):
            if len(g) >= 2:
                groups[f"empirical_regime_{reg}"] = g["gene"].astype(str).tolist()
    outs = []
    for label, gg in groups.items():
        d = string_enrichment_group(gg, label, species)
        if not d.empty:
            outs.append(d)
        time.sleep(0.2)
    return pd.concat(outs, ignore_index=True) if outs else pd.DataFrame()


def collect_iteration_robustness(root: Path, network_df: pd.DataFrame) -> Tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    for p in root.rglob("iteration_convergence.tsv"):
        if p.parent.parent.name != "convergence":
            continue
        gene = p.parent.name.upper()
        d = read_tsv(p)
        if d.empty:
            continue
        d.insert(0, "gene", gene)
        rows.append(d)
    if not rows:
        return pd.DataFrame(), pd.DataFrame()
    long = pd.concat(rows, ignore_index=True)
    nf = network_df[[c for c in ["gene", "centrality_constraint_score", "redundancy_buffering_score", "bridge_constraint_score"] if c in network_df.columns]].copy()
    long = long.merge(nf, on="gene", how="left")
    tests = []
    # Final convergence metrics by gene.
    final_rows = []
    for gene, g in long.groupby("gene"):
        if "iteration" in g.columns:
            ii = pd.to_numeric(g["iteration"], errors="coerce")
            r = g.loc[ii.idxmax()] if ii.notna().any() else g.iloc[-1]
        else:
            r = g.iloc[-1]
        final_rows.append(r)
    f = pd.DataFrame(final_rows)
    for feat in ["centrality_constraint_score", "redundancy_buffering_score", "bridge_constraint_score"]:
        for metric in ["reliability_index_0_100", "loss_origin_jaccard_vs_previous", "primary_callable_fraction"]:
            if feat in f.columns and metric in f.columns:
                rr = spearman_row("ROBUST", "Iteration robustness vs network position",
                                  "diagnostic only; asks whether network position is associated with result stability",
                                  f, feat, metric, None, "final iteration per gene")
                rr["test"] = f"Spearman {feat} vs final {metric}"
                tests.append(rr)
    tdf = pd.DataFrame(tests)
    if not tdf.empty:
        tdf["q_value_BH"] = bh_fdr(pd.to_numeric(tdf["p_value"], errors="coerce"))
    return long, tdf


def candidate_model_fit_table(perf: pd.DataFrame, hypothesis: pd.DataFrame) -> pd.DataFrame:
    rows = []
    # Mechanistic candidate interpretations. Predictive models are linked to a biological family.
    mapping = {
        ("loss_susceptibility", "baseline_prevalence"): ("M0", "Random/unstructured loss", "No network-position dependence"),
        ("loss_susceptibility", "logistic_L2"): ("M4", "Combined network-constrained loss", "Multivariate centrality/redundancy/bridge effects"),
        ("loss_susceptibility", "logistic_elasticnet"): ("M4s", "Sparse combined network-constrained loss", "Regularized multivariate network effects"),
        ("loss_susceptibility", "random_forest"): ("M5", "Nonlinear network-pruning model", "Nonlinear interactions among network-position features"),
        ("loss_susceptibility", "hist_gradient_boosting"): ("M5b", "Nonlinear boosted network-pruning model", "Threshold and interaction effects"),
        ("loss_timing", "baseline_median"): ("T0", "Timing-independent baseline", "All genes share the same expected loss time"),
        ("loss_timing", "ridge"): ("T4", "Linear network-constrained timing", "Additive centrality/redundancy/bridge dependence"),
        ("loss_timing", "elastic_net"): ("T4s", "Sparse network-constrained timing", "Only a subset of network-position terms is retained"),
        ("loss_timing", "random_forest"): ("T5", "Nonlinear network-constrained timing", "Nonlinear thresholds and interactions"),
        ("loss_timing", "hist_gradient_boosting"): ("T5b", "Boosted nonlinear network-constrained timing", "Piecewise nonlinear effects"),
        ("loss_timing", "network_neighbor_diffusion"): ("T6", "Module-coordinated / diffusion timing", "A gene's loss time resembles loss times of interacting genes"),
    }
    for _, r in perf.iterrows():
        key = (str(r.get("task")), str(r.get("model")))
        mid, name, mech = mapping.get(key, ("", str(r.get("model")), "empirical predictive model"))
        rr = dict(r); rr.update({"candidate_model_id": mid, "candidate_model_name": name, "biological_prediction": mech})
        rows.append(rr)
    # Add single-hypothesis evidence as candidate models M1-M3.
    hmap = {
        "H1": ("M1", "Peripheral-loss model"),
        "H3": ("M2", "Redundancy-buffered loss model"),
        "H4": ("M3", "Bridge-protected loss model"),
        "H5": ("M6", "Co-loss / module-coordination model"),
    }
    for _, r in hypothesis.iterrows():
        hid = str(r.get("hypothesis_id"))
        if hid not in hmap:
            continue
        mid, name = hmap[hid]
        rows.append({"task": "hypothesis_test", "model": str(r.get("test")), "candidate_model_id": mid,
                     "candidate_model_name": name, "biological_prediction": str(r.get("prediction")),
                     "n": r.get("n"), "effect": r.get("effect"), "effect_metric": r.get("effect_metric"),
                     "p_value": r.get("p_value"), "q_value_BH": r.get("q_value_BH"),
                     "supports_prediction": r.get("supports_prediction")})
    return pd.DataFrame(rows)

def graph_summary_stats(G: nx.Graph) -> Dict[str, float]:
    if G.number_of_nodes() == 0:
        return {}
    deg = np.asarray([d for _, d in G.degree()], dtype=float)
    mean_deg = float(deg.mean()) if len(deg) else 0.0
    clustering = float(nx.average_clustering(G)) if G.number_of_nodes() > 1 else 0.0
    trans = float(nx.transitivity(G)) if G.number_of_nodes() > 2 else 0.0
    try:
        assort = float(nx.degree_assortativity_coefficient(G)) if G.number_of_edges() > 1 else np.nan
    except Exception:
        assort = np.nan
    if len(deg) and deg.sum() > 0:
        x = np.sort(deg); n = len(x); gini = float((2 * np.sum((np.arange(1, n + 1)) * x) / (n * np.sum(x))) - (n + 1) / n)
    else:
        gini = 0.0
    return {"mean_degree": mean_deg, "average_clustering": clustering, "transitivity": trans,
            "degree_assortativity": assort, "degree_gini": gini}


def generative_topology_fit(gene_df: pd.DataFrame, edges: pd.DataFrame, *, seed: int,
                            simulations: int = 40) -> pd.DataFrame:
    genes = set(gene_df[gene_df.get("network_mapped", False).astype(str).str.lower().isin(["true", "1"])]["gene"].astype(str)) if "network_mapped" in gene_df.columns else set(gene_df["gene"].astype(str))
    e = study_gene_edges(edges, genes)
    G = nx.Graph(); G.add_nodes_from(sorted(genes))
    for _, r in e.iterrows():
        G.add_edge(str(r.source), str(r.target))
    # Isolates are meaningful here because the analyzed gene set is selected independently of STRING connectivity.
    n, m = G.number_of_nodes(), G.number_of_edges()
    if n < 15 or m < 5:
        return pd.DataFrame()
    obs = graph_summary_stats(G); rng = np.random.default_rng(seed)
    models: Dict[str, Any] = {}
    models["Erdos_Renyi_Gnm"] = lambda s: nx.gnm_random_graph(n, m, seed=s)
    ba_m = max(1, min(n - 1, int(round(max(1.0, obs["mean_degree"]) / 2.0))))
    models["Preferential_attachment_BA"] = lambda s: nx.barabasi_albert_graph(n, ba_m, seed=s)

    # Fit duplication-divergence retention p coarsely to observed mean degree + clustering.
    best_p, best_score = 0.5, float("inf")
    for p in np.linspace(0.1, 0.95, 18):
        vals = []
        for j in range(5):
            try:
                H = nx.duplication_divergence_graph(n, float(p), seed=seed + j + int(p * 1000))
                s = graph_summary_stats(H)
                vals.append(abs(s["mean_degree"] - obs["mean_degree"]) / max(1, obs["mean_degree"]) +
                            abs(s["average_clustering"] - obs["average_clustering"]))
            except Exception:
                pass
        if vals and np.mean(vals) < best_score:
            best_score, best_p = float(np.mean(vals)), float(p)
    models[f"Duplication_divergence_p={best_p:.2f}"] = lambda s: nx.duplication_divergence_graph(n, best_p, seed=s)

    rows = []
    for name, fn in models.items():
        sims, deg_pool = [], []
        for j in range(simulations):
            try:
                H = fn(seed + 10000 + j)
                sims.append(graph_summary_stats(H)); deg_pool.extend([d for _, d in H.degree()])
            except Exception:
                continue
        if not sims:
            continue
        simdf = pd.DataFrame(sims)
        zvals = []
        row = {"model": name, "observed_nodes": n, "observed_edges": m, "simulation_replicates": len(sims)}
        for k, ov in obs.items():
            mu = pd.to_numeric(simdf[k], errors="coerce").mean(); sd = pd.to_numeric(simdf[k], errors="coerce").std(ddof=0)
            z = (ov - mu) / sd if finite(sd) and sd > 0 else np.nan
            row[f"observed_{k}"] = ov; row[f"sim_mean_{k}"] = mu; row[f"z_{k}"] = z
            if finite(z): zvals.append(z)
        obs_deg = [d for _, d in G.degree()]
        try:
            ks = stats.ks_2samp(obs_deg, deg_pool).statistic
        except Exception:
            ks = np.nan
        row["degree_distribution_KS"] = ks
        row["aggregate_topology_discrepancy"] = float(math.sqrt(np.mean(np.square(zvals)))) if zvals else np.nan
        row["interpretation"] = "Lower discrepancy and KS indicate a closer descriptive fit; this is a selected study-gene subgraph, not a genome-wide ancestral interactome."
        rows.append(row)
    return pd.DataFrame(rows).sort_values(["aggregate_topology_discrepancy", "degree_distribution_KS"], na_position="last")

# -----------------------------------------------------------------------------
# Figures, empirical model proposals, and HTML report
# -----------------------------------------------------------------------------

def build_new_model_proposals(equations: pd.DataFrame, perf: pd.DataFrame,
                              hypotheses: pd.DataFrame, regime_bic: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, r in equations.iterrows():
        outcome = str(r.get("outcome")); model = str(r.get("model")); eq = str(r.get("equation_standardized_features"))
        if outcome == "cetacean_loss_present":
            rows.append({
                "proposed_model": "Empirical Network-Constrained Loss Hazard (ENCL-H)",
                "type": "loss susceptibility / hazard proxy",
                "mathematical_form": "logit[P(loss)] or log-hazard = sparse weighted combination of standardized network-position features",
                "fitted_equation": eq,
                "construction_basis": model,
                "biological_interpretation": "Loss tolerance emerges from a combination of centrality constraint, local redundancy, and bridge/module position rather than any single centrality statistic.",
                "status": "DATA_DERIVED_CANDIDATE",
                "validation_required": "Independent genes not preselected for loss, ideally with lineage-aware loss opportunities and an ancestral/ortholog-transferred network.",
            })
        elif outcome == "earliest_cetacean_loss_age_ma":
            rows.append({
                "proposed_model": "Empirical Network-Constrained Loss Timing (ENCL-T)",
                "type": "continuous loss timing",
                "mathematical_form": "loss age (Ma) = intercept + sum beta_j*z(network feature_j)",
                "fitted_equation": eq,
                "construction_basis": model,
                "biological_interpretation": "Network position shifts the expected chronology of loss among genes that are actually lost.",
                "status": "DATA_DERIVED_CANDIDATE",
                "validation_required": "Cross-lineage validation and recomputation of network position using an ancestral or outgroup network.",
            })
    if not perf.empty:
        base = perf[(perf["task"] == "loss_timing") & (perf["model"] == "baseline_median")]
        diff = perf[(perf["task"] == "loss_timing") & (perf["model"] == "network_neighbor_diffusion")]
        if len(base) and len(diff) and finite(base.iloc[0].get("mae_ma", np.nan)) and finite(diff.iloc[0].get("mae_ma", np.nan)):
            improves = num(diff.iloc[0]["mae_ma"]) < num(base.iloc[0]["mae_ma"])
            rows.append({
                "proposed_model": "Neighbor-Coupled Loss Timing (NCLT)",
                "type": "network diffusion / module coordination",
                "mathematical_form": "T_i approximately weighted mean of T_j over interacting genes j, optionally combined with intrinsic network-position terms",
                "fitted_equation": "cross-validated weighted-neighbor predictor",
                "construction_basis": "network_neighbor_diffusion",
                "biological_interpretation": "Genes embedded in the same functional neighborhood may experience coordinated relaxation or pathway-level dispensability shifts.",
                "status": "SUPPORTED_AS_CANDIDATE" if improves else "NOT_BETTER_THAN_BASELINE",
                "validation_required": "Test against pathway-matched nulls and across independent aquatic mammal lineages.",
            })
    if not regime_bic.empty:
        sel = regime_bic[regime_bic["selected"].astype(str).str.lower().isin(["true", "1"])]
        k = integer(sel.iloc[0]["components"], 1) if len(sel) else 1
        rows.append({
            "proposed_model": "Mixture-of-Regimes Network Loss Model",
            "type": "latent evolutionary regimes",
            "mathematical_form": "genes arise from K latent regimes with different joint distributions of network position and loss timing",
            "fitted_equation": f"Gaussian-mixture regime count K={k}",
            "construction_basis": "BIC-selected Gaussian mixture",
            "biological_interpretation": "Different classes of genes may follow distinct loss rules, for example peripheral redundant genes versus pathway-core genes.",
            "status": "DATA_DERIVED_CANDIDATE" if k > 1 else "SINGLE_REGIME_PREFERRED",
            "validation_required": "Bootstrap regime stability and biological annotation of each regime in independent data.",
        })
    return pd.DataFrame(rows)


def save_figures(gene_df: pd.DataFrame, perf: pd.DataFrame, edges: pd.DataFrame,
                 outdir: Path, seed: int) -> Dict[str, str]:
    figs = ensure_dir(outdir / "figures"); made: Dict[str, str] = {}
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        logging.warning("matplotlib unavailable; skipping figures: %s", e)
        return made

    # Timing vs centrality.
    d = gene_df[["gene", "centrality_constraint_score", "earliest_cetacean_loss_age_ma", "reliability_index_0_100"]].copy()
    for c in ["centrality_constraint_score", "earliest_cetacean_loss_age_ma", "reliability_index_0_100"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=["centrality_constraint_score", "earliest_cetacean_loss_age_ma"])
    if len(d) >= 3:
        fig, ax = plt.subplots(figsize=(7.4, 5.2))
        sizes = 25 + 80 * (d["reliability_index_0_100"].fillna(50).clip(0, 100) / 100.0)
        ax.scatter(d["centrality_constraint_score"], d["earliest_cetacean_loss_age_ma"], s=sizes, alpha=0.75)
        if len(d) >= 4:
            x = d["centrality_constraint_score"].to_numpy(); y = d["earliest_cetacean_loss_age_ma"].to_numpy()
            coef = np.polyfit(x, y, 1); xx = np.linspace(np.min(x), np.max(x), 100)
            ax.plot(xx, coef[0] * xx + coef[1])
        ax.set_xlabel("Composite network centrality constraint score")
        ax.set_ylabel("Earliest inferred cetacean loss age (Ma)")
        ax.set_title("Gene loss timing versus network position")
        p = figs / "timing_vs_network_centrality.svg"; fig.tight_layout(); fig.savefig(p); plt.close(fig)
        made["timing_vs_network_centrality"] = str(p)

    if not perf.empty:
        r = perf[(perf["task"] == "loss_timing") & pd.to_numeric(perf.get("mae_ma", np.nan), errors="coerce").notna()].copy()
        if len(r):
            r = r.sort_values("mae_ma")
            fig, ax = plt.subplots(figsize=(8.0, max(3.5, 0.45 * len(r) + 1.5)))
            ax.barh(r["model"].astype(str), pd.to_numeric(r["mae_ma"], errors="coerce"))
            ax.set_xlabel("Cross-validated MAE (Ma), lower is better")
            ax.set_title("Loss-timing model comparison")
            p = figs / "timing_model_performance.svg"; fig.tight_layout(); fig.savefig(p); plt.close(fig)
            made["timing_model_performance"] = str(p)
        c = perf[(perf["task"] == "loss_susceptibility") & pd.to_numeric(perf.get("roc_auc", np.nan), errors="coerce").notna()].copy()
        if len(c):
            c = c.sort_values("roc_auc", ascending=False)
            fig, ax = plt.subplots(figsize=(8.0, max(3.5, 0.45 * len(c) + 1.5)))
            ax.barh(c["model"].astype(str), pd.to_numeric(c["roc_auc"], errors="coerce"))
            ax.axvline(0.5, linestyle="--", linewidth=1)
            ax.set_xlabel("Cross-validated ROC AUC")
            ax.set_title("Loss-susceptibility model comparison")
            p = figs / "loss_classifier_performance.svg"; fig.tight_layout(); fig.savefig(p); plt.close(fig)
            made["loss_classifier_performance"] = str(p)

    # Study-gene interaction network only.
    genes = set(gene_df["gene"].astype(str)); e = study_gene_edges(edges, genes)
    G = nx.Graph(); G.add_nodes_from(sorted(genes))
    for _, r in e.iterrows():
        G.add_edge(str(r.source), str(r.target), weight=num(r.score, 1.0))
    noniso = [n for n in G if G.degree(n) > 0]
    if len(noniso) >= 3 and G.subgraph(noniso).number_of_edges() >= 2:
        H = G.subgraph(noniso).copy(); pos = nx.spring_layout(H, seed=seed, weight="weight")
        gm = gene_df.set_index("gene")
        ages = np.array([num(gm.loc[n, "earliest_cetacean_loss_age_ma"]) if n in gm.index else np.nan for n in H], dtype=float)
        cent = np.array([num(gm.loc[n, "centrality_constraint_score"], 0.0) if n in gm.index else 0.0 for n in H], dtype=float)
        fig, ax = plt.subplots(figsize=(10, 8))
        nx.draw_networkx_edges(H, pos, ax=ax, alpha=0.25, width=0.8)
        # Matplotlib can map NaNs awkwardly; replace undated genes with minimum finite age.
        finite_age = ages[np.isfinite(ages)]; fill = float(finite_age.min()) if len(finite_age) else 0.0
        node_color = np.where(np.isfinite(ages), ages, fill)
        node_size = 80 + 140 * (cent - np.nanmin(cent) + 0.5) / (np.nanmax(cent) - np.nanmin(cent) + 1e-9)
        nodes = nx.draw_networkx_nodes(H, pos, ax=ax, node_color=node_color, node_size=node_size, cmap="viridis")
        nx.draw_networkx_labels(H, pos, ax=ax, font_size=6)
        if len(finite_age): fig.colorbar(nodes, ax=ax, label="Earliest loss age (Ma)")
        ax.set_title("Study-gene network: node size reflects centrality, color reflects loss age")
        ax.axis("off")
        p = figs / "study_gene_loss_network.svg"; fig.tight_layout(); fig.savefig(p); plt.close(fig)
        made["study_gene_loss_network"] = str(p)
    return made


def html_table(df: pd.DataFrame, max_rows: int = 100, columns: Optional[Sequence[str]] = None) -> str:
    if df is None or df.empty:
        return "<p><em>No rows available.</em></p>"
    d = df.copy()
    if columns:
        d = d[[c for c in columns if c in d.columns]]
    if len(d) > max_rows:
        d = d.head(max_rows)
        note = f"<p class='small'>Showing first {max_rows} of {len(df)} rows. Use the linked TSV for all rows.</p>"
    else:
        note = ""
    return note + d.to_html(index=False, escape=True, classes="dataframe", border=0, na_rep="")


def hypothesis_summary_table(h: pd.DataFrame) -> pd.DataFrame:
    if h.empty:
        return pd.DataFrame()
    rows = []
    for hid, g in h.groupby("hypothesis_id", sort=False):
        q = pd.to_numeric(g.get("q_value_BH", np.nan), errors="coerce")
        p = pd.to_numeric(g.get("p_value", np.nan), errors="coerce")
        best_idx = q.idxmin() if q.notna().any() else p.idxmin() if p.notna().any() else g.index[0]
        b = g.loc[best_idx]
        sig = finite(b.get("q_value_BH", np.nan)) and num(b.get("q_value_BH")) < 0.05
        support = str(b.get("supports_prediction", ""))
        if sig and support.lower() == "true": verdict = "SUPPORTED_AT_FDR_0.05"
        elif sig and support.lower() == "false": verdict = "SIGNIFICANT_OPPOSITE_DIRECTION"
        elif finite(b.get("p_value", np.nan)) and num(b.get("p_value")) < 0.05 and support.lower() == "true": verdict = "NOMINAL_SUPPORT"
        else: verdict = "NOT_CONCLUSIVE"
        rows.append({"hypothesis_id": hid, "hypothesis": b.get("hypothesis", ""), "verdict": verdict,
                     "best_test": b.get("test", ""), "effect": b.get("effect", np.nan),
                     "effect_metric": b.get("effect_metric", ""), "p_value": b.get("p_value", np.nan),
                     "q_value_BH": b.get("q_value_BH", np.nan), "tests_performed": len(g)})
    return pd.DataFrame(rows)


def write_report(outdir: Path, root: Path, gene_df: pd.DataFrame, event_df: pd.DataFrame,
                 network_meta: Dict[str, Any], hypotheses: pd.DataFrame, hsummary: pd.DataFrame,
                 perf: pd.DataFrame, candidate_fit: pd.DataFrame, equations: pd.DataFrame,
                 proposals: pd.DataFrame, regimes: pd.DataFrame, regime_centroids: pd.DataFrame,
                 regime_bic: pd.DataFrame, enrichment: pd.DataFrame, topology_fit: pd.DataFrame,
                 iteration_tests: pd.DataFrame, figures: Dict[str, str], args) -> Path:
    report = outdir / "gene_network_evolution_report.html"
    n = len(gene_df); mapped = int(gene_df.get("network_mapped", gene_df.get("string_mapped", pd.Series(False, index=gene_df.index))).astype(str).str.lower().isin(["true", "1"]).sum()) if n else 0
    losses = int(pd.to_numeric(gene_df.get("cetacean_loss_present", 0), errors="coerce").fillna(0).sum()) if n else 0
    dated = int(pd.to_numeric(gene_df.get("earliest_cetacean_loss_age_ma", np.nan), errors="coerce").notna().sum()) if n else 0
    medrel = pd.to_numeric(gene_df.get("reliability_index_0_100", np.nan), errors="coerce").median() if n else np.nan
    ascertain = losses / n >= 0.65 if n else False

    def fig_embed(key: str) -> str:
        p = Path(figures[key]) if key in figures else None
        if p and p.exists():
            try: return p.read_text()
            except Exception: return f"<p><a href='{html.escape(relpath(p, outdir))}'>Open figure</a></p>"
        return "<p><em>Figure not available.</em></p>"

    best_reg = pd.DataFrame()
    if not perf.empty:
        rr = perf[(perf["task"] == "loss_timing") & pd.to_numeric(perf.get("mae_ma", np.nan), errors="coerce").notna()]
        if len(rr): best_reg = rr.sort_values("mae_ma").head(1)
    best_cls = pd.DataFrame()
    if not perf.empty:
        cc = perf[(perf["task"] == "loss_susceptibility") & pd.to_numeric(perf.get("roc_auc", np.nan), errors="coerce").notna()]
        if len(cc): best_cls = cc.sort_values("roc_auc", ascending=False).head(1)

    css = """
    body{font-family:system-ui,Arial,sans-serif;max-width:1500px;margin:24px auto;padding:0 18px;line-height:1.45;color:#222}
    h1,h2,h3{line-height:1.18}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:10px;margin:16px 0}
    .card{border:1px solid #ddd;border-radius:10px;padding:14px;background:#fff}.metric{font-size:1.65rem;font-weight:700}.small{font-size:.88rem;color:#555}
    .warn{border-left:5px solid #b66;padding:10px 14px;background:#fff7f2}.good{border-left:5px solid #5a8;padding:10px 14px;background:#f4fbf7}
    table{border-collapse:collapse;width:100%;font-size:12.5px}th,td{border:1px solid #ddd;padding:5px 7px;vertical-align:top}th{background:#f2f2f2;position:sticky;top:0}
    .scroll{overflow:auto;max-height:620px;border:1px solid #eee}.toc a{margin-right:12px}code{background:#f4f4f4;padding:2px 4px;border-radius:4px}svg{max-width:100%;height:auto}
    """
    b = ["<!doctype html><html><head><meta charset='utf-8'><title>Gene network evolution analysis</title>", f"<style>{css}</style></head><body>"]
    b.append("<h1>Gene network evolution and gene-loss timing analysis</h1>")
    b.append(f"<p class='small'>Generated by gene_network_evolution_models.py v{VERSION}. Input root: <code>{html.escape(str(root))}</code>.</p>")
    b.append("<div class='toc'><a href='#overview'>Overview</a><a href='#hypotheses'>Hypotheses</a><a href='#models'>Model comparison</a><a href='#newmodels'>Data-derived models</a><a href='#network'>Network position</a><a href='#regimes'>Regimes</a><a href='#topology'>Generative topology</a><a href='#robustness'>Robustness</a><a href='#methods'>Methods</a></div>")
    b.append("<section id='overview'><h2>1. Executive overview</h2><div class='cards'>")
    for label, value, sub in [
        ("Genes analyzed", n, "unique final gene-loss results"), ("Network mapped", f"{mapped}/{n}", "study genes represented in network"),
        ("Cetacean loss genes", losses, "at least one inferred cetacean loss branch"), ("Dated loss genes", dated, "Meredith estimate or phylogenetic bracket midpoint"),
        ("Median reliability", f"{medrel:.1f}/100" if finite(medrel) else "NA", "upstream evidence/timing reliability"),
        ("STRING threshold", network_meta.get("required_score", "custom"), "combined confidence score")]:
        b.append(f"<div class='card'><div class='metric'>{html.escape(str(value))}</div><b>{html.escape(label)}</b><div class='small'>{html.escape(sub)}</div></div>")
    b.append("</div>")
    if ascertain:
        b.append("<div class='warn'><b>Ascertainment warning.</b> A large fraction of the analyzed genes have inferred losses. If this folder was assembled from genes already suspected to be lost, loss-vs-no-loss logistic or Cox models are not genome-wide estimates of loss probability. Timing-among-loss, network autocorrelation, module, permutation, and cross-validated timing analyses remain informative, but susceptibility results require an unbiased comparison set for strong biological claims.</div>")
    if len(best_reg):
        r = best_reg.iloc[0]; b.append(f"<p><b>Best cross-validated timing model:</b> {html.escape(str(r.model))}, MAE {num(r.get('mae_ma')):.2f} Ma, Spearman {num(r.get('spearman_predicted_vs_observed')):.3f}.</p>")
    if len(best_cls):
        r = best_cls.iloc[0]; b.append(f"<p><b>Best cross-validated susceptibility model:</b> {html.escape(str(r.model))}, ROC AUC {num(r.get('roc_auc')):.3f}. Interpret this only in light of the ascertainment warning above.</p>")
    b.append("</section>")

    b.append("<section id='hypotheses'><h2>2. Explicit biological hypothesis tests</h2>")
    b.append("<p>The tests distinguish loss susceptibility from timing conditional on loss. Larger age in Ma means an earlier evolutionary loss. P-values across the full hypothesis table are corrected by Benjamini-Hochberg FDR.</p>")
    b.append("<h3>Summary</h3><div class='scroll'>" + html_table(hsummary, 100) + "</div><p><a href='tables/hypothesis_summary.tsv'>Download hypothesis_summary.tsv</a></p>")
    b.append("<h3>All tests</h3><div class='scroll'>" + html_table(hypotheses, 300) + "</div><p><a href='tables/hypothesis_tests.tsv'>Download hypothesis_tests.tsv</a></p></section>")

    b.append("<section id='models'><h2>3. Existing and candidate network-evolution model fit</h2>")
    b.append("<p>Model fit is evaluated out of sample whenever possible. Loss susceptibility is evaluated with ROC AUC, average precision, and balanced accuracy. Loss timing is evaluated with MAE, R², and rank correlation. The neighbor-diffusion model is mechanistically distinct: it predicts a gene from the observed timing of interacting training genes.</p>")
    b.append("<div class='scroll'>" + html_table(candidate_fit, 200) + "</div><p><a href='tables/candidate_evolution_model_fit.tsv'>Download candidate_evolution_model_fit.tsv</a></p>")
    if "timing_model_performance" in figures: b.append(fig_embed("timing_model_performance"))
    if "loss_classifier_performance" in figures: b.append(fig_embed("loss_classifier_performance"))
    b.append("<h3>Cross-validated model metrics</h3><div class='scroll'>" + html_table(perf, 100) + "</div><p><a href='tables/model_performance.tsv'>Download model_performance.tsv</a></p></section>")

    b.append("<section id='newmodels'><h2>4. Data-derived gene-network evolution models</h2>")
    b.append("<p>These are empirical hypotheses generated from the data, not established evolutionary laws. The standardized equations show which network features the fitted models retain and provide directly testable predictions for independent genes and other mammalian transitions.</p>")
    b.append("<div class='scroll'>" + html_table(proposals, 100) + "</div><p><a href='tables/new_model_proposals.tsv'>Download new_model_proposals.tsv</a></p>")
    b.append("<h3>Fitted standardized equations</h3><div class='scroll'>" + html_table(equations, 100) + "</div><p><a href='tables/empirical_model_equations.tsv'>Download empirical_model_equations.tsv</a></p></section>")

    b.append("<section id='network'><h2>5. Gene position in the network</h2>")
    b.append("<p>Exact full-network degree/strength are derived from the thresholded human STRING network. Betweenness, PageRank, eigenvector centrality, module participation, within-module degree, and structural redundancy are calculated on a bounded context graph containing the analyzed genes and their strongest neighbors. This design keeps memory use practical while retaining exact study-gene degree against the full STRING file.</p>")
    if "timing_vs_network_centrality" in figures: b.append(fig_embed("timing_vs_network_centrality"))
    if "study_gene_loss_network" in figures: b.append(fig_embed("study_gene_loss_network"))
    b.append("<div class='scroll'>" + html_table(gene_df, 150, ["gene","analysis_status","earliest_cetacean_loss_age_ma","cetacean_loss_origin_count","reliability_index_0_100","degree_full","degree_percentile_full","context_betweenness","context_pagerank","context_clustering","context_kcore","participation_coefficient","topological_redundancy","centrality_constraint_score","redundancy_buffering_score","bridge_constraint_score","network_position_class","community_id"]) + "</div><p><a href='tables/gene_network_features.tsv'>Download gene_network_features.tsv</a></p></section>")

    b.append("<section id='regimes'><h2>6. Empirical evolutionary regimes and functional interpretation</h2>")
    b.append("<p>A Gaussian mixture model is fitted to multivariate network position plus loss timing. BIC chooses the number of regimes. Regimes are descriptive clusters that can motivate new mechanistic hypotheses, not proof of discrete biological classes.</p>")
    b.append("<h3>Regime centroids</h3><div class='scroll'>" + html_table(regime_centroids, 50) + "</div><p><a href='tables/empirical_regime_centroids.tsv'>Download centroids</a></p>")
    b.append("<h3>BIC model selection</h3><div class='scroll'>" + html_table(regime_bic, 20) + "</div>")
    if not enrichment.empty:
        b.append("<h3>STRING functional enrichment of early/late/network/regime groups</h3><div class='scroll'>" + html_table(enrichment, 200) + "</div><p><a href='tables/functional_enrichment.tsv'>Download functional_enrichment.tsv</a></p>")
    b.append("</section>")

    b.append("<section id='topology'><h2>7. Classical generative network-model diagnostic</h2>")
    b.append("<p>Erdős-Rényi, preferential-attachment, and duplication-divergence graphs are simulated at the size of the study-gene induced network. Lower aggregate discrepancy and degree-distribution KS indicate a closer descriptive fit. This is deliberately labeled a topology diagnostic because the selected gene set is not the complete ancestral interactome.</p>")
    b.append("<div class='scroll'>" + html_table(topology_fit, 50) + "</div><p><a href='tables/generative_topology_model_fit.tsv'>Download generative_topology_model_fit.tsv</a></p></section>")

    b.append("<section id='robustness'><h2>8. Iteration and evidence robustness</h2>")
    if iteration_tests.empty:
        b.append("<p>No iterative convergence tables were detected, so cross-iteration robustness tests are unavailable. Final-result reliability is still included in weighted analyses.</p>")
    else:
        b.append("<p>These tests ask whether result stability itself is associated with network position. They are methodological diagnostics and are not treated as primary biological hypotheses.</p><div class='scroll'>" + html_table(iteration_tests, 100) + "</div><p><a href='tables/iteration_network_robustness_tests.tsv'>Download robustness tests</a></p>")
    b.append("<p>Event-level loss origins and timing are retained separately in <a href='tables/loss_event_network_dataset.tsv'>loss_event_network_dataset.tsv</a>; genes with multiple independent losses are never silently collapsed to a single stem event. The gene-level timing outcome uses the earliest dated cetacean loss only for cross-gene modeling.</p></section>")

    b.append("<section id='methods'><h2>9. Methods, assumptions, and interpretation limits</h2>")
    b.append(f"<p><b>Network source.</b> {html.escape(json.dumps(network_meta, default=str))}</p>")
    b.append("<p><b>Human network as ancestral proxy.</b> The default network is human STRING because the input symbols and functional annotations are generally human ortholog names and human has broad interaction coverage. Present-day human network position is therefore a proxy for ancestral mammalian network position. Strong evolutionary claims should be repeated with an outgroup/ancestral network or orthology-transferred interactions.</p>")
    b.append("<p><b>Timing.</b> Canonical Meredith ages are preferred. When a reconstructed loss branch lacks a valid canonical estimate but has absolute older/younger node ages, the branch midpoint is retained as a lower-confidence timing proxy and clearly identified in the event-level table.</p>")
    b.append("<p><b>Reliability.</b> Iterative-sampler reliability is used when present. Otherwise the script derives a transparent heuristic from callability, timing validity, and event corroboration. Reliability is an evidence-weighting diagnostic, not a posterior probability.</p>")
    b.append("<p><b>Classical model context.</b> Duplication-divergence models are established descriptions of PPI network growth, while centrality, redundancy, and modular position can be interpreted as constraints on node loss. The analysis here asks whether the observed gene-loss chronology is compatible with such network-position predictions rather than assuming any one model is true.</p>")
    b.append("<h3>Key literature / data resources</h3><ul>")
    refs = [
        ("STRING v12.0 API and downloads", "https://string-db.org/help/api/"),
        ("Ispolatov, Krapivsky & Yuryev 2005, duplication-divergence PPI model", "https://doi.org/10.1103/PhysRevE.71.061911"),
        ("Evlampiev & Isambert 2008, general duplication-divergence model", "https://doi.org/10.1073/pnas.0804119105"),
        ("Position Matters: network centrality and protein evolutionary rate", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5570066/"),
        ("Age-dependent tests of PPI network evolution models", "https://doi.org/10.1371/journal.pcbi.1000232"),
    ]
    for title, url in refs: b.append(f"<li><a href='{html.escape(url)}'>{html.escape(title)}</a></li>")
    b.append("</ul><h3>Output index</h3><ul>")
    for fn in ["gene_loss_dataset.tsv","loss_event_network_dataset.tsv","gene_network_features.tsv","hypothesis_tests.tsv","hypothesis_summary.tsv","model_performance.tsv","model_predictions.tsv","candidate_evolution_model_fit.tsv","empirical_model_coefficients.tsv","empirical_model_equations.tsv","new_model_proposals.tsv","empirical_regime_assignments.tsv","functional_enrichment.tsv","generative_topology_model_fit.tsv","iteration_convergence_long.tsv"]:
        b.append(f"<li><a href='tables/{fn}'>{fn}</a></li>")
    b.append("</ul></section></body></html>")
    report.write_text("".join(b), encoding="utf-8")
    return report

# -----------------------------------------------------------------------------
# CLI
# -----------------------------------------------------------------------------

def build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Test gene-network evolution hypotheses using multi-gene cetacean loss timing results.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("results_root", type=Path, help="Folder containing v3.2 direct and/or iterative per-gene results")
    p.add_argument("--out", type=Path, default=None, help="Output folder; default RESULTS_ROOT/network_evolution_analysis")
    p.add_argument("--network-tsv", type=Path, default=None, help="Custom edge list instead of STRING; first two columns are nodes, optional score/weight column")
    p.add_argument("--network-cache", type=Path, default=Path.home() / ".cache" / "cetacean_gene_network_evolution" / "string_v12",
                   help="Persistent STRING cache; human network is downloaded once and reused")
    p.add_argument("--species", type=int, default=STRING_SPECIES, help="STRING species TaxID; human is recommended for the default gene symbols")
    p.add_argument("--string-score", type=int, default=DEFAULT_STRING_SCORE, help="Minimum STRING combined score, 0..1000")
    p.add_argument("--context-neighbors", type=int, default=250, help="Strongest STRING neighbors retained per study gene for context centrality")
    p.add_argument("--betweenness-samples", type=int, default=300, help="Approximation sample size for context betweenness; exact if context graph is smaller")
    p.add_argument("--permutations", type=int, default=1000, help="Permutations for network/hypothesis null tests")
    p.add_argument("--model-permutations", type=int, default=200, help="Label permutations for best predictive model significance")
    p.add_argument("--topology-simulations", type=int, default=40, help="Replicates per classical generative topology model")
    p.add_argument("--skip-enrichment", action="store_true", help="Do not call STRING functional enrichment API")
    p.add_argument("--seed", type=int, default=17)
    p.add_argument("--verbose", action="store_true")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_arg_parser().parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    root = args.results_root.resolve()
    if not root.exists():
        raise SystemExit(f"Results root does not exist: {root}")
    out = (args.out.resolve() if args.out else root / "network_evolution_analysis")
    tables = ensure_dir(out / "tables")
    ensure_dir(out / "figures")

    logging.info("Gene-network evolution analysis v%s", VERSION)
    logging.info("Discovering gene-loss results under %s", root)
    locs = discover_gene_result_dirs(root)
    if not locs:
        raise SystemExit("No v3.2 gene result folders were found. Expected tables/gene_loss_origin_branches.tsv or species-state tables under per-gene folders.")
    selected, audit = choose_final_results(locs)
    write_tsv(audit, tables / "result_discovery_audit.tsv")
    logging.info("Found %d candidate result directories; selected %d final gene results", len(locs), len(selected))

    gene_loss, loss_events = build_gene_loss_dataset(root, selected)
    if gene_loss.empty:
        raise SystemExit("No gene-level data could be extracted from the discovered results")
    write_tsv(gene_loss, tables / "gene_loss_dataset.tsv")
    write_tsv(loss_events, tables / "loss_event_dataset.tsv")
    genes = gene_loss["gene"].dropna().astype(str).str.upper().drop_duplicates().tolist()
    logging.info("Extracted %d genes and %d cetacean loss-origin records", len(genes), len(loss_events))

    # Network layer.
    if args.network_tsv:
        metrics, edges, communities, network_meta = load_custom_network(
            args.network_tsv.resolve(), genes, score_threshold=(args.string_score / 1000.0),
            seed=args.seed, betweenness_samples=args.betweenness_samples)
    else:
        metrics, edges, communities, network_meta = build_string_network_metrics(
            genes, args.network_cache.expanduser().resolve(), species=args.species,
            score_threshold=args.string_score, context_neighbors=args.context_neighbors,
            seed=args.seed, betweenness_samples=args.betweenness_samples)
    write_tsv(metrics, tables / "network_metrics.tsv")
    write_tsv(edges, tables / "network_context_edges.tsv")
    write_tsv(communities, tables / "network_communities.tsv")
    json_dump(network_meta, out / "network_metadata.json")

    gene_df = gene_loss.merge(metrics, on="gene", how="left")
    gene_df = add_composite_network_features(gene_df)
    write_tsv(gene_df, tables / "gene_network_features.tsv")
    if not loss_events.empty:
        evnet = loss_events.merge(gene_df[[c for c in gene_df.columns if c not in loss_events.columns or c == "gene"]], on="gene", how="left")
    else:
        evnet = pd.DataFrame()
    write_tsv(evnet, tables / "loss_event_network_dataset.tsv")

    logging.info("Running explicit hypothesis and network-permutation tests")
    hypotheses = run_hypothesis_tests(gene_df, edges, permutations=max(0, args.permutations), seed=args.seed)
    hsummary = hypothesis_summary_table(hypotheses)
    write_tsv(hypotheses, tables / "hypothesis_tests.tsv")
    write_tsv(hsummary, tables / "hypothesis_summary.tsv")

    logging.info("Running cross-validated predictive and data-derived models")
    perf, predictions, coefficients, importances = evaluate_models(
        gene_df, edges, seed=args.seed, model_permutations=max(0, args.model_permutations))
    equations = empirical_equations(coefficients)
    write_tsv(perf, tables / "model_performance.tsv")
    write_tsv(predictions, tables / "model_predictions.tsv")
    write_tsv(coefficients, tables / "empirical_model_coefficients.tsv")
    write_tsv(importances, tables / "model_feature_importances.tsv")
    write_tsv(equations, tables / "empirical_model_equations.tsv")

    logging.info("Discovering empirical network-loss regimes")
    regimes, regime_centroids, regime_bic = discover_empirical_regimes(gene_df, args.seed)
    write_tsv(regimes, tables / "empirical_regime_assignments.tsv")
    write_tsv(regime_centroids, tables / "empirical_regime_centroids.tsv")
    write_tsv(regime_bic, tables / "empirical_regime_model_selection.tsv")

    if not args.skip_enrichment:
        logging.info("Running STRING functional enrichment for interpretable gene groups")
        enrichment = run_functional_enrichment(gene_df, regimes, args.species)
    else:
        enrichment = pd.DataFrame()
    write_tsv(enrichment, tables / "functional_enrichment.tsv")

    logging.info("Comparing classical generative network topologies")
    topology_fit = generative_topology_fit(gene_df, edges, seed=args.seed, simulations=max(5, args.topology_simulations))
    write_tsv(topology_fit, tables / "generative_topology_model_fit.tsv")

    iteration_long, iteration_tests = collect_iteration_robustness(root, gene_df)
    write_tsv(iteration_long, tables / "iteration_convergence_long.tsv")
    write_tsv(iteration_tests, tables / "iteration_network_robustness_tests.tsv")

    candidate_fit = candidate_model_fit_table(perf, hypotheses)
    write_tsv(candidate_fit, tables / "candidate_evolution_model_fit.tsv")
    proposals = build_new_model_proposals(equations, perf, hypotheses, regime_bic)
    write_tsv(proposals, tables / "new_model_proposals.tsv")

    figures = save_figures(gene_df, perf, edges, out, args.seed)
    report = write_report(out, root, gene_df, evnet, network_meta, hypotheses, hsummary,
                          perf, candidate_fit, equations, proposals, regimes, regime_centroids,
                          regime_bic, enrichment, topology_fit, iteration_tests, figures, args)

    summary = {
        "version": VERSION, "results_root": str(root), "outdir": str(out),
        "genes": len(gene_df), "loss_events": len(loss_events),
        "genes_with_cetacean_loss": int(pd.to_numeric(gene_df.get("cetacean_loss_present", 0), errors="coerce").fillna(0).sum()),
        "network_meta": network_meta, "report": str(report),
        "hypothesis_tests": len(hypotheses), "predictive_models": len(perf),
        "empirical_regimes": int(regimes["empirical_regime"].nunique()) if not regimes.empty else 0,
    }
    json_dump(summary, out / "analysis_summary.json")
    logging.info("Completed. Comprehensive report: %s", report)
    print(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
