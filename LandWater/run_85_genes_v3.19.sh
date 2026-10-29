#!/usr/bin/env bash
set -Eeuo pipefail

# Batch runner for the 85 cetacean stem-loss genes using pipeline v3.19.
# Default behavior is a genuinely fresh batch:
#   1) clear the shared cetacean_gene_loss cache ONCE at batch start
#   2) remove each gene's previous output directory before rerunning it
#   3) run all 85 genes sequentially
#   4) keep per-gene logs + a batch status table
#
# To preserve old per-gene result directories, launch with:
#   FRESH_RESULTS=0 ./run_85_genes_v3.19.sh
#
# To preserve the existing shared cache, launch with:
#   CLEAR_CACHE=0 ./run_85_genes_v3.19.sh

PROJECT_DIR="${PROJECT_DIR:-/media/disk3/Dissertation/Divya_Kirti_Project/LandWater}"
PIPELINE="${PIPELINE:-$PROJECT_DIR/cetacean_gene_loss_pipeline_v3.18.0.py}"
GENE_LIST="${GENE_LIST:-$PROJECT_DIR/cetacean_gene_loss_canonical.tsv}"
OUT_ROOT="${OUT_ROOT:-$PROJECT_DIR/cetacean_gene_loss_results}"
CACHE_ROOT="${CACHE_ROOT:-$HOME/.cache/cetacean_gene_loss}"
CESAR2_EXE="${CESAR2_EXE:-$PROJECT_DIR/CESAR2.0/cesar}"
CONDA_ENV="${CONDA_ENV:-gene_pipeline}"
CLEAR_CACHE="${CLEAR_CACHE:-1}"
FRESH_RESULTS="${FRESH_RESULTS:-1}"

# The pipeline defaults are retained unless overridden here.
BLAST_THREADS="${BLAST_THREADS:-4}"
REPEAT_THREADS="${REPEAT_THREADS:-2}"
UNKNOWN_RESCUE_ASSEMBLIES="${UNKNOWN_RESCUE_ASSEMBLIES:-2}"
MIN_FREE_SPACE_GB="${MIN_FREE_SPACE_GB:-8}"

RUN_STAMP="$(date '+%Y%m%d_%H%M%S')"
LOG_ROOT="$PROJECT_DIR/_batch_logs/v3.19_${RUN_STAMP}"
SUMMARY_TSV="$LOG_ROOT/batch_status.tsv"
FAILED_TXT="$LOG_ROOT/failed_genes.txt"
COMPLETED_TXT="$LOG_ROOT/completed_genes.txt"

mkdir -p "$LOG_ROOT" "$OUT_ROOT"
: > "$FAILED_TXT"
: > "$COMPLETED_TXT"
printf 'gene\tstatus\texit_code\tstart_time\tend_time\telapsed_seconds\tlog_file\n' > "$SUMMARY_TSV"

# Activate the requested conda environment when conda is available.
if [[ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]]; then
    # shellcheck disable=SC1091
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV"
elif command -v conda >/dev/null 2>&1; then
    eval "$(conda shell.bash hook)"
    conda activate "$CONDA_ENV"
else
    echo "WARNING: conda was not found; using the currently active Python environment." >&2
fi

# Basic checks before deleting anything.
[[ -f "$PIPELINE" ]] || { echo "ERROR: pipeline not found: $PIPELINE" >&2; exit 2; }
[[ -f "$GENE_LIST" ]] || { echo "ERROR: gene list not found: $GENE_LIST" >&2; exit 2; }
[[ -x "$CESAR2_EXE" ]] || { echo "ERROR: CESAR2 executable not found/executable: $CESAR2_EXE" >&2; exit 2; }
command -v python >/dev/null 2>&1 || { echo "ERROR: python not found" >&2; exit 2; }

# Verify key Python imports used by v3.19. SpliceAI is allowed to be unavailable because
# v3.19 is fail-soft for that layer, but report it clearly before launching 85 jobs.
python - <<'PY'
import sys
print("Python:", sys.executable)
try:
    import spliceai
    print("SpliceAI: available")
except Exception as e:
    print("WARNING: SpliceAI unavailable; v3.19 will continue without splice rescue:", repr(e))
PY

# Read the 85-gene canonical TSV robustly. A recognized gene-symbol header is preferred;
# otherwise the first non-empty column is used. Historical aliases are normalized.
mapfile -t GENES < <(python - "$GENE_LIST" <<'PY'
import csv, sys
from pathlib import Path

path = Path(sys.argv[1])
rows = []
with path.open(newline='', encoding='utf-8-sig') as fh:
    sample = fh.read(8192)
    fh.seek(0)
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters='\t,;')
    except csv.Error:
        dialect = csv.excel_tab
    reader = csv.reader(fh, dialect)
    rows = [r for r in reader if r and any(str(x).strip() for x in r)]

if not rows:
    raise SystemExit("Gene list is empty")

header = [str(x).strip().lower() for x in rows[0]]
preferred = [
    'canonical_gene', 'canonical gene', 'gene', 'gene_symbol', 'gene symbol',
    'symbol', 'gene_name', 'gene name'
]
idx = next((header.index(h) for h in preferred if h in header), None)
start = 1 if idx is not None else 0
if idx is None:
    idx = 0

aliases = {
    'C10ORF82': 'SPMIP5',
    'FAM71F2': 'GARIN1A',
    'GPR128': 'ADGRG7',
}

genes = []
seen = set()
for row in rows[start:]:
    if idx >= len(row):
        continue
    g = str(row[idx]).strip()
    if not g or g.startswith('#'):
        continue
    g = aliases.get(g.upper(), g.upper())
    if g not in seen:
        seen.add(g)
        genes.append(g)

if len(genes) != 85:
    raise SystemExit(f"Expected exactly 85 unique canonical genes, found {len(genes)} in {path}")

for g in genes:
    print(g)
PY
)

if [[ "${#GENES[@]}" -ne 85 ]]; then
    echo "ERROR: expected 85 genes but parsed ${#GENES[@]}" >&2
    exit 2
fi

echo "Validated ${#GENES[@]} genes from: $GENE_LIST"
echo "Pipeline: $PIPELINE"
echo "Output root: $OUT_ROOT"
echo "Cache root: $CACHE_ROOT"
echo "Batch logs: $LOG_ROOT"

# Clear the shared cache ONCE. The first gene will rebuild/freeze the shared panel and genome
# cache; subsequent genes reuse it, which avoids downloading the same assemblies 85 times.
if [[ "$CLEAR_CACHE" == "1" ]]; then
    echo "Clearing shared cache: $CACHE_ROOT"
    rm -rf -- "$CACHE_ROOT"
    mkdir -p "$CACHE_ROOT"
else
    echo "Keeping existing shared cache: $CACHE_ROOT"
fi

batch_start_epoch="$(date +%s)"

for i in "${!GENES[@]}"; do
    gene="${GENES[$i]}"
    n=$((i + 1))
    gene_log="$LOG_ROOT/${n}_of_85_${gene}.log"
    start_iso="$(date --iso-8601=seconds)"
    start_epoch="$(date +%s)"

    echo
    echo "======================================================================"
    echo "[$n/85] START $gene | $start_iso"
    echo "======================================================================"

    # Fresh v3.19 rerun: remove only this gene's old output, never the batch-wide output root.
    if [[ "$FRESH_RESULTS" == "1" && -d "$OUT_ROOT/$gene" ]]; then
        echo "Removing previous gene output: $OUT_ROOT/$gene"
        rm -rf -- "$OUT_ROOT/$gene"
    fi

    set +e
    python -u "$PIPELINE" "$gene" \
        --out-root "$OUT_ROOT" \
        --cache-root "$CACHE_ROOT" \
        --cesar2-exe "$CESAR2_EXE" \
        --blast-threads "$BLAST_THREADS" \
        --repeat-threads "$REPEAT_THREADS" \
        --unknown-rescue-assemblies "$UNKNOWN_RESCUE_ASSEMBLIES" \
        --min-free-space-gb "$MIN_FREE_SPACE_GB" \
        --no-resume \
        2>&1 | tee "$gene_log"
    rc=${PIPESTATUS[0]}
    set -e

    end_iso="$(date --iso-8601=seconds)"
    end_epoch="$(date +%s)"
    elapsed=$((end_epoch - start_epoch))

    if [[ "$rc" -eq 0 ]]; then
        status="SUCCESS"
        echo "$gene" >> "$COMPLETED_TXT"
    else
        status="FAILED"
        echo "$gene" >> "$FAILED_TXT"
    fi

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$gene" "$status" "$rc" "$start_iso" "$end_iso" "$elapsed" "$gene_log" \
        >> "$SUMMARY_TSV"

    echo "[$n/85] $status $gene | exit=$rc | ${elapsed}s"
    echo "Log: $gene_log"
done

batch_end_epoch="$(date +%s)"
batch_elapsed=$((batch_end_epoch - batch_start_epoch))
success_n="$(wc -l < "$COMPLETED_TXT" | tr -d ' ')"
failed_n="$(wc -l < "$FAILED_TXT" | tr -d ' ')"

echo
echo "======================================================================"
echo "BATCH COMPLETE"
echo "Success: $success_n / 85"
echo "Failed : $failed_n / 85"
echo "Elapsed: $batch_elapsed seconds"
echo "Summary: $SUMMARY_TSV"
echo "Completed genes: $COMPLETED_TXT"
echo "Failed genes   : $FAILED_TXT"
echo "======================================================================"

# Return nonzero if any gene failed, while still allowing the full batch to finish.
if [[ "$failed_n" -gt 0 ]]; then
    exit 1
fi
