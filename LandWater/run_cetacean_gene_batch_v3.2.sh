#!/usr/bin/env bash
set -uo pipefail

SCRIPT="${SCRIPT:-$(pwd)/cetacean_gene_loss_pipeline_v3.10.0.py}"
GENE_TSV="${GENE_TSV:-$(pwd)/cetacean_gene_loss_canonical.tsv}"
OUT_ROOT="${OUT_ROOT:-$(pwd)/cetacean_gene_loss_results}"
CACHE_ROOT="${CACHE_ROOT:-$HOME/.cache/cetacean_gene_loss}"
PYTHON="${PYTHON:-python}"
BLAST_THREADS="${BLAST_THREADS:-8}"
REPEAT_THREADS="${REPEAT_THREADS:-4}"
LOG_ROOT="${LOG_ROOT:-$OUT_ROOT/_batch_logs}"
STATUS_TSV="$LOG_ROOT/batch_status.tsv"

mkdir -p "$OUT_ROOT" "$CACHE_ROOT" "$LOG_ROOT"

for exe in "$PYTHON" datasets blastn codeml; do
  if ! command -v "$exe" >/dev/null 2>&1; then
    echo "ERROR: required executable not found on PATH: $exe" >&2
    exit 2
  fi
done
[[ -f "$SCRIPT" ]] || { echo "ERROR: script not found: $SCRIPT" >&2; exit 2; }
[[ -f "$GENE_TSV" ]] || { echo "ERROR: gene table not found: $GENE_TSV" >&2; exit 2; }

printf 'raw_name\trequested_symbol\tstatus\texit_code\tlog\n' > "$STATUS_TSV"

first_gene=$(awk -F '\t' 'NR==2{print $2}' "$GENE_TSV")
echo "[panel] freezing/checking one shared panel with $first_gene"
"$PYTHON" "$SCRIPT" "$first_gene" \
  --panel-only --refresh-panel \
  --out-root "$OUT_ROOT" --cache-root "$CACHE_ROOT" \
  --blast-threads "$BLAST_THREADS" --repeat-threads "$REPEAT_THREADS" \
  2>&1 | tee "$LOG_ROOT/panel_preflight.log"
panel_rc=${PIPESTATUS[0]}
if [[ $panel_rc -ne 0 ]]; then
  echo "ERROR: panel preflight failed; batch not started. See $LOG_ROOT/panel_preflight.log" >&2
  exit "$panel_rc"
fi

run_one () {
  local raw="$1" symbol="$2" tag="$3"
  local log="$LOG_ROOT/${tag}.log"
  echo "[$tag] running $raw as NCBI symbol $symbol"
  "$PYTHON" "$SCRIPT" "$symbol" \
    --out-root "$OUT_ROOT" --cache-root "$CACHE_ROOT" \
    --resume --blast-threads "$BLAST_THREADS" --repeat-threads "$REPEAT_THREADS" \
    2>&1 | tee "$log"
  return ${PIPESTATUS[0]}
}

while IFS=$'\t' read -r raw preferred fallback; do
  [[ "$raw" == "raw_name" ]] && continue
  [[ -z "$preferred" ]] && continue
  tag=$(printf '%s' "$preferred" | tr -c 'A-Za-z0-9_.-' '_')

  run_one "$raw" "$preferred" "$tag"
  rc=$?
  used="$preferred"

  # Retry an older synonym only when the preferred-symbol run failed before a usable
  # reference could be established. This avoids repeating an expensive late failure.
  if [[ $rc -ne 0 && -n "${fallback:-}" ]]; then
    log="$LOG_ROOT/${tag}.log"
    if grep -Eqi 'No high-quality protein-coding|symbol mismatch|gene package unavailable|No .* transcript|reference.*failed|could not.*gene' "$log"; then
      echo "[$tag] preferred symbol failed at gene/reference resolution; retrying synonym $fallback"
      fallback_tag=$(printf '%s' "$fallback" | tr -c 'A-Za-z0-9_.-' '_')
      run_one "$raw" "$fallback" "${tag}__fallback_${fallback_tag}"
      rc=$?
      used="$fallback"
    fi
  fi

  if [[ $rc -eq 0 ]]; then
    status="COMPLETED"
  else
    status="FAILED"
  fi
  printf '%s\t%s\t%s\t%s\t%s\n' "$raw" "$used" "$status" "$rc" "$LOG_ROOT/${tag}.log" >> "$STATUS_TSV"
done < "$GENE_TSV"

completed=$(awk -F '\t' 'NR>1 && $3=="COMPLETED"{n++} END{print n+0}' "$STATUS_TSV")
failed=$(awk -F '\t' 'NR>1 && $3=="FAILED"{n++} END{print n+0}' "$STATUS_TSV")
echo "Batch finished: completed=$completed failed=$failed"
echo "Status table: $STATUS_TSV"
