#!/usr/bin/env bash
set -euo pipefail

OUTDIR="divergence_analysis/mapping_pilot_v1"
QUERY="$OUTDIR/pilot12_human_flanked.fa"
MAPDIR="$OUTDIR/mappings"
TARGETS="$MAPDIR/pilot_target_assemblies_v2.tsv"

while IFS=$'\t' read -r species_id accession label genome; do
    [[ "$species_id" == "species_id" ]] && continue

    output="$MAPDIR/${species_id}.paf"
    logfile="$MAPDIR/${species_id}.log"

    if [[ ! -r "$genome" || ! -s "$genome" ]]; then
        echo "ERROR: Genome missing, empty, or unreadable: $genome"
        exit 1
    fi

    if [[ -e "$output" ]]; then
        echo "ERROR: Refusing to overwrite existing output: $output"
        exit 1
    fi

    echo "=================================================="
    echo "Species ID: $species_id"
    echo "Assembly: $accession ($label)"
    echo "Started: $(date)"

    minimap2 \
        -x asm20 \
        -c \
        --cs=long \
        --secondary=yes \
        -N 10 \
        -t 8 \
        "$genome" \
        "$QUERY" \
        > "$output" 2> "$logfile"

    echo "Finished: $(date)"
    echo "PAF records: $(wc -l < "$output")"
    echo "PAF: $output"
done < "$TARGETS"

echo "All four target genomes processed."
