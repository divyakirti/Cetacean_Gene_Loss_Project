#!/usr/bin/env bash
set -euo pipefail

OUTDIR="divergence_analysis/mapping_pilot_v1"
QUERY="$OUTDIR/pilot12_human_flanked.fa"
TARGETS="$OUTDIR/pilot_target_assemblies.tsv"
MAPDIR="$OUTDIR/mappings"

# Read the assembly manifest and map against each target genome.
tail -n +2 "$TARGETS" |
while IFS=$'\t' read -r species accession label genome; do
    case "$species" in
        "Orcinus orca") species_id="Orcinus_orca" ;;
        "Eschrichtius robustus") species_id="Eschrichtius_robustus" ;;
        "Hippopotamus amphibius"*) species_id="Hippopotamus_amphibius" ;;
        "Bos taurus") species_id="Bos_taurus" ;;
        *) echo "ERROR: Unexpected species: $species"; exit 1 ;;
    esac

    output="$MAPDIR/${species_id}.paf"
    logfile="$MAPDIR/${species_id}.log"

    if [[ ! -s "$genome" ]]; then
        echo "ERROR: Genome FASTA missing or empty: $genome"
        exit 1
    fi

    if [[ -e "$output" ]]; then
        echo "ERROR: Refusing to overwrite $output"
        exit 1
    fi

    echo "=================================================="
    echo "Species: $species"
    echo "Assembly: $accession ($label)"
    echo "Genome: $genome"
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
done

echo "All four target genomes processed."
