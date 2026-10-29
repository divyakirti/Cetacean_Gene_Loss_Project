#!/usr/bin/env bash
set -u

cd /media/disk2/Dissertation/Divya_Kirti_Project/LandWater/CNE_analysis/divergence_analysis || exit 1

OUTDIR="ACSM3_divergence_pilot/orca"
GENOME="$OUTDIR/orca_genome_sanitized.fna"
QUERY="ACSM3_remaining_human_GRCh38.fa"
DB="$OUTDIR/orca_genome_db"

echo "[$(date)] Building BLAST nucleotide database"
makeblastdb -in "$GENOME" -dbtype nucl -out "$DB" \
    -title "Orcinus_orca_GCF_937001465.1" \
    > "$OUTDIR/makeblastdb.log" 2>&1 || {
        echo "Database creation failed; see makeblastdb.log"
        exit 1
    }

echo "[$(date)] Starting genome-wide BLASTN"
blastn \
    -task blastn \
    -query "$QUERY" \
    -db "$DB" \
    -word_size 11 \
    -dust no \
    -soft_masking false \
    -evalue 1e-5 \
    -max_target_seqs 1000 \
    -max_hsps 10 \
    -num_threads 8 \
    -outfmt "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore gaps qcovhsp" \
    -out "$OUTDIR/ACSM3_human_vs_orca_blastn.tsv" || {
        echo "BLASTN failed"
        exit 1
    }

echo "[$(date)] BLASTN completed successfully"
echo "Results: $OUTDIR/ACSM3_human_vs_orca_blastn.tsv"
