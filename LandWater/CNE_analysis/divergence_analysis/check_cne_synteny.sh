#!/usr/bin/env bash
set -euo pipefail

BASE="genomes/extracted"
OUT="LandWater/CNE_analysis/divergence_analysis"
RESULT="$OUT/NQO1_synteny_check"
mkdir -p "$RESULT"

declare -A GFFS=(
  [Orcinus_orca]=""
  [Eschrichtius_robustus]=""
  [Bos_taurus]=""
  [Hippopotamus_amphibius]=""
)

for sp in Orcinus_orca Eschrichtius_robustus Bos_taurus Hippopotamus_amphibius; do
    echo
    echo "===== $sp ====="

    gff=$(find "$BASE/$sp" -type f \
      \( -name '*genomic.gff' -o -name '*genomic.gff.gz' \) \
      -print -quit 2>/dev/null || true)

    if [[ -z "$gff" ]]; then
        echo "No genomic GFF found for $sp; annotation download is needed."
        continue
    fi

    case "$sp" in
      Orcinus_orca)          chr="NC_064578.1"; start=17158402; end=17159621 ;;
      Eschrichtius_robustus) chr="NC_090842.1"; start=17849441; end=17850661 ;;
      Bos_taurus)            chr="NC_037345.1"; start=36731851; end=36733031 ;;
      Hippopotamus_amphibius) chr="NC_080201.1"; start=17164559; end=17165751 ;;
    esac

    lo=$((start - 100000))
    (( lo < 0 )) && lo=0
    hi=$((end + 100000))

    if [[ "$gff" == *.gz ]]; then
        reader=(gzip -dc "$gff")
    else
        reader=(cat "$gff")
    fi

    "${reader[@]}" |
      awk -F '\t' -v c="$chr" -v lo="$lo" -v hi="$hi" '
        BEGIN { OFS="\t"; print "seqid","start","end","strand","feature","attributes" }
        $0 !~ /^#/ && $1==c && $3=="gene" && $4<=hi && $5>=lo {
          print $1,$4,$5,$7,$3,$9
        }' > "$RESULT/${sp}_nearby_genes.tsv"

    cat "$RESULT/${sp}_nearby_genes.tsv"
done

echo
echo "Saved results in: $RESULT"
