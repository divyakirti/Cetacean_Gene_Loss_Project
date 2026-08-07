import csv
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO


# ================================================================
# PROJECT PATHS
# ================================================================

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

BLAST_ROOT = PROJECT / "results" / "genome_blast" / "outfmt7"
GENE_ROOT = PROJECT / "reference" / "genes"
OUTPUT_DIR = PROJECT / "results" / "blast_summary"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = OUTPUT_DIR / "blast_hsp_summary.tsv"
HSP_OUTPUT = OUTPUT_DIR / "blast_hsp_details.tsv"


# ================================================================
# SETTINGS
# ================================================================

# Maximum genomic gap allowed between adjacent HSPs
# belonging to the same candidate locus.
MAX_LOCUS_GAP = 100000


# ================================================================
# FUNCTIONS
# ================================================================

def merge_intervals(intervals):
    """Merge overlapping or directly adjacent intervals."""

    if not intervals:
        return []

    intervals = sorted(intervals)

    merged = [list(intervals[0])]

    for start, end in intervals[1:]:

        if start <= merged[-1][1] + 1:

            if end > merged[-1][1]:
                merged[-1][1] = end

        else:
            merged.append([start, end])

    return merged


def interval_length(intervals):
    """Return total length covered by merged intervals."""

    return sum(
        end - start + 1
        for start, end in intervals
    )


def get_query_length(gene):
    """Read the real protein length from reference/genes/GENE.faa."""

    fasta = GENE_ROOT / (gene + ".faa")

    if not fasta.exists():
        return None

    try:

        records = list(
            SeqIO.parse(str(fasta), "fasta")
        )

        if not records:
            return None

        return len(records[0].seq)

    except Exception:
        return None


# ================================================================
# STORAGE
# ================================================================

summary_rows = []
hsp_rows = []

total_reports = 0
hit_reports = 0
no_hit_reports = 0
empty_reports = 0
unparseable_reports = 0
total_hsps = 0


# ================================================================
# SCAN BLAST RESULTS
# ================================================================

for species_dir in sorted(BLAST_ROOT.iterdir()):

    if not species_dir.is_dir():
        continue

    species = species_dir.name

    for blast_file in sorted(species_dir.glob("*.out7")):

        total_reports += 1

        gene = blast_file.stem

        # --------------------------------------------------------
        # EMPTY FILE
        # --------------------------------------------------------

        if blast_file.stat().st_size == 0:

            empty_reports += 1

            summary_rows.append([
                species,
                gene,
                "BLAST_RUN_EMPTY",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                0,
                "",
                ""
            ])

            continue

        # --------------------------------------------------------
        # READ FILE
        # --------------------------------------------------------

        with open(
            blast_file,
            "r",
            errors="ignore"
        ) as f:

            lines = f.readlines()

        # --------------------------------------------------------
        # NO HIT
        # --------------------------------------------------------

        if any(
            "# 0 hits found" in line
            for line in lines
        ):

            no_hit_reports += 1

            summary_rows.append([
                species,
                gene,
                "NO_HIT",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                0,
                "",
                ""
            ])

            continue

        # --------------------------------------------------------
        # PARSE HSPs
        # --------------------------------------------------------

        hsps = []

        for line in lines:

            if line.startswith("#"):
                continue

            line = line.strip()

            if not line:
                continue

            fields = line.split("\t")

            if len(fields) != 12:
                continue

            (
                query_acc,
                subject_acc,
                identity,
                aln_length,
                mismatches,
                gap_opens,
                q_start,
                q_end,
                s_start,
                s_end,
                evalue,
                bitscore
            ) = fields

            try:

                identity = float(identity)
                aln_length = int(aln_length)
                mismatches = int(mismatches)
                gap_opens = int(gap_opens)

                q_start = int(q_start)
                q_end = int(q_end)

                s_start = int(s_start)
                s_end = int(s_end)

                evalue = float(evalue)
                bitscore = float(bitscore)

            except ValueError:
                continue

            q_low = min(q_start, q_end)
            q_high = max(q_start, q_end)

            s_low = min(s_start, s_end)
            s_high = max(s_start, s_end)

            hsps.append({
                "query_acc": query_acc,
                "subject_acc": subject_acc,
                "identity": identity,
                "aln_length": aln_length,
                "mismatches": mismatches,
                "gap_opens": gap_opens,
                "q_low": q_low,
                "q_high": q_high,
                "s_low": s_low,
                "s_high": s_high,
                "q_start": q_start,
                "q_end": q_end,
                "s_start": s_start,
                "s_end": s_end,
                "evalue": evalue,
                "bitscore": bitscore
            })

        # --------------------------------------------------------
        # NO PARSEABLE HSP
        # --------------------------------------------------------

        if not hsps:

            unparseable_reports += 1

            summary_rows.append([
                species,
                gene,
                "NO_PARSEABLE_HSP",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                "",
                0,
                "",
                ""
            ])

            continue

        hit_reports += 1
        total_hsps += len(hsps)

        # --------------------------------------------------------
        # REAL QUERY LENGTH
        # --------------------------------------------------------

        query_length = get_query_length(gene)

        if query_length is None:

            query_length = max(
                hsp["q_high"]
                for hsp in hsps
            )

        # --------------------------------------------------------
        # SAVE INDIVIDUAL HSPs
        # --------------------------------------------------------

        for hsp in hsps:

            hsp_rows.append([
                species,
                gene,
                hsp["query_acc"],
                hsp["subject_acc"],
                hsp["identity"],
                hsp["aln_length"],
                hsp["q_start"],
                hsp["q_end"],
                hsp["s_start"],
                hsp["s_end"],
                hsp["evalue"],
                hsp["bitscore"]
            ])

        # --------------------------------------------------------
        # GROUP HSPs BY SCAFFOLD
        # --------------------------------------------------------

        scaffold_groups = defaultdict(list)

        for hsp in hsps:

            scaffold_groups[
                hsp["subject_acc"]
            ].append(hsp)

        candidate_loci = []

        # --------------------------------------------------------
        # CLUSTER HSPs INTO GENOMIC LOCI
        # --------------------------------------------------------

        for scaffold, scaffold_hsps in scaffold_groups.items():

            scaffold_hsps = sorted(
                scaffold_hsps,
                key=lambda x: x["s_low"]
            )

            loci = []
            current_locus = []

            for hsp in scaffold_hsps:

                if not current_locus:

                    current_locus = [hsp]
                    continue

                previous_end = max(
                    x["s_high"]
                    for x in current_locus
                )

                gap = hsp["s_low"] - previous_end

                if gap <= MAX_LOCUS_GAP:

                    current_locus.append(hsp)

                else:

                    loci.append(current_locus)
                    current_locus = [hsp]

            if current_locus:
                loci.append(current_locus)

            # ----------------------------------------------------
            # CALCULATE EACH CANDIDATE LOCUS
            # ----------------------------------------------------

            for locus_hsps in loci:

                query_intervals = [
                    (
                        hsp["q_low"],
                        hsp["q_high"]
                    )
                    for hsp in locus_hsps
                ]

                merged_query = merge_intervals(
                    query_intervals
                )

                covered_query = interval_length(
                    merged_query
                )

                covered_query = min(
                    covered_query,
                    query_length
                )

                coverage = (
                    covered_query /
                    float(query_length)
                )

                subject_start = min(
                    hsp["s_low"]
                    for hsp in locus_hsps
                )

                subject_end = max(
                    hsp["s_high"]
                    for hsp in locus_hsps
                )

                genomic_span = (
                    subject_end -
                    subject_start +
                    1
                )

                best_hsp = max(
                    locus_hsps,
                    key=lambda x: x["bitscore"]
                )

                total_bitscore = sum(
                    hsp["bitscore"]
                    for hsp in locus_hsps
                )

                candidate_loci.append({
                    "scaffold": scaffold,
                    "coverage": coverage,
                    "covered_query": covered_query,
                    "query_length": query_length,
                    "subject_start": subject_start,
                    "subject_end": subject_end,
                    "genomic_span": genomic_span,
                    "best_identity": best_hsp["identity"],
                    "best_evalue": best_hsp["evalue"],
                    "best_bitscore": best_hsp["bitscore"],
                    "total_bitscore": total_bitscore,
                    "hsp_count": len(locus_hsps)
                })

        # --------------------------------------------------------
        # SELECT BEST LOCUS
        #
        # Primary   = total bitscore
        # Secondary = query coverage
        # Tertiary  = best HSP bitscore
        # --------------------------------------------------------

        best = max(
            candidate_loci,
            key=lambda x: (
                x["total_bitscore"],
                x["coverage"],
                x["best_bitscore"]
            )
        )

        # --------------------------------------------------------
        # PRELIMINARY STATUS
        # --------------------------------------------------------

        if best["coverage"] >= 0.80:

            status = "HIGH_COVERAGE"

        elif best["coverage"] >= 0.40:

            status = "PARTIAL"

        else:

            status = "LOW_COVERAGE"

        # --------------------------------------------------------
        # SAVE SUMMARY ROW
        # --------------------------------------------------------

        summary_rows.append([
            species,
            gene,
            status,
            best["scaffold"],
            best["subject_start"],
            best["subject_end"],
            best["genomic_span"],
            best["covered_query"],
            best["query_length"],
            round(best["coverage"], 4),
            best["best_identity"],
            best["best_bitscore"],
            best["best_evalue"],
            best["hsp_count"],
            len(candidate_loci),
            best["total_bitscore"]
        ])


# ================================================================
# WRITE SUMMARY
# ================================================================

with open(
    OUTPUT_FILE,
    "w",
    newline=""
) as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow([
        "Species",
        "Gene",
        "Status",
        "Scaffold",
        "Subject_Start",
        "Subject_End",
        "Genomic_Span",
        "Query_Covered",
        "Query_Length",
        "Query_Coverage",
        "Best_Identity",
        "Best_Bitscore",
        "Best_Evalue",
        "HSP_Count",
        "Candidate_Loci",
        "Total_Bitscore"
    ])

    writer.writerows(summary_rows)


# ================================================================
# WRITE HSP DETAILS
# ================================================================

with open(
    HSP_OUTPUT,
    "w",
    newline=""
) as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow([
        "Species",
        "Gene",
        "Query",
        "Scaffold",
        "Identity",
        "Alignment_Length",
        "Query_Start",
        "Query_End",
        "Subject_Start",
        "Subject_End",
        "Evalue",
        "Bitscore"
    ])

    writer.writerows(hsp_rows)


# ================================================================
# REPORT
# ================================================================

print("=" * 70)
print("OUTFMT7 HSP PARSER")
print("=" * 70)

print(
    "Reports scanned       :",
    total_reports
)

print(
    "Hit reports           :",
    hit_reports
)

print(
    "No-hit reports        :",
    no_hit_reports
)

print(
    "Empty reports         :",
    empty_reports
)

print(
    "Unparseable reports   :",
    unparseable_reports
)

print(
    "Total HSPs parsed     :",
    total_hsps
)

print()
print("Maximum locus gap     :", MAX_LOCUS_GAP, "bp")

print()
print("Summary:")
print(OUTPUT_FILE)

print()
print("HSP details:")
print(HSP_OUTPUT)
