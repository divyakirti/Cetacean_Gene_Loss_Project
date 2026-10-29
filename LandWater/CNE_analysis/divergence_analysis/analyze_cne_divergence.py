#!/usr/bin/env python3

"""
Calculate nucleotide dissimilarity across aligned CNE sequences.

Input:
    One aligned FASTA file per CNE.
    Each FASTA contains sequences from multiple species.
    All sequences within a file must have the same aligned length.

Outputs:
    pairwise_dissimilarity.tsv
    cne_summary.tsv
    species_summary.tsv
    species_pair_summary.tsv
    species_by_cne_dissimilarity.tsv
    analysis_metadata.tsv

Only A, C, G and T are used as comparable nucleotides.
Gaps, N, and other ambiguous characters are excluded from pairwise
comparisons. Low-coverage comparisons are flagged.
"""

import argparse
import csv
import re
import statistics
from collections import defaultdict
from pathlib import Path


VALID = set("ACGT")


def parse_fasta(path):
    """Read FASTA sequences without requiring external packages."""
    sequences = {}
    header = None
    chunks = []

    def save_record():
        if header is not None:
            seq = "".join(chunks).upper().replace("U", "T")
            name = re.split(r"[\s|]", header.strip())[0]
            if not name:
                raise ValueError(f"Empty FASTA identifier in {path}")
            if name in sequences:
                raise ValueError(
                    f"Duplicate FASTA identifier '{name}' in {path}"
                )
            sequences[name] = seq

    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                save_record()
                header = line[1:]
                chunks = []
            else:
                if header is None:
                    raise ValueError(
                        f"Sequence found before FASTA header in {path}"
                    )
                chunks.append(line)

    save_record()
    return sequences


def write_tsv(path, rows, columns):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=columns, delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def safe_gene_name(path):
    # Remove common alignment suffixes from filenames.
    name = path.name
    name = re.sub(
        r"(?i)(\.aligned)?\.(fa|fasta|fas|fna)(\.gz)?$", "", name
    )
    return name


def main():
    parser = argparse.ArgumentParser(
        description="Calculate pairwise nucleotide dissimilarity "
                    "for aligned CNE FASTA files."
    )
    parser.add_argument(
        "--input", required=True,
        help="Directory containing one aligned FASTA file per CNE"
    )
    parser.add_argument(
        "--outdir", required=True,
        help="Output directory"
    )
    parser.add_argument(
        "--min-comparable", type=int, default=20,
        help="Minimum comparable nucleotide positions for a reported "
             "pairwise estimate (default: 20)"
    )
    parser.add_argument(
        "--min-coverage", type=float, default=0.50,
        help="Minimum comparable sites / alignment length for a "
             "comparison to be considered adequate (default: 0.50)"
    )
    args = parser.parse_args()

    indir = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    files = sorted(
        p for p in indir.iterdir()
        if p.is_file()
        and re.search(r"(?i)\.(fa|fasta|fas|fna)(\.gz)?$", p.name)
    )

    if not files:
        parser.error(
            f"No FASTA files found in {indir}. "
            "Provide aligned FASTA files, not unaligned genomic sequences."
        )

    pairwise_rows = []
    cne_rows = []
    species_records = defaultdict(list)
    species_pair_records = defaultdict(list)
    matrix_records = defaultdict(lambda: defaultdict(list))
    metadata_rows = []
    errors = []

    for path in files:
        cne = safe_gene_name(path)

        try:
            # This parser reads uncompressed FASTA files.
            if path.suffix.lower() == ".gz":
                raise ValueError(
                    "Compressed FASTA is not supported directly; "
                    "decompress it before analysis."
                )

            seqs = parse_fasta(path)
            if len(seqs) < 2:
                raise ValueError("Fewer than two sequences")

            lengths = {len(s) for s in seqs.values()}
            if len(lengths) != 1:
                raise ValueError(
                    "Sequences have different lengths; this file is "
                    "not a valid multiple-sequence alignment."
                )

            aln_len = next(iter(lengths))
            if aln_len == 0:
                raise ValueError("Empty alignment")

            species = sorted(seqs)
            n_pairs = 0
            usable_divergences = []
            all_pair_divergences = []
            variable_sites = 0
            informative_sites = 0

            # Site-level variation among all species.
            for i in range(aln_len):
                bases = [
                    seqs[s][i] for s in species
                    if seqs[s][i] in VALID
                ]
                if len(bases) >= 2:
                    informative_sites += 1
                    if len(set(bases)) > 1:
                        variable_sites += 1

            for i, sp1 in enumerate(species):
                for sp2 in species[i + 1:]:
                    s1, s2 = seqs[sp1], seqs[sp2]
                    comparable = 0
                    mismatches = 0

                    for a, b in zip(s1, s2):
                        if a in VALID and b in VALID:
                            comparable += 1
                            if a != b:
                                mismatches += 1

                    coverage = comparable / aln_len
                    divergence = (
                        100.0 * mismatches / comparable
                        if comparable else None
                    )

                    adequate = (
                        comparable >= args.min_comparable
                        and coverage >= args.min_coverage
                    )

                    row = {
                        "CNE": cne,
                        "species_1": sp1,
                        "species_2": sp2,
                        "alignment_length": aln_len,
                        "comparable_sites": comparable,
                        "mismatches": mismatches,
                        "coverage_fraction": round(coverage, 6),
                        "dissimilarity_percent": (
                            round(divergence, 6)
                            if divergence is not None else "NA"
                        ),
                        "identity_percent": (
                            round(100.0 - divergence, 6)
                            if divergence is not None else "NA"
                        ),
                        "adequate_coverage": "YES" if adequate else "NO",
                    }
                    pairwise_rows.append(row)
                    n_pairs += 1

                    if divergence is not None:
                        all_pair_divergences.append(divergence)

                    if adequate:
                        usable_divergences.append(divergence)
                        species_records[sp1].append(
                            (cne, divergence)
                        )
                        species_records[sp2].append(
                            (cne, divergence)
                        )
                        species_pair_records[(sp1, sp2)].append(
                            (cne, divergence)
                        )
                        matrix_records[sp1][cne].append(divergence)
                        matrix_records[sp2][cne].append(divergence)

            cne_rows.append({
                "CNE": cne,
                "alignment_length": aln_len,
                "number_of_species": len(species),
                "number_of_species_pairs": n_pairs,
                "variable_sites": variable_sites,
                "informative_sites": informative_sites,
                "variable_site_percent": round(
                    100.0 * variable_sites / informative_sites, 6
                ) if informative_sites else "NA",
                "mean_pairwise_dissimilarity_percent": round(
                    statistics.mean(usable_divergences), 6
                ) if usable_divergences else "NA",
                "median_pairwise_dissimilarity_percent": round(
                    statistics.median(usable_divergences), 6
                ) if usable_divergences else "NA",
                "adequate_species_pairs": len(usable_divergences),
                "all_pairs_with_estimates": len(all_pair_divergences),
                "status": "OK",
            })

            metadata_rows.append({
                "CNE": cne,
                "input_file": path.name,
                "alignment_length": aln_len,
                "number_of_species": len(species),
                "species": ",".join(species),
                "status": "OK",
                "error": "",
            })

        except Exception as exc:
            errors.append((path.name, str(exc)))
            metadata_rows.append({
                "CNE": cne,
                "input_file": path.name,
                "alignment_length": "NA",
                "number_of_species": "NA",
                "species": "",
                "status": "ERROR",
                "error": str(exc),
            })
            print(f"ERROR: {path.name}: {exc}")

    write_tsv(
        outdir / "pairwise_dissimilarity.tsv",
        pairwise_rows,
        [
            "CNE", "species_1", "species_2", "alignment_length",
            "comparable_sites", "mismatches", "coverage_fraction",
            "dissimilarity_percent", "identity_percent",
            "adequate_coverage",
        ],
    )

    cne_rows.sort(
        key=lambda r: (
            r["mean_pairwise_dissimilarity_percent"] == "NA",
            -(r["mean_pairwise_dissimilarity_percent"]
              if r["mean_pairwise_dissimilarity_percent"] != "NA"
              else 0),
        )
    )
    write_tsv(
        outdir / "cne_summary.tsv",
        cne_rows,
        [
            "CNE", "alignment_length", "number_of_species",
            "number_of_species_pairs", "variable_sites",
            "informative_sites", "variable_site_percent",
            "mean_pairwise_dissimilarity_percent",
            "median_pairwise_dissimilarity_percent",
            "adequate_species_pairs", "all_pairs_with_estimates",
            "status",
        ],
    )

    species_rows = []
    for sp, records in sorted(species_records.items()):
        values = [value for _, value in records]
        species_rows.append({
            "species": sp,
            "number_of_CNE_comparisons": len(values),
            "mean_dissimilarity_percent": round(
                statistics.mean(values), 6
            ),
            "median_dissimilarity_percent": round(
                statistics.median(values), 6
            ),
        })

    write_tsv(
        outdir / "species_summary.tsv",
        species_rows,
        [
            "species", "number_of_CNE_comparisons",
            "mean_dissimilarity_percent",
            "median_dissimilarity_percent",
        ],
    )

    species_pair_rows = []
    for (sp1, sp2), records in sorted(species_pair_records.items()):
        values = [value for _, value in records]
        species_pair_rows.append({
            "species_1": sp1,
            "species_2": sp2,
            "number_of_CNEs": len(values),
            "mean_dissimilarity_percent": round(
                statistics.mean(values), 6
            ),
            "median_dissimilarity_percent": round(
                statistics.median(values), 6
            ),
        })

    write_tsv(
        outdir / "species_pair_summary.tsv",
        species_pair_rows,
        [
            "species_1", "species_2", "number_of_CNEs",
            "mean_dissimilarity_percent",
            "median_dissimilarity_percent",
        ],
    )

    all_cnes = [row["CNE"] for row in cne_rows]
    matrix_rows = []
    for sp in sorted(species_records):
        row = {"species": sp}
        for cne in all_cnes:
            row[cne] = (
                round(statistics.mean(matrix_records[sp][cne]), 6)
                if cne in matrix_records[sp] else "NA"
            )
        matrix_rows.append(row)

    write_tsv(
        outdir / "species_by_cne_dissimilarity.tsv",
        matrix_rows,
        ["species"] + all_cnes,
    )

    write_tsv(
        outdir / "analysis_metadata.tsv",
        metadata_rows,
        [
            "CNE", "input_file", "alignment_length",
            "number_of_species", "species", "status", "error",
        ],
    )

    print(f"\nAlignment files found: {len(files)}")
    print(f"Successfully analysed: {sum(r['status'] == 'OK' for r in metadata_rows)}")
    print(f"Failed: {len(errors)}")
    print(f"Results: {outdir.resolve()}")

    if errors:
        print("\nFiles requiring attention:")
        for name, message in errors:
            print(f"  {name}: {message}")


if __name__ == "__main__":
    main()
