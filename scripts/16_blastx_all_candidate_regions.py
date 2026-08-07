import subprocess
from pathlib import Path

PROJECT = Path("/media/disk2/Divya_Kirti_Project")

QUERY_DIR = PROJECT / "results" / "candidate_regions"
DB = PROJECT / "reference" / "blastdb" / "reference_proteins"

OUT1 = PROJECT / "results" / "genome_blast" / "outfmt1"
OUT7 = PROJECT / "results" / "genome_blast" / "outfmt7"

OUT1.mkdir(parents=True, exist_ok=True)
OUT7.mkdir(parents=True, exist_ok=True)

queries = sorted(QUERY_DIR.glob("*.fa"))

print("=" * 70)
print("BLASTX OF ALL CANDIDATE GENOMIC REGIONS")
print("=" * 70)
print("Candidate regions:", len(queries))
print()

completed = 0
skipped = 0
failed = 0

for i, query in enumerate(queries, 1):

    name = query.stem

    outfile1 = OUT1 / (name + ".blastx.tsv")
    outfile7 = OUT7 / (name + ".blastx.txt")

    print(
        "[{}/{}] {}".format(
            i,
            len(queries),
            name
        )
    )

    # ------------------------------------------------------------
    # Skip only if BOTH output files already exist and are non-empty
    # ------------------------------------------------------------

    if outfile1.exists() and outfile1.stat().st_size > 0 \
       and outfile7.exists() and outfile7.stat().st_size > 0:

        print("  SKIP: already completed")
        skipped += 1
        continue

    # ------------------------------------------------------------
    # BLASTX outfmt 1
    # ------------------------------------------------------------

    cmd1 = [
        "blastx",
        "-query", str(query),
        "-db", str(DB),
        "-out", str(outfile1),
        "-outfmt", "1",
        "-evalue", "1e-5",
        "-num_descriptions", "10",
        "-num_alignments", "10",
        "-num_threads", "8"
    ]

    result1 = subprocess.run(
        cmd1,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True
    )

    if result1.returncode != 0:
        print("  ERROR: outfmt 1")
        print(result1.stderr)
        failed += 1
        continue

    # ------------------------------------------------------------
    # BLASTX outfmt 7
    # ------------------------------------------------------------

    cmd7 = [
        "blastx",
        "-query", str(query),
        "-db", str(DB),
        "-out", str(outfile7),
        "-outfmt", "7",
        "-evalue", "1e-5",
        "-max_target_seqs", "10",
        "-num_threads", "8"
    ]

    result7 = subprocess.run(
        cmd7,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True
    )

    if result7.returncode != 0:
        print("  ERROR: outfmt 7")
        print(result7.stderr)
        failed += 1
        continue

    completed += 1
    print("  DONE")

print()
print("=" * 70)
print("BLASTX COMPLETE")
print("=" * 70)
print("Total candidate regions :", len(queries))
print("Newly completed         :", completed)
print("Already completed       :", skipped)
print("Failed                  :", failed)
print()
print("outfmt 1:", OUT1)
print("outfmt 7:", OUT7)
