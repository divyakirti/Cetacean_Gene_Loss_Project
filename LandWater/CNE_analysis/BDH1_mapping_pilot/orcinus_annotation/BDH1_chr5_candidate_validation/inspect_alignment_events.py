from Bio import SeqIO
import re
from pathlib import Path

base = Path(
    "BDH1_mapping_pilot/orcinus_annotation/"
    "BDH1_chr5_candidate_validation"
)
fasta = base / "Orcinus_BDH1_candidate_chr5_flanked.fa"
gff = base / "BDH1_miniprot_flanked.gff"

genomic_start = 76372000
seq = str(next(SeqIO.parse(fasta, "fasta")).seq).upper()

# Read the original PAF alignment tags embedded in the GFF.
cg = cs = None
with open(gff) as fh:
    for line in fh:
        if line.startswith("##PAF\t"):
            fields = line.rstrip().split("\t")
            tags = fields[12:]
            for tag in tags:
                if tag.startswith("cg:Z:"):
                    cg = tag[5:]
                elif tag.startswith("cs:Z:"):
                    cs = tag[5:]
            break

if not cg or not cs:
    raise SystemExit("ERROR: Could not find cg/cs tags in GFF.")

def genome_pos(offset):
    # Convert a zero-based offset in the extracted sequence
    # to a 1-based genomic coordinate.
    return genomic_start + offset

print("===== ALIGNMENT SUMMARY =====")
print("Extracted sequence length:", len(seq))
print("CIGAR-like alignment:", cg)
print("\n===== INTRONS FROM CS TAG =====")

# cs intron operations: ~donor + intron length + acceptor
for m in re.finditer(r"~([acgtn]{2})(\d+)([acgtn]{2})", cs, re.I):
    donor, length, acceptor = m.groups()
    print(
        f"Predicted intron length={length}; "
        f"alignment donor={donor.upper()}; "
        f"alignment acceptor={acceptor.upper()}"
    )

print("\n===== INSERTION / DELETION EVENTS IN CS TAG =====")
# Long-form cs indels: +sequence (insertion) and -sequence (deletion)
for m in re.finditer(r"([+-])([acgtn]+)", cs, re.I):
    kind, bases = m.groups()
    print(f"{'Insertion' if kind == '+' else 'Deletion'}: "
          f"{len(bases)} bp; sequence={bases.upper()}")

print("\n===== GFF FEATURES FLAGGED FOR REVIEW =====")
with open(gff) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        fields = line.rstrip().split("\t")
        if len(fields) != 9:
            continue
        if fields[2] == "CDS" and any(
            x in fields[8] for x in ("Frameshift", "StopCodon", "Donor")
        ):
            start, end = int(fields[3]), int(fields[4])
            print(f"\nFeature: {fields[2]} {start}-{end}")
            print("Genomic coordinates:",
                  genome_pos(start - 1), "-", genome_pos(end - 1))
            print("Annotation:", fields[8])
            left = max(0, start - 1 - 12)
            right = min(len(seq), end + 12)
            print("Sequence with flanks:", seq[left:right])
