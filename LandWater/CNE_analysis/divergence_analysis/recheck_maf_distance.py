from pathlib import Path

base = Path("LandWater/CNE_analysis/divergence_analysis/NQO1_core_recheck")
species = [
    "Orcinus_orca",
    "Eschrichtius_robustus",
    "Bos_taurus",
    "Hippopotamus_amphibius",
]

print(
    "species\taligned_columns\tcomparable_ACGT\tmismatches\t"
    "p_distance_pct\tgap_columns\tambiguous_columns"
)

for sp in species:
    path = base / f"{sp}.maf"
    blocks = []
    block = []

    for line in path.read_text().splitlines() + [""]:
        if line.startswith("a ") or not line.strip():
            if block:
                blocks.append(block)
                block = []
            if not line.strip():
                continue
        elif line.startswith("s "):
            fields = line.split()
            block.append((fields[1], fields[6].upper()))

    candidates = []
    for rows in blocks:
        human = next((seq for src, seq in rows if "NC_000016.10" in src), None)
        target = next((seq for src, seq in rows if "NC_000016.10" not in src), None)
        if human is not None and target is not None and len(human) == len(target):
            coverage = sum(c in "ACGT" for c in human)
            candidates.append((coverage, human, target))

    if not candidates:
        print(f"{sp}\tERROR: no usable human-target alignment block")
        continue

    _, human, target = max(candidates, key=lambda x: x[0])
    comparable = mismatches = gaps = ambiguous = 0

    for a, b in zip(human, target):
        if a in "ACGT" and b in "ACGT":
            comparable += 1
            mismatches += (a != b)
        elif a == "-" or b == "-":
            gaps += 1
        else:
            ambiguous += 1

    pd = 100 * mismatches / comparable if comparable else float("nan")
    print(
        f"{sp}\t{len(human)}\t{comparable}\t{mismatches}\t"
        f"{pd:.3f}\t{gaps}\t{ambiguous}"
    )
