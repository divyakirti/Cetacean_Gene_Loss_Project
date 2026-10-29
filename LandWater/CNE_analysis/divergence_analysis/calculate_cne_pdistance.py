from pathlib import Path
import csv

base = Path("LandWater/CNE_analysis/divergence_analysis")
maf_dir = base / "NQO1_core_maf"
species = [
    "Orcinus_orca",
    "Eschrichtius_robustus",
    "Bos_taurus",
    "Hippopotamus_amphibius",
]
human_length = 1569
valid = set("ACGT")

results = []

for sp in species:
    maf = maf_dir / f"{sp}.maf"
    blocks = []
    block = []

    if not maf.exists() or maf.stat().st_size == 0:
        print(f"WARNING: missing/empty MAF for {sp}")
        continue

    with maf.open() as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("a "):
                if block:
                    blocks.append(block)
                block = []
            elif line.startswith("s "):
                fields = line.split()
                if len(fields) >= 7:
                    block.append({
                        "src": fields[1],
                        "start": int(fields[2]),
                        "size": int(fields[3]),
                        "strand": fields[4],
                        "srcSize": int(fields[5]),
                        "seq": fields[6].upper(),
                    })
        if block:
            blocks.append(block)

    candidates = []
    for b in blocks:
        human = [x for x in b if "NC_000016.10" in x["src"]]
        other = [x for x in b if "NC_000016.10" not in x["src"]]
        if len(human) != 1 or len(other) != 1:
            continue
        h, t = human[0], other[0]
        if len(h["seq"]) != len(t["seq"]):
            continue
        h_covered = sum(c in valid for c in h["seq"])
        candidates.append((h_covered, h, t))

    if not candidates:
        print(f"WARNING: no usable human-target alignment block for {sp}")
        continue

    # Use the block with the greatest number of aligned human CNE bases.
    h_covered, h, t = max(candidates, key=lambda x: x[0])

    comparable = mismatches = gap_columns = ambiguous_columns = 0
    for a, b in zip(h["seq"], t["seq"]):
        if a == "-" or b == "-":
            gap_columns += 1
        elif a in valid and b in valid:
            comparable += 1
            if a != b:
                mismatches += 1
        else:
            ambiguous_columns += 1

    p_distance = mismatches / comparable if comparable else float("nan")
    coverage = h_covered / human_length

    row = {
        "species": sp,
        "human_core_length_bp": human_length,
        "human_core_bases_aligned": h_covered,
        "human_core_coverage_pct": round(100 * coverage, 3),
        "comparable_ACGT_bases": comparable,
        "mismatches": mismatches,
        "p_distance": round(p_distance, 6) if comparable else "",
        "p_distance_pct": round(100 * p_distance, 3) if comparable else "",
        "gap_columns": gap_columns,
        "ambiguous_columns": ambiguous_columns,
        "alignment_columns": len(h["seq"]),
        "target_sequence": t["src"],
        "target_strand": t["strand"],
    }
    results.append(row)

    print(
        f"{sp}: coverage={row['human_core_coverage_pct']}%, "
        f"comparable={comparable}, mismatches={mismatches}, "
        f"p-distance={row['p_distance_pct']}%, "
        f"gap_columns={gap_columns}"
    )

out_tsv = base / "NQO1_CNE_core_divergence.tsv"
if results:
    with out_tsv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(results[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(results)
    print(f"\nSaved: {out_tsv}")
else:
    print("\nNo results written; inspect the MAF files.")
