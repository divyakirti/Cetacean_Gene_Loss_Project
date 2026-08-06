import subprocess
import json

missing = [
    "Antilocapra americana",
    "Eubalaena japonica",
    "Giraffa camelopardalis",
    "Hydropotes inermis",
    "Megaptera novaeangliae",
    "Muntiacus muntjak",
    "Okapia johnstoni",
    "Platanista minor",
    "Pontoporia blainvillei",
    "Sousa chinensis",
    "Tragulus javanicus",
    "Ziphius cavirostris"
]

print("{:<35} {}".format("Species", "Reference Assembly"))
print("-"*70)

for species in missing:

    p = subprocess.Popen(
        [
            "/home/ceglabd1/datasets",
            "summary",
            "genome",
            "taxon",
            species
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE
    )

    out, err = p.communicate()

    try:
        data = json.loads(out.decode())

        reports = data.get("reports", [])

        ref = None

        for r in reports:
            if r.get("assembly_info", {}).get("refseq_category") == "reference genome":
                ref = r["accession"]
                break

        if ref is None and reports:
            ref = reports[0]["accession"]

        print("{:<35} {}".format(species, ref))

    except Exception:
        print("{:<35} Not found".format(species))
