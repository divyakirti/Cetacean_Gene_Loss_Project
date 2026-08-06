from Bio import Entrez
import pandas as pd
import time
import os

Entrez.email = "divyakirti1212@gmail.com"

input_file = "metadata/genes.tsv"
output_file = "metadata/gene_symbol_mapping.tsv"

genes = pd.read_csv(input_file, sep="\t")

results = []

for symbol in genes["Gene"]:

    original = symbol

    # remove aliases in brackets
    clean = symbol.split("(")[0].strip()

    print("Searching:", clean)

    try:
        handle = Entrez.esearch(
            db="gene",
            term=f"{clean}[Gene Name] AND Homo sapiens[Organism]"
        )

        record = Entrez.read(handle)

        ids = record["IdList"]

        if ids:
            gene_id = ids[0]

            handle = Entrez.efetch(
                db="gene",
                id=gene_id,
                retmode="xml"
            )

            results.append(
                {
                    "original_symbol": original,
                    "search_symbol": clean,
                    "ncbi_gene_id": gene_id,
                    "status": "FOUND"
                }
            )

        else:

            results.append(
                {
                    "original_symbol": original,
                    "search_symbol": clean,
                    "ncbi_gene_id": "",
                    "status": "NOT_FOUND"
                }
            )

    except Exception as e:

        results.append(
            {
                "original_symbol": original,
                "search_symbol": clean,
                "ncbi_gene_id": "",
                "status": str(e)
            }
        )

    time.sleep(0.5)


df = pd.DataFrame(results)

df.to_csv(
    output_file,
    sep="\t",
    index=False
)

print("\nFinished")
print(df["status"].value_counts())
print("Saved:", output_file)

