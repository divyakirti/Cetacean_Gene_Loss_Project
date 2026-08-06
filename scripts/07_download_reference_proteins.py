from Bio import Entrez, SeqIO
import pandas as pd
import os
import time

Entrez.email = "divyakirti@gmail.com"

input_file = "metadata/gene_symbol_mapping.tsv"
out_dir = "reference/genes"

os.makedirs(out_dir, exist_ok=True)

genes = pd.read_csv(
    input_file,
    sep="\t"
)

for _, row in genes.iterrows():

    symbol = row["search_symbol"]
    gene_id = row["ncbi_gene_id"]

    outfile = os.path.join(
        out_dir,
        symbol + ".faa"
    )

    print("Downloading:", symbol)

    try:

        # Find protein sequences linked to Gene ID
        handle = Entrez.elink(
            dbfrom="gene",
            db="protein",
            id=str(gene_id)
        )

        record = Entrez.read(handle)

        protein_ids = []

        for linkset in record:
            for db in linkset["LinkSetDb"]:
                for link in db["Link"]:
                    protein_ids.append(link["Id"])

        if len(protein_ids) == 0:
            print("No protein:", symbol)
            continue


        handle = Entrez.efetch(
            db="protein",
            id=protein_ids[0],
            rettype="fasta",
            retmode="text"
        )


        with open(outfile,"w") as f:
            f.write(handle.read())


    except Exception as e:
        print("FAILED", symbol, e)


    time.sleep(0.5)


print("DONE")
