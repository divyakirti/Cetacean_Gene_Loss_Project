#!/usr/bin/env python3

import subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import multiprocessing

project = Path("/media/disk2/Divya_Kirti_Project")

gene_dir = project / "reference" / "genes"
db_dir = project / "genomes" / "blastdb"

out1_root = project / "results" / "genome_blast" / "outfmt1"
out7_root = project / "results" / "genome_blast" / "outfmt7"

genes = sorted(gene_dir.glob("*.faa"))
dbs = sorted(db_dir.glob("*.nin"))

THREADS = multiprocessing.cpu_count()

jobs = []

for db in dbs:
    genome = db.stem

    out1_genome = out1_root / genome
    out7_genome = out7_root / genome

    out1_genome.mkdir(parents=True, exist_ok=True)
    out7_genome.mkdir(parents=True, exist_ok=True)

    for gene in genes:

        gene_name = gene.stem

        out1 = out1_genome / f"{gene_name}.out1"
        out7 = out7_genome / f"{gene_name}.out7"

        if out1.exists() and out7.exists():
            continue

        jobs.append(
            (
                genome,
                gene,
                db.with_suffix(""),
                out1,
                out7
            )
        )

print("=" * 60)
print("Genome BLAST")
print("=" * 60)
print(f"Genomes : {len(dbs)}")
print(f"Genes   : {len(genes)}")
print(f"Jobs    : {len(jobs)}")
print(f"Workers : {THREADS}")
print("=" * 60)


def run_job(job):

    genome, gene, db, out1, out7 = job

    subprocess.run([
        "tblastn",
        "-query", str(gene),
        "-db", str(db),
        "-evalue", "1e-5",
        "-outfmt", "1",
        "-num_threads", "1",
        "-out", str(out1)
    ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    subprocess.run([
        "tblastn",
        "-query", str(gene),
        "-db", str(db),
        "-evalue", "1e-5",
        "-outfmt", "7",
        "-num_threads", "1",
        "-out", str(out7)
    ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    return f"{genome} : {gene.stem}"


completed = 0

with ThreadPoolExecutor(max_workers=THREADS) as executor:

    futures = [executor.submit(run_job, j) for j in jobs]

    for f in as_completed(futures):
        completed += 1
        print(f"[{completed}/{len(jobs)}] {f.result()}", flush=True)

print("\nFinished.")
