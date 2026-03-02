import csv

csv_file = "data/ipg/dedup/ipg_dedup.csv"
fasta_in = "unique_proteins.fasta"
fasta_out = "filtered_proteins.fasta"

# 1. Wczytaj accession z kolumny protein
proteins_set = set()
with open(csv_file, newline='') as csvfile:
    reader = csv.DictReader(csvfile)
    for row in reader:
        proteins_set.add(row['protein'])

print(f"Znaleziono {len(proteins_set)} unikalnych accession w CSV.")

# 2. Wczytaj plik FASTA i zapisz tylko te accession, które są w secie
with open(fasta_in) as f_in, open(fasta_out, "w") as f_out:
    write_seq = False
    acc = None
    for line in f_in:
        if line.startswith(">"):
            acc = line[1:].strip().split()[0]  # accession to pierwszy fragment po ">"
            write_seq = acc in proteins_set
        if write_seq:
            f_out.write(line)

print(f"Zapisano białka do {fasta_out}")
