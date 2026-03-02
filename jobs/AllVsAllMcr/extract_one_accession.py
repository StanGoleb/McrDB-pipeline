from collections import defaultdict

FASTA_FILE = "data/assemblies/parsed/nuccore_proteins.faa"
OUTPUT = "unique_proteins.fasta"

accession_seqs = {}
with open(FASTA_FILE) as f:
    acc = None
    seq_lines = []
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if acc and seq_lines and acc not in accession_seqs:
                accession_seqs[acc] = "".join(seq_lines)
            acc = line[1:].split('|')[0]
            seq_lines = []
        else:
            seq_lines.append(line)
    # ostatnia sekwencja
    if acc and seq_lines and acc not in accession_seqs:
        accession_seqs[acc] = "".join(seq_lines)

with open(OUTPUT, "w") as out:
    for k, v in accession_seqs.items():
        out.write(f">{k}\n")
        # dziel na 60 znaków dla FASTA
        for i in range(0, len(v), 60):
            out.write(v[i:i+60] + "\n")
print(f"Wypisano {len(accession_seqs)} accession do {OUTPUT}")
