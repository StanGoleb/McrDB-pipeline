import sys
from collections import defaultdict

FASTA_FILE = "data/assemblies/parsed/nuccore_proteins.faa"

def parse_fasta(fasta_path):
    accession_to_seqs = defaultdict(list)
    with open(fasta_path) as f:
        acc = None
        seq_fragments = []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                # nagłówek, wypchnij poprzednią sekwencję jeśli była
                if acc is not None and seq_fragments:
                    seq = "".join(seq_fragments)
                    accession_to_seqs[acc].append(seq)
                # wyłuskaj accession, który jest do pierwszego znaku |
                acc = line[1:].split('|')[0]
                seq_fragments = []
            else:
                seq_fragments.append(line)
        # końcówka pliku
        if acc is not None and seq_fragments:
            seq = "".join(seq_fragments)
            accession_to_seqs[acc].append(seq)
    return accession_to_seqs

def main():
    fasta_file = FASTA_FILE
    if len(sys.argv) > 1:
        fasta_file = sys.argv[1]

    acc_seqs = parse_fasta(fasta_file)
    all_good = True

    for acc, seqs in acc_seqs.items():
        unique_seqs = set(seqs)
        if len(unique_seqs) > 1:
            all_good = False
            print(f"ACCESSION: {acc} — {len(seqs)} sequences, {len(unique_seqs)} unique!")
            for i, s in enumerate(unique_seqs, 1):
                print(f"  Variant {i} (length {len(s)}): {s[:60]}{'...' if len(s)>60 else ''}")
        # uncomment below if chcesz info o tych OK
        # else:
        #     print(f"ACCESSION: {acc} — OK ({len(seqs)} sequences)")
    if all_good:
        print("Wszystkie accession mają identyczne sekwencje.")

if __name__ == "__main__":
    main()
