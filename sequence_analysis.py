
import pandas as pd
from pathlib import Path

# Project directory
folder = Path(__file__).resolve().parent

# Read FASTA file
def read_fasta(file_path):
    sequences = {}
    seq_id = None

    with open(file_path, "r") as file:
        for line in file:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                seq_id = line[1:].split()[0]
                sequences[seq_id] = ""
            elif seq_id is not None:
                sequences[seq_id] += line.upper()

    return sequences


# Calculate GC content
def calculate_gc(sequence):
    if len(sequence) == 0:
        return 0

    gc_count = sequence.count("G") + sequence.count("C")
    return round((gc_count / len(sequence)) * 100, 2)

sequences = read_fasta(folder / "dna_sequences.fasta")
results = []

for seq_id, sequence in sequences.items():
    results.append({
        "Sequence_ID": seq_id,
        "DNA_Sequence": sequence,
        "Length": len(sequence),
        "A_Count": sequence.count("A"),
        "T_Count": sequence.count("T"),
        "G_Count": sequence.count("G"),
        "C_Count": sequence.count("C"),
        "GC_Content_Percent": calculate_gc(sequence)
    })
df = pd.DataFrame(results)
print("\nDNA Sequence Analysis Results:\n")
print(df.to_string(index=False))
df.to_csv(folder / "analysis_results.csv", index=False)

print("\nAnalysis completed successfully!")
print("Results saved in analysis_results.csv")
