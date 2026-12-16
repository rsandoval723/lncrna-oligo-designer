import os
import pandas as pd
from Bio import SeqIO

# 1. Load the FASTA file (like reading a table in R)
record = SeqIO.read("data/MALAT1.fa", "fasta")
seq = record.seq
window_size = 20

# Create an empty list to store each candidate dictionary (row)
candidates = []

# 2. Loop across every valid starting index i
# In Python, range(N) generates numbers 0, 1, 2, ..., N-1
for i in range(len(seq) - window_size + 1):
    # TODO 1: Slice a 20-nt window from `seq` starting at index `i`
    target_seq = seq[i:i + window_size]

    # TODO 2: Get the reverse complement of `target_seq` using `.reverse_complement()`
    aso_seq = target_seq.reverse_complement()

    # Store this window's info as a dictionary (a key: value pair collection)
    row = {
        "start": i + 1,  # 1-based start coordinate for humans
        "end": i + window_size,
        # TODO 3: Convert `target_seq` to a plain string using str(...)
        "target_seq": str(target_seq),
        # TODO 4: Convert `aso_seq` to a plain string using str(...)
        "aso_seq": str(aso_seq),
    }

    # Append this row to our list (like rbind in R)
    candidates.append(row)

# 3. Print summary results
print(f"Transcript ID: {record.id}")
print(f"Total 20-nt windows tiled: {len(candidates)}")
print("\nFirst 5 candidates:")

# Slice the first 5 items from our list using [:5]
for item in candidates[:5]:
  print(item)

os.makedirs("results", exist_ok=True)
df = pd.DataFrame(candidates)
df.to_csv("results/01_raw_candidates.csv", index=False)
print(f"Saved {len(df)} candidates to results/01_raw_candidates.csv")
