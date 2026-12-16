import pandas as pd
from Bio.SeqUtils import MeltingTemp as mt, gc_fraction

# 1. Load the tiled candidates from Step 1
df = pd.read_csv("results/01_raw_candidates.csv")
print(f"Loaded {len(df)} raw candidates")

# 2. Calculate GC content (%) for each ASO sequence
# gc_fraction() returns a decimal (e.g., 0.55), so multiply by 100
df["gc_percent"] = df["aso_seq"].apply(lambda seq: round(gc_fraction(seq) * 100, 1))

# 3. Calculate RNA/DNA heteroduplex melting temperature (Tm in °C)
df["tm_celsius"] = df["aso_seq"].apply(
    lambda seq: round(mt.Tm_NN(seq, nn_table=mt.R_DNA_NN1), 1)
)

# 4. Flag problematic homopolymer runs (GGGG G-quadruplexes, AAAA, TTTT, CCCC)
bad_motifs = ("GGGG", "CCCC", "AAAA", "TTTT")
df["has_homopolymer"] = df["aso_seq"].apply(
    lambda seq: any(motif in seq for motif in bad_motifs)
)

# 5. Filter for optimal ASO candidates (40% - 65% GC, no homopolymer runs)
filtered_df = df[
    (df["gc_percent"] >= 40.0)
    & (df["gc_percent"] <= 65.0)
    & (~df["has_homopolymer"])
].copy()


print(f"Candidates passing GC & motif filters: {len(filtered_df)}")

# 6. Save filtered candidates
filtered_df.to_csv("results/02_filtered_candidates.csv", index=False)
print("Saved filtered candidates to results/02_filtered_candidates.csv")
