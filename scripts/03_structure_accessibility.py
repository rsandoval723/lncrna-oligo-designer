from Bio import SeqIO
from Bio.Seq import Seq
import pandas as pd

# 1. Load filtered candidates from Step 2 and full MALAT1 sequence
df = pd.read_csv("results/02_filtered_candidates.csv")
record = SeqIO.read("data/MALAT1.fa", "fasta")
full_seq = str(record.seq).upper()
print(f"Loaded {len(df)} filtered candidates for structure & duplex scoring")


# 2. Check ASO self-complementarity (stem-loop / self-dimer risk)
# Counts the longest contiguous complementary stretch between the ASO and its reverse complement
def max_self_complementary_run(aso_str):
    rc_str = str(Seq(aso_str).reverse_complement())
    max_run = 0
    # Slide the reverse complement across the ASO to detect internal base-pairing
    for shift in range(-len(aso_str) + 4, len(aso_str) - 3):
        current_run = 0
        for i in range(len(aso_str)):
            j = i + shift
            if 0 <= j < len(rc_str):
                if aso_str[i] == rc_str[j]:
                    current_run += 1
                    if current_run > max_run:
                        max_run = current_run
                else:
                    current_run = 0
    return max_run


df["max_self_pair"] = df["aso_seq"].apply(max_self_complementary_run)


# 3. Score local target RNA accessibility (60-nt flanking window GC%)
# Lower flanking GC% around the 20-nt binding site correlates with looser local RNA folding
def local_flanking_gc(row, flank=20):
    start_idx = max(0, int(row["start"]) - 1 - flank)
    end_idx = min(len(full_seq), int(row["end"]) + flank)
    region = full_seq[start_idx:end_idx]
    gc_count = region.count("G") + region.count("C")
    return round((gc_count / len(region)) * 100, 1)


df["flanking_gc_percent"] = df.apply(local_flanking_gc, axis=1)

# 4. Filter out oligos with strong self-folding (>= 6 contiguous self-pairs)
# and tight flanking stems (> 60% flanking GC)
accessible_df = df[
    (df["max_self_pair"] <= 5) & (df["flanking_gc_percent"] <= 60.0)
].copy()

# 5. Rank candidates by high RNA-DNA duplex stability (tm_celsius) and open flanking RNA
accessible_df["design_score"] = (
    accessible_df["tm_celsius"] - (0.5 * accessible_df["flanking_gc_percent"])
).round(2)

accessible_df = accessible_df.sort_values(by="design_score", ascending=False)

print(f"Candidates passing structure & self-folding filters: {len(accessible_df)}")
print("\nTop 5 ranked MALAT1 ASO candidates:")
print(
    accessible_df[[
        "start",
        "end",
        "aso_seq",
        "gc_percent",
        "tm_celsius",
        "max_self_pair",
        "flanking_gc_percent",
        "design_score",
    ]].head(5)
)

# 6. Save ranked candidates
accessible_df.to_csv("results/03_ranked_candidates.csv", index=False)
print("\nSaved ranked candidates to results/03_ranked_candidates.csv")
