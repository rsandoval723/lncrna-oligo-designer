from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
import pandas as pd

# 1. Load the 451-bp MALAT1 promoter sequence (-100 to +350 relative to TSS)
record = SeqIO.read("data/MALAT1_promoter.fa", "fasta")
plus_seq = record.seq.upper()

# TODO 1: Get the reverse complement of `plus_seq` for scanning the minus (-) strand
minus_seq = record.seq.reverse_complement().upper()

# Optimal CRISPRi window: -50 bp to +300 bp relative to TSS
# Since index 100 in our 451-bp sequence is TSS (+1):
#   -50 bp = index 50
#   +300 bp = index 400
tss_index = 100
candidates = []

# 2. Scan BOTH strands for 23-nt windows ending in NGG (20-nt spacer + 3-nt PAM)
for strand, seq in [("+", plus_seq), ("-", minus_seq)]:
    for i in range(len(seq) - 23 + 1):
        window = seq[i : i + 23]
        spacer = window[:20]  # First 20 nt (protospacer)
        pam = window[20:23]   # Last 3 nt (NGG)

        # Check if PAM ends with "GG"
        if pam[1:3] == "GG":
            # Convert 0-based index `i` to TSS-relative position
            if strand == "+":
                pam_pos_rel_tss = (i + 20) - tss_index + 1
            else:
                # On the minus strand, index `i` maps back to `(len(seq) - 1 - i)` on plus strand
                plus_equiv_pam = (len(seq) - 1) - (i + 20)
                pam_pos_rel_tss = plus_equiv_pam - tss_index + 1

            # Keep only guides inside the optimal CRISPRi window (-50 to +300 bp)
            if -50 <= pam_pos_rel_tss <= 300:
                candidates.append({
                    "strand": strand,
                    "pam_tss_offset": pam_pos_rel_tss,
                    # TODO 2: Convert `spacer` and `pam` to plain strings using str(...)
                    "spacer_seq": str(spacer),
                    "pam": str(pam),
                })


df = pd.DataFrame(candidates)
print(f"Total NGG guides found in [-50, +300] TSS window: {len(df)}")

# 3. Calculate GC content (%) for each 20-nt spacer
# TODO 3: Complete the lambda expression to compute rounded GC% (just like Script 02!)
df["gc_percent"] = df["spacer_seq"].apply(lambda seq: round(gc_fraction(seq) * 100, 1))

# 4. Flag Pol III terminator ("TTTT") and G-quadruplex ("GGGG") motifs
df["has_bad_motif"] = df["spacer_seq"].apply(
    lambda seq: ("TTTT" in seq) or ("GGGG" in seq)
)

# 5. Filter for high-activity CRISPRi guides (40% - 70% GC, no TTTT/GGGG)
# Rank by proximity to the peak CRISPRi activity sweet spot (+25 to +75 bp downstream of TSS)
vetted_df = df[
    (df["gc_percent"] >= 40.0)
    & (df["gc_percent"] <= 70.0)
    & (~df["has_bad_motif"])
].copy()

vetted_df["dist_from_sweetspot"] = (vetted_df["pam_tss_offset"] - 50).abs()
vetted_df = vetted_df.sort_values(by="dist_from_sweetspot").reset_index(drop=True)

print(f"Vetted CRISPRi sgRNAs passing GC & motif filters: {len(vetted_df)}")
print("\nTop 10 CRISPRi sgRNA candidates near the +50 bp TSS sweet spot:")
print(vetted_df[["strand", "pam_tss_offset", "spacer_seq", "pam", "gc_percent"]].head(10))

vetted_df.to_csv("results/05_crispri_sgrnas.csv", index=False)
print("\nSaved CRISPRi sgRNAs to results/05_crispri_sgrnas.csv")

# 6. Assign unique guide IDs and export FASTA for Bowtie off-target screening
vetted_df["guide_id"] = [
    f"guide_{i}_{row['strand']}_{row['pam_tss_offset']}"
    for i, row in vetted_df.iterrows()
]
vetted_df.to_csv("results/05_crispri_sgrnas.csv", index=False)

with open("results/05_crispri_candidates.fa", "w") as f:
    for _, row in vetted_df.iterrows():
        f.write(f">{row['guide_id']}\n{row['spacer_seq']}\n")

print("Exported FASTA to results/05_crispri_candidates.fa")

